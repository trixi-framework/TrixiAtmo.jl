# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Launch parameters and copy kernels shared by all vertical Jacobians

# Launch keywords of the column-parallel kernels (one thread per vertical column) and of the
# layer-parallel kernels (one thread per `(column, layer)`): the workgroup sizes measured
# fastest on an NVIDIA GH200 and on an AMD MI210.
@inline column_kernel_workgroupsize() = (workgroupsize = 64,)
@inline layer_kernel_workgroupsize() = (workgroupsize = 128,)

# Variables of the vertical Jacobian at one node: the unknowns `(rho, rho_w, rho_theta)` of
# the linear systems of the columns, laid out `[column, v, node, layer]`, where `rho_w` is
# the component of the momentum in the unit contravariant direction `vertical_direction` of
# the vertical reference coordinate (see `compute_vertical_direction_and_norm`). Equations
# support the vertical Jacobian by implementing `cons2hevi`, `cons2hevi_b`, `hevi2cons`,
# and `hevi_pressure_derivative`. The Jacobian `J` is the one of the potential temperature
# form, with `J = 0` for the horizontal momentum and the remaining variables. For other
# equations, the right-hand side and the solution of the linear system are transformed with
# the linearization `T = d(cons) / d(rho, rho_v, rho_theta, ...)` of the change of
# variables at the solution `u` at the beginning of the time step, i.e., the linear system
# `(I / gamma_dt - T J T^{-1}) x = b` is solved. For the
# `CompressibleEulerVectorInvariantEquations3D`, only `(rho, rho_w, rho_theta)` is
# transformed, i.e., `J = 0` for the horizontal velocity instead of the horizontal momentum.

Base.@propagate_inbounds function get_column_node_vars(u_vertical, column, node, layer)
    return SVector(u_vertical[column, 1, node, layer],
                   u_vertical[column, 2, node, layer],
                   u_vertical[column, 3, node, layer])
end

Base.@propagate_inbounds function set_column_node_vars!(u_vertical, u_node, column,
                                                        node,
                                                        layer)
    u_vertical[column, 1, node, layer] = u_node[1]
    u_vertical[column, 2, node, layer] = u_node[2]
    u_vertical[column, 3, node, layer] = u_node[3]
    return nothing
end

# Potential temperature and derivative of the pressure `p = K rho_theta^gamma` with respect
# to `rho_theta` of the unknowns `u_vertical_node` of the vertical Jacobian, for equations
# with the fields `gamma` and `K`
@inline function hevi_pressure_derivative(u_vertical_node,
                                          equations::AbstractCompressibleEulerEquations)
    rho, _, rho_theta = u_vertical_node
    theta = rho_theta / rho
    dp_drho_theta = (equations.gamma * equations.K) * rho_theta^(equations.gamma - 1)
    return theta, dp_drho_theta
end

# Copy data between Trixi.jl's layout `[v, i, j, element]` in 2D and `[v, i, j, k, element]`
# in 3D and the layout of the columns `[column, v, node, layer]`, with the variables
# `1 => rho`, `2 => rho_w` (vertical momentum), and `3 => rho_theta`, via `cons2hevi` and
# `hevi2cons` of the equations, where the right-hand side and the solution are transformed at the
# state `u`. The kernels launch one thread per node, whose last node index is the one of
# the vertical reference coordinate.

# Check whether the arrays in `jacobian` have the axes we assume they must have in the copy
# kernels between Trixi.jl's layout and the columns.
function check_axes_element_layout(jacobian, mesh, solver, cache)
    (; vertical_direction_and_norm, horizontal_index_of_element,
    vertical_index_of_element) = jacobian
    nodes = eachnode(solver)
    elements = eachelement(solver, cache)
    Trixi.check_axes(vertical_direction_and_norm,
                     (Base.OneTo(ndims(mesh) + 1), ntuple(_ -> nodes, ndims(mesh))...,
                      elements))
    Trixi.check_axes(horizontal_index_of_element, (elements,))
    Trixi.check_axes(vertical_index_of_element, (elements,))
    check_axes_columns(jacobian)
    return nothing
end

# Copy the state `u`, from which the Jacobian is assembled, to the columns
function state2columns!(backend::Backend, u_vertical, u, jacobian, semi)
    mesh, equations, solver, cache = Trixi.mesh_equations_solver_cache(semi)
    # Explicit bounds check, which allows us to assume inbounds access in the kernel
    @boundscheck begin
        Trixi.check_axes(u, mesh, equations, solver, cache)
        check_axes_element_layout(jacobian, mesh, solver, cache)
        Trixi.check_axes(u_vertical, axes(jacobian.u_vertical))
    end
    (; vertical_direction_and_norm, horizontal_index_of_element,
    vertical_index_of_element) = jacobian
    nnodes_ = nnodes(jacobian)
    kernel! = state2columns_KAkernel!(backend)
    kernel!(u_vertical, u, vertical_direction_and_norm, horizontal_index_of_element,
            vertical_index_of_element, nnodes_, equations, solver;
            ndrange = Base.tail(size(u)))
    return nothing
end

@kernel inbounds=true function state2columns_KAkernel!(u_vertical, @Const(u),
                                                       @Const(vertical_direction_and_norm),
                                                       @Const(horizontal_index_of_element),
                                                       @Const(vertical_index_of_element),
                                                       nnodes_, equations,
                                                       solver)
    indices = @index(Global, NTuple)
    column, node, layer = get_column_node_and_layer(horizontal_index_of_element,
                                                    vertical_index_of_element, nnodes_,
                                                    indices...)
    vertical_direction = get_vertical_direction(vertical_direction_and_norm, indices...)
    u_node = get_node_vars(u, equations, solver, indices...)
    set_column_node_vars!(u_vertical, cons2hevi(u_node, vertical_direction, equations),
                          column, node, layer)
end

# Copy the right-hand side `b` of the linear system, multiplied by the norm
# `n`, to the columns
function b2columns!(backend::Backend, u_vertical, b, u, jacobian, semi)
    mesh, equations, solver, cache = Trixi.mesh_equations_solver_cache(semi)
    # Explicit bounds check, which allows us to assume inbounds access in the kernel
    @boundscheck begin
        Trixi.check_axes(b, mesh, equations, solver, cache)
        Trixi.check_axes(u, mesh, equations, solver, cache)
        check_axes_element_layout(jacobian, mesh, solver, cache)
        Trixi.check_axes(u_vertical, axes(jacobian.u_vertical))
    end
    (; vertical_direction_and_norm, horizontal_index_of_element,
    vertical_index_of_element) = jacobian
    nnodes_ = nnodes(jacobian)
    kernel! = b2columns_KAkernel!(backend)
    kernel!(u_vertical, b, u, vertical_direction_and_norm,
            horizontal_index_of_element, vertical_index_of_element, nnodes_, equations,
            solver;
            ndrange = Base.tail(size(b)))
    return nothing
end

@kernel inbounds=true function b2columns_KAkernel!(u_vertical, @Const(b),
                                                   @Const(u),
                                                   @Const(vertical_direction_and_norm),
                                                   @Const(horizontal_index_of_element),
                                                   @Const(vertical_index_of_element),
                                                   nnodes_, equations, solver)
    indices = @index(Global, NTuple)
    column, node, layer = get_column_node_and_layer(horizontal_index_of_element,
                                                    vertical_index_of_element, nnodes_,
                                                    indices...)
    vertical_direction = get_vertical_direction(vertical_direction_and_norm, indices...)
    vertical_norm = get_vertical_norm(vertical_direction_and_norm, indices...)
    b_node = get_node_vars(b, equations, solver, indices...)
    u_node = get_node_vars(u, equations, solver, indices...)
    set_column_node_vars!(u_vertical,
                          vertical_norm *
                          cons2hevi_b(b_node, u_node, vertical_direction, equations),
                          column, node, layer)
end

# Copy the solution of the linear system, divided by the norm `n`, from the
# columns to `b`
function columns2solution!(backend::Backend, b, u_vertical, u, jacobian, semi,
                           gamma_dt)
    mesh, equations, solver, cache = Trixi.mesh_equations_solver_cache(semi)
    # Explicit bounds check, which allows us to assume inbounds access in the kernel
    @boundscheck begin
        Trixi.check_axes(b, mesh, equations, solver, cache)
        Trixi.check_axes(u, mesh, equations, solver, cache)
        check_axes_element_layout(jacobian, mesh, solver, cache)
        Trixi.check_axes(u_vertical, axes(jacobian.u_vertical))
    end
    (; vertical_direction_and_norm, horizontal_index_of_element,
    vertical_index_of_element) = jacobian
    nnodes_ = nnodes(jacobian)
    kernel! = columns2solution_KAkernel!(backend)
    kernel!(b, u_vertical, u, vertical_direction_and_norm,
            horizontal_index_of_element, vertical_index_of_element, nnodes_, gamma_dt,
            equations, solver;
            ndrange = Base.tail(size(b)))
    return nothing
end

@kernel inbounds=true function columns2solution_KAkernel!(b,
                                                          @Const(u_vertical),
                                                          @Const(u),
                                                          @Const(vertical_direction_and_norm),
                                                          @Const(horizontal_index_of_element),
                                                          @Const(vertical_index_of_element),
                                                          nnodes_, gamma_dt,
                                                          equations, solver)
    indices = @index(Global, NTuple)
    column, node, layer = get_column_node_and_layer(horizontal_index_of_element,
                                                    vertical_index_of_element, nnodes_,
                                                    indices...)
    vertical_direction = get_vertical_direction(vertical_direction_and_norm, indices...)
    inv_vertical_norm = inv(get_vertical_norm(vertical_direction_and_norm, indices...))
    x_vertical = inv_vertical_norm *
                 get_column_node_vars(u_vertical, column, node, layer)
    b_node = get_node_vars(b, equations, solver, indices...)
    u_node = get_node_vars(u, equations, solver, indices...)
    set_node_vars!(b,
                   hevi2cons(x_vertical, b_node, u_node, vertical_direction, gamma_dt,
                             equations),
                   equations, solver, indices...)
end
end # @muladd
