# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Interface of the approximate Jacobians, i.e., the linear operators of the linearly
# implicit time integration methods (Rosenbrock-W and linear IMEX methods)

"""
    create_cache_jacobian(jacobian, semi, u_ode)

Create the arrays of the approximate Jacobian specified by `jacobian`, i.e., the linear
operator of linearly implicit time integration methods such as [`SSPRW32`](@ref) (the
keyword argument `jacobian` of `Trixi.solve`), for the semidiscretization `semi`, with the
array and real types of the arrays of `semi`, which are also those of the solution `u_ode`.
It is called when the time integrator of a linearly implicit time integration method is
initialized (`init`, called by `Trixi.solve`). For `jacobian = nothing`, i.e., `J = 0`,
nothing is created.
"""
create_cache_jacobian(::Nothing, semi, u_ode) = nothing

"""
    update_jacobian!(jacobian, u_ode, semi, gamma_dt)

Assemble (and factorize) the approximate Jacobian `jacobian` (created by
[`create_cache_jacobian`](@ref)) of the right-hand side of the
semidiscretization `semi` at the solution `u_ode`, such that [`solve_jacobian!`](@ref) can
solve linear systems with the matrix `I / gamma_dt - J`. For `jacobian = nothing`, nothing
is done.
"""
update_jacobian!(::Nothing, u_ode, semi, gamma_dt) = nothing

"""
    solve_jacobian!(b_ode, jacobian, u_ode, semi, gamma_dt)

Solve the linear system `(I / gamma_dt - J) x = b_ode` in place, where `J` is the
approximate Jacobian assembled by [`update_jacobian!`](@ref) and `gamma_dt = gamma * dt`.
The solution `u_ode` at the beginning of the time step is the state at which `b_ode` and `x`
are transformed if the variables of `J` differ from those of the equations.
For `jacobian = nothing`, i.e., `J = 0`, this scales `b_ode` by `gamma_dt`.
"""
function solve_jacobian!(b_ode, ::Nothing, u_ode, semi, gamma_dt)
    b_ode .*= gamma_dt
    return nothing
end

# Element of every column and layer, laid out `[column, layer]`, for the column and layer of
# every element computed by `compute_element_index_maps`. Every column must have one element
# in each layer on the MPI rank.
function compute_element_of_column_and_layer(nlayers_, solver, cache,
                                             horizontal_index_of_element,
                                             vertical_index_of_element)
    nelements_ = nelements(solver, cache)
    if nelements_ % nlayers_ != 0
        throw(ArgumentError("the number of elements $nelements_ is not a multiple of " *
                            "the number of layers $nlayers_"))
    end
    element_of_column_and_layer = zeros(Int, nelements_ ÷ nlayers_, nlayers_)
    for element in eachelement(solver, cache)
        column = horizontal_index_of_element[element]
        layer = vertical_index_of_element[element]
        if !(column in axes(element_of_column_and_layer, 1)) ||
           element_of_column_and_layer[column, layer] != 0
            throw(ArgumentError("the columns of elements must be complete, i.e., " *
                                "kept together on one rank for parallel meshes"))
        end
        element_of_column_and_layer[column, layer] = element
    end
    return element_of_column_and_layer
end

# Level of the refinement of all trees, which must be the same, since the layers of the
# columns are conforming. Only the number of cells is checked here; the level of every
# element is checked by `compute_element_index_maps`.
function refinement_level(mesh::Trixi.P4estMesh)
    ncells = Trixi.ncellsglobal(mesh)
    level = 0
    while Trixi.ntrees(mesh) * 2^(ndims(mesh) * level) < ncells
        level += 1
    end
    if Trixi.ntrees(mesh) * 2^(ndims(mesh) * level) != ncells
        throw(ArgumentError("the vertical Jacobians require a uniformly refined mesh"))
    end
    return level
end

function nlayers(mesh::Trixi.AbstractMesh)
    throw(ArgumentError("the vertical Jacobians require a " *
                        "`P4estMeshCubedSphereTopography` or a two-dimensional " *
                        "`P4estMesh` * "whose trees form columns with the same " *
                        "number of layers"))
end
end # @muladd

include("jacobian_gpu.jl")
include("jacobian_3d.jl")
include("jacobian_3d_gpu.jl")
include("jacobian_2d.jl")
include("jacobian_2d_gpu.jl")
include("jacobian_two_sided.jl")
include("jacobian_one_sided.jl")
