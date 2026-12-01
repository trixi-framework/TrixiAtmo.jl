# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Vertically implicit Jacobian of the `CompressibleEulerTotalEnergyEquations3D` by a change
# of variables to the `CompressibleEulerPotentialTemperatureEquations3D`, for which the
# `JacobianVerticalTwoSided` is derived. Linearly implicit methods such as Rosenbrock-W
# methods only require an approximation `J` of the Jacobian, so the Jacobian `J_theta` of the
# potential temperature formulation is used as
#     J = T'⁻¹ J_theta T',
# where `T'` is the derivative of the map `T` of the conservative variables
# `(rho, rho_v, rho_e)` of the total energy formulation to the conservative variables
# `(rho, rho_v, rho_theta)` of the potential temperature formulation. Hence,
#     (I / gamma_dt - J) x = b  <=>  (I / gamma_dt - J_theta) (T' x) = T' b,
# i.e., the right-hand side is multiplied by `T'` before solving with the Jacobian of the
# potential temperature formulation and the solution by `T'⁻¹` afterward. The map `T` only
# changes the last variable, and
#     δ(rho_theta) = c (δ(rho_e) - v ⋅ δ(rho_v) + (|v|² / 2 - phi) δ(rho))
# with `c = (gamma - 1) rho_theta / (gamma p)`, since `p = K rho_theta^gamma` and
# `p = (gamma - 1) (rho_e - |rho_v|² / (2 rho) - rho phi)`.
struct JacobianVerticalTwoSidedTotalEnergyCache{JacobianCache, uArray}
    # Cache of the Jacobian of the potential temperature formulation
    jacobian::JacobianCache
    # State in the total energy variables at which the Jacobian is assembled, which
    # determines `T'`
    u_ode::uArray
    # The same state in the potential temperature variables
    w_ode::uArray
end

# Potential temperature formulation with the same thermodynamic constants and gravity,
# used to fill the Jacobian
@inline function potential_temperature_equations(equations::CompressibleEulerPotentialTemperatureEquations3D)
    return equations
end

@inline function potential_temperature_equations(equations::CompressibleEulerTotalEnergyEquations3D)
    return CompressibleEulerPotentialTemperatureEquations3D(c_p = equations.c_p,
                                                            c_v = equations.c_v,
                                                            gravity = equations.g)
end

function create_cache_jacobian(jacobian::JacobianVerticalTwoSided,
                               ::CompressibleEulerTotalEnergyEquations3D, semi, u_ode)
    jacobian_cache = create_cache_jacobian_two_sided(jacobian, semi)
    return JacobianVerticalTwoSidedTotalEnergyCache(jacobian_cache, similar(u_ode),
                                                    similar(u_ode))
end

# Assemble the Jacobian of the potential temperature formulation at the converted state
function update_jacobian!(jacobian::JacobianVerticalTwoSidedTotalEnergyCache, u_ode,
                          semi,
                          gamma_dt)
    copyto!(jacobian.u_ode, u_ode)
    transform_total_energy!(jacobian.w_ode, jacobian.u_ode, jacobian, semi,
                            Val(:state))
    update_jacobian!(jacobian.jacobian, jacobian.w_ode, semi, gamma_dt)
    return nothing
end

# Solve `(I / gamma_dt - J) x = b_ode` in place with `J = T'⁻¹ J_theta T'`
function solve_jacobian!(b_ode, jacobian::JacobianVerticalTwoSidedTotalEnergyCache,
                         semi,
                         gamma_dt)
    transform_total_energy!(b_ode, jacobian.u_ode, jacobian, semi, Val(:forward))
    solve_jacobian!(b_ode, jacobian.jacobian, semi, gamma_dt)
    transform_total_energy!(b_ode, jacobian.u_ode, jacobian, semi, Val(:backward))
    return nothing
end

# Apply the change of variables at every node, where `mode` is
# - `Val(:state)`: `x = T(u)`, the state in the potential temperature variables,
# - `Val(:forward)`: `x = T'(u) x`, the right-hand side in these variables, or
# - `Val(:backward)`: `x = T'(u)⁻¹ x`, the solution in the total energy variables.
function transform_total_energy!(x_ode, u_ode, jacobian, semi, mode)
    mesh, equations, solver, cache = Trixi.mesh_equations_solver_cache(semi)
    x = wrap_array(x_ode, semi)
    u = wrap_array(u_ode, semi)
    aux = Trixi.get_aux_vars(cache)
    # Explicit bounds check, which allows us to assume inbounds access in the kernel
    @boundscheck begin
        Trixi.check_axes(x, mesh, equations, solver, cache)
        Trixi.check_axes(u, mesh, equations, solver, cache)
        Trixi.check_axes(aux, (Base.OneTo(1), Base.tail(axes(u))...))
    end
    kernel! = transform_total_energy_KAkernel!(jacobian.jacobian.backend)
    kernel!(x, u, aux, equations, potential_temperature_equations(equations), mode;
            ndrange = Base.tail(size(u)))
    return nothing
end

@kernel inbounds=true function transform_total_energy_KAkernel!(x, @Const(u),
                                                                @Const(aux),
                                                                equations,
                                                                equations_theta, mode)
    i, j, k, element = @index(Global, NTuple)
    u_node = SVector(u[1, i, j, k, element], u[2, i, j, k, element],
                     u[3, i, j, k, element], u[4, i, j, k, element],
                     u[5, i, j, k, element])
    phi = aux[1, i, j, k, element]
    transform_total_energy_node!(x, u_node, phi, equations, equations_theta, mode,
                                 i, j, k, element)
end

Base.@propagate_inbounds function transform_total_energy_node!(x, u_node, phi,
                                                               equations,
                                                               equations_theta,
                                                               ::Val{:state},
                                                               i, j, k, element)
    p = pressure(u_node, SVector(phi), equations)
    for v in 1:4
        x[v, i, j, k, element] = u_node[v]
    end
    x[5, i, j, k, element] = (p / equations_theta.K)^(inv(equations_theta.gamma))
    return nothing
end

Base.@propagate_inbounds function transform_total_energy_node!(x, u_node, phi,
                                                               equations,
                                                               equations_theta,
                                                               mode::Union{Val{:forward},
                                                                           Val{:backward}},
                                                               i, j, k, element)
    rho, v1, v2, v3, p = cons2prim(u_node, SVector(phi), equations)
    (; gamma, K) = equations_theta
    rho_theta = (p / K)^(inv(gamma))
    # Derivative of `rho_theta` with respect to the total energy
    c = (gamma - 1) * rho_theta / (gamma * p)
    # Contributions of the density and the momentum to the pressure, divided by `gamma - 1`
    a = 0.5f0 * (v1^2 + v2^2 + v3^2) - phi
    x_mass_momentum = x[1, i, j, k, element] * a -
                      (x[2, i, j, k, element] * v1 + x[3, i, j, k, element] * v2 +
                       x[4, i, j, k, element] * v3)
    if mode isa Val{:forward}
        x[5, i, j, k, element] = c * (x[5, i, j, k, element] + x_mass_momentum)
    else
        x[5, i, j, k, element] = x[5, i, j, k, element] / c - x_mass_momentum
    end
    return nothing
end
end # @muladd
