# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Variables of the vertical Jacobian of three-dimensional equations, see `jacobian_gpu.jl`

###############################################################################
# Equations with the potential temperature (density) as prognostic variable and the
# momentum, i.e., with the first variables `(rho, rho_v1, rho_v2, rho_v3, rho_theta)`, or
# `rho_theta_v` for the `CompressibleEulerMoistPotentialTemperatureEquations3D`, on which
# the pressure depends as on `rho_theta` for dry air. The change of variables is linear.

# Unknowns of the vertical Jacobian of the state `u`
@inline function cons2hevi(u, vertical_direction,
                           equations::Union{CompressibleEulerPotentialTemperatureEquations3D,
                                            CompressibleEulerMoistPotentialTemperatureEquations3D})
    rho_v = SVector(u[2], u[3], u[4])
    return SVector(u[1], dot(vertical_direction, rho_v), u[5])
end

# Right-hand side of the linear system of the vertical Jacobian for the right-hand side `b`
# of the linear system of the conservative variables, linearized at the state `u`
@inline function cons2hevi_b(b, u, vertical_direction,
                             equations::Union{CompressibleEulerPotentialTemperatureEquations3D,
                                              CompressibleEulerMoistPotentialTemperatureEquations3D})
    return cons2hevi(b, vertical_direction, equations)
end

# Solution of the linear system of the conservative variables from the solution
# `x_vertical` of the vertical Jacobian, linearized at the state `u`. The variables that
# are not unknowns of the vertical Jacobian, i.e., the horizontal components of the
# momentum and the moisture variables, are solved with `J = 0`, i.e., their right-hand side
# `b` is multiplied by `gamma_dt`.
@inline function hevi2cons(x_vertical, b, u, vertical_direction, gamma_dt,
                           equations::Union{CompressibleEulerPotentialTemperatureEquations3D,
                                            CompressibleEulerMoistPotentialTemperatureEquations3D})
    rho, rho_w, rho_theta = x_vertical
    rho_v = SVector(b[2], b[3], b[4])
    rho_v = gamma_dt * rho_v +
            (rho_w - gamma_dt * dot(vertical_direction, rho_v)) * vertical_direction
    return SVector(rho, rho_v[1], rho_v[2], rho_v[3], rho_theta,
                   ntuple(v -> gamma_dt * b[ndynamicvariables(equations) + v],
                          Val(nvariables(equations) - ndynamicvariables(equations)))...)
end

###############################################################################
# `CompressibleEulerVectorInvariantEquations3D` with the variables
# `(rho, v1, v2, v3, rho_theta)` and the vertical momentum `rho_w = rho (nu . v)`

@inline function cons2hevi(u, vertical_direction,
                           equations::CompressibleEulerVectorInvariantEquations3D)
    rho = u[1]
    v = SVector(u[2], u[3], u[4])
    return SVector(rho, rho * dot(vertical_direction, v), u[5])
end

# `d(rho_w) = (nu . v) d(rho) + rho nu . dv`
@inline function cons2hevi_b(b, u, vertical_direction,
                             equations::CompressibleEulerVectorInvariantEquations3D)
    rho = u[1]
    v = SVector(u[2], u[3], u[4])
    b_v = SVector(b[2], b[3], b[4])
    return SVector(b[1],
                   dot(vertical_direction, v) * b[1] +
                   rho * dot(vertical_direction, b_v),
                   b[5])
end

# The vertical component of the velocity follows from `d(rho_w)`, while its horizontal
# components are solved with `J = 0`, i.e., their right-hand side
# `b` is multiplied by `gamma_dt`.
@inline function hevi2cons(x_vertical, b, u, vertical_direction, gamma_dt,
                           equations::CompressibleEulerVectorInvariantEquations3D)
    x_rho, x_rho_w, x_rho_theta = x_vertical
    rho = u[1]
    v = SVector(u[2], u[3], u[4])
    b_v = SVector(b[2], b[3], b[4])
    x_w = (x_rho_w - dot(vertical_direction, v) * x_rho) / rho
    x_v = gamma_dt * b_v +
          (x_w - gamma_dt * dot(vertical_direction, b_v)) * vertical_direction
    return SVector(x_rho, x_v[1], x_v[2], x_v[3], x_rho_theta)
end

###############################################################################
# `CompressibleEulerEnergyEquations3D` with the variables `(rho, rho_v1, rho_v2, rho_v3, E)`
# of the energy `E = p / (gamma - 1) + |rho_v|^2 / (2 rho)` and the potential temperature
# density `rho_theta = (p / K)^(1 / gamma)` with `K = p_0 (R / p_0)^gamma`

# Velocity, pressure, and potential temperature density of the state `u`
@inline function hevi_velocity_pressure_rho_theta(u,
                                                  equations::CompressibleEulerEnergyEquations3D)
    rho = u[1]
    v = SVector(u[2], u[3], u[4]) / rho
    p = (equations.gamma - 1) * (u[5] - 0.5f0 * rho * dot(v, v))
    rho_theta = (p / equations.K)^inv(equations.gamma)
    return v, p, rho_theta
end

@inline function cons2hevi(u, vertical_direction,
                           equations::CompressibleEulerEnergyEquations3D)
    _, _, rho_theta = hevi_velocity_pressure_rho_theta(u, equations)
    rho_v = SVector(u[2], u[3], u[4])
    return SVector(u[1], dot(vertical_direction, rho_v), rho_theta)
end

# `d(rho_theta) = rho_theta / (gamma p) dp` with
# `dp = (gamma - 1) (|v|^2 / 2 d(rho) - v . d(rho_v) + dE)`
@inline function cons2hevi_b(b, u, vertical_direction,
                             equations::CompressibleEulerEnergyEquations3D)
    (; gamma) = equations
    v, p, rho_theta = hevi_velocity_pressure_rho_theta(u, equations)
    b_rho_v = SVector(b[2], b[3], b[4])
    dp = (gamma - 1) * (0.5f0 * dot(v, v) * b[1] - dot(v, b_rho_v) + b[5])
    return SVector(b[1], dot(vertical_direction, b_rho_v), rho_theta / (gamma * p) * dp)
end

# `dE = gamma p / ((gamma - 1) rho_theta) d(rho_theta) - |v|^2 / 2 d(rho) + v . d(rho_v)`,
# where the horizontal components of `d(rho_v)` are solved with `J = 0`, i.e., their
# right-hand side `b` is multiplied by `gamma_dt`.
@inline function hevi2cons(x_vertical, b, u, vertical_direction, gamma_dt,
                           equations::CompressibleEulerEnergyEquations3D)
    (; gamma) = equations
    x_rho, x_rho_w, x_rho_theta = x_vertical
    v, p, rho_theta = hevi_velocity_pressure_rho_theta(u, equations)
    b_rho_v = SVector(b[2], b[3], b[4])
    x_rho_v = gamma_dt * b_rho_v +
              (x_rho_w - gamma_dt * dot(vertical_direction, b_rho_v)) *
              vertical_direction
    x_E = gamma * p / ((gamma - 1) * rho_theta) * x_rho_theta -
          0.5f0 * dot(v, v) * x_rho + dot(v, x_rho_v)
    return SVector(x_rho, x_rho_v[1], x_rho_v[2], x_rho_v[3], x_E)
end

###############################################################################
# Column, node of the column, and layer of the node `(i, j, k)` of `element` in the arrays
# of the columns
Base.@propagate_inbounds function get_column_node_and_layer(horizontal_index_of_element,
                                                            vertical_index_of_element,
                                                            nnodes_, i, j, k, element)
    column = column_index(horizontal_index_of_element, nnodes_, i, j, element)
    layer = vertical_index_of_element[element]
    return column, k, layer
end

# Unit contravariant direction `nu` of the vertical reference coordinate at the node
# `(i, j, k, element)`
Base.@propagate_inbounds function get_vertical_direction(vertical_direction_and_norm,
                                                         i, j, k, element)
    return SVector(vertical_direction_and_norm[1, i, j, k, element],
                   vertical_direction_and_norm[2, i, j, k, element],
                   vertical_direction_and_norm[3, i, j, k, element])
end

# Norm `n = |Ja^3|` at the node `(i, j, k, element)`, i.e., the entry of the diagonal
# similarity transformation `N` of the vertical operator
Base.@propagate_inbounds function get_vertical_norm(vertical_direction_and_norm,
                                                    i, j, k, element)
    return vertical_direction_and_norm[4, i, j, k, element]
end
end # @muladd
