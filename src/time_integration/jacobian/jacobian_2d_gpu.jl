# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Variables of the vertical Jacobian of two-dimensional equations, see `jacobian_3d_gpu.jl`

###############################################################################
# `CompressibleEulerPotentialTemperatureEquations2D` with the variables
# `(rho, rho_v1, rho_v2, rho_theta)`. The change of variables is linear.

@inline function cons2hevi(u, vertical_direction,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_v = SVector(u[2], u[3])
    return SVector(u[1], dot(vertical_direction, rho_v), u[4])
end

@inline function cons2hevi_b(b, u, vertical_direction,
                             equations::CompressibleEulerPotentialTemperatureEquations2D)
    return cons2hevi(b, vertical_direction, equations)
end

# The horizontal component of the momentum is solved with `J = 0`, i.e., its right-hand
# side `b` is multiplied by `gamma_dt`.
@inline function hevi2cons(x_vertical, b, u, vertical_direction, gamma_dt,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, rho_w, rho_theta = x_vertical
    rho_v = SVector(b[2], b[3])
    rho_v = gamma_dt * rho_v +
            (rho_w - gamma_dt * dot(vertical_direction, rho_v)) * vertical_direction
    return SVector(rho, rho_v[1], rho_v[2], rho_theta)
end

###############################################################################
# `CompressibleEulerEnergyEquations2D` with the variables `(rho, rho_v1, rho_v2, E)` of the
# energy `E = p / (gamma - 1) + |rho_v|^2 / (2 rho)` and the potential temperature density
# `rho_theta = (p / K)^(1 / gamma)` with `K = p_0 (R / p_0)^gamma`

# Velocity, pressure, and potential temperature density of the state `u`
@inline function hevi_velocity_pressure_rho_theta(u,
                                                  equations::CompressibleEulerEnergyEquations2D)
    rho = u[1]
    v = SVector(u[2], u[3]) / rho
    p = (equations.gamma - 1) * (u[4] - 0.5f0 * rho * dot(v, v))
    rho_theta = (p / equations.K)^inv(equations.gamma)
    return v, p, rho_theta
end

@inline function cons2hevi(u, vertical_direction,
                           equations::CompressibleEulerEnergyEquations2D)
    _, _, rho_theta = hevi_velocity_pressure_rho_theta(u, equations)
    rho_v = SVector(u[2], u[3])
    return SVector(u[1], dot(vertical_direction, rho_v), rho_theta)
end

# `d(rho_theta) = rho_theta / (gamma p) dp` with
# `dp = (gamma - 1) (|v|^2 / 2 d(rho) - v . d(rho_v) + dE)`
@inline function cons2hevi_b(b, u, vertical_direction,
                             equations::CompressibleEulerEnergyEquations2D)
    (; gamma) = equations
    v, p, rho_theta = hevi_velocity_pressure_rho_theta(u, equations)
    b_rho_v = SVector(b[2], b[3])
    dp = (gamma - 1) * (0.5f0 * dot(v, v) * b[1] - dot(v, b_rho_v) + b[4])
    return SVector(b[1], dot(vertical_direction, b_rho_v), rho_theta / (gamma * p) * dp)
end

# `dE = gamma p / ((gamma - 1) rho_theta) d(rho_theta) - |v|^2 / 2 d(rho) + v . d(rho_v)`,
# where the horizontal component of `d(rho_v)` is solved with `J = 0`, i.e., its
# right-hand side `b` is multiplied by `gamma_dt`.
@inline function hevi2cons(x_vertical, b, u, vertical_direction, gamma_dt,
                           equations::CompressibleEulerEnergyEquations2D)
    (; gamma) = equations
    x_rho, x_rho_w, x_rho_theta = x_vertical
    v, p, rho_theta = hevi_velocity_pressure_rho_theta(u, equations)
    b_rho_v = SVector(b[2], b[3])
    x_rho_v = gamma_dt * b_rho_v +
              (x_rho_w - gamma_dt * dot(vertical_direction, b_rho_v)) *
              vertical_direction
    x_E = gamma * p / ((gamma - 1) * rho_theta) * x_rho_theta -
          0.5f0 * dot(v, v) * x_rho + dot(v, x_rho_v)
    return SVector(x_rho, x_rho_v[1], x_rho_v[2], x_E)
end

###############################################################################
# Column, node of the column, and layer of the node `(i, j)` of `element` in the arrays of
# the columns
Base.@propagate_inbounds function get_column_node_and_layer(horizontal_index_of_element,
                                                            vertical_index_of_element,
                                                            nnodes_, i, j, element)
    column = column_index(horizontal_index_of_element, nnodes_, i, element)
    layer = vertical_index_of_element[element]
    return column, j, layer
end

# Unit contravariant direction `nu` of the vertical reference coordinate at the node
# `(i, j, element)`
Base.@propagate_inbounds function get_vertical_direction(vertical_direction_and_norm,
                                                         i, j, element)
    return SVector(vertical_direction_and_norm[1, i, j, element],
                   vertical_direction_and_norm[2, i, j, element])
end

# Norm `n = |Ja^2|` at the node `(i, j, element)`, i.e., the entry of the diagonal
# similarity transformation `N` of the vertical operator
Base.@propagate_inbounds function get_vertical_norm(vertical_direction_and_norm,
                                                    i, j, element)
    return vertical_direction_and_norm[3, i, j, element]
end
end # @muladd
