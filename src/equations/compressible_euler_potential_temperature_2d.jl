@muladd begin
#! format: noindent
struct CompressibleEulerPotentialTemperatureEquations2D{RealT <: Real} <:
       AbstractCompressibleEulerEquations{2, 4}
    p_0::RealT # reference pressure in Pa
    c_p::RealT # specific heat at constant pressure in J/(kg K)
    c_v::RealT # specific heat at constant volume in J/(kg K)
    g::RealT # gravitational acceleration in m/s²
    R::RealT # gas constant in J/(kg K)
    gamma::RealT # ratio of specific heats
    inv_gamma_minus_one::RealT # = inv(gamma - 1); can be used to write slow divisions as fast multiplications
    K::RealT # = p_0 * (R / p_0)^gamma; scaling factor between pressure and weighted potential temperature
    stolarsky_factor::RealT # = (gamma - 1) / gamma; used in the stolarsky mean
    function CompressibleEulerPotentialTemperatureEquations2D(; c_p, c_v,
                                                              gravity)
        c_p, c_v, g = promote(c_p, c_v, gravity)
        p_0 = 100_000
        R = c_p - c_v
        gamma = c_p / c_v
        inv_gamma_minus_one = inv(gamma - 1)
        K = p_0 * (R / p_0)^gamma
        stolarsky_factor = (gamma - 1) / gamma
        return new{typeof(c_p)}(p_0, c_p, c_v, g, R,
                                gamma,
                                inv_gamma_minus_one,
                                K, stolarsky_factor)
    end
end

# Together with the specialization of `Adapt.adapt_structure` in Trixi.jl,
# this allows to move semidiscretizations and their components including
# the equations to GPUs and adapt the floating point type, e.g.,
# to `Float32` to improve performance on GPUs.
function Base.similar(equations::CompressibleEulerPotentialTemperatureEquations2D,
                      ::Type{NewRealT}) where {NewRealT}
    c_p, c_v, gravity = convert.(NewRealT, (equations.c_p, equations.c_v, equations.g))
    return CompressibleEulerPotentialTemperatureEquations2D(; c_p, c_v,
                                                            gravity)
end

function varnames(::typeof(cons2cons),
                  ::CompressibleEulerPotentialTemperatureEquations2D)
    ("rho", "rho_v1", "rho_v2", "rho_theta")
end

varnames(::typeof(cons2prim),
::CompressibleEulerPotentialTemperatureEquations2D) = ("rho",
                                                       "v1",
                                                       "v2",
                                                       "p1")

# The geopotential is the only auxiliary variable, see `aux_field_gravity`
@inline Trixi.nauxvariables(::CompressibleEulerPotentialTemperatureEquations2D) = 1

Trixi.auxvarnames(::CompressibleEulerPotentialTemperatureEquations2D) = ("phi",)

have_nonconservative_terms(::CompressibleEulerPotentialTemperatureEquations2D) = Trixi.True()

# Slip-wall boundary condition
# Determine the boundary numerical surface flux for a slip wall condition.
# Imposes a zero normal velocity at the wall.
@inline function boundary_condition_slip_wall(u_inner, aux_inner,
                                              normal_direction::AbstractVector,
                                              x, t,
                                              surface_flux_functions,
                                              equations::CompressibleEulerPotentialTemperatureEquations2D)
    # normalize the outward pointing direction
    normal = normal_direction / norm(normal_direction)
    surface_flux_function, nonconservative_flux_function = surface_flux_functions

    # compute the normal velocity
    u_normal = normal[1] * u_inner[2] + normal[2] * u_inner[3]

    # create the "external" boundary solution state
    u_boundary = SVector(u_inner[1],
                         u_inner[2] - 2 * u_normal * normal[1],
                         u_inner[3] - 2 * u_normal * normal[2],
                         u_inner[4])

    # calculate the boundary flux
    flux = surface_flux_function(u_inner, u_boundary, aux_inner, aux_inner,
                                 normal_direction, equations)
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary,
                                                 aux_inner, aux_inner,
                                                 normal_direction, equations)
    return flux, noncons_flux
end

# Calculate 1D flux for a single point in the normal direction
# Note, this directional vector is not normalized
@inline function flux(u, aux, normal_direction::AbstractVector,
                      equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, rho_v1, rho_v2, rho_theta = u
    v1 = rho_v1 / rho
    v2 = rho_v2 / rho
    v_normal = v1 * normal_direction[1] + v2 * normal_direction[2]
    rho_v_normal = rho * v_normal
    p = pressure(u, aux, equations)

    f1 = rho_v_normal
    f2 = (rho_v_normal) * v1 + p * normal_direction[1]
    f3 = (rho_v_normal) * v2 + p * normal_direction[2]
    f4 = (rho_theta) * v_normal

    return SVector(f1, f2, f3, f4)
end

# Calculate 1D flux for a single point
@inline function flux(u, aux, orientation::Integer,
                      equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, rho_v1, rho_v2, rho_theta = u
    v1 = rho_v1 / rho
    v2 = rho_v2 / rho
    p = pressure(u, aux, equations)
    if orientation == 1
        f1 = rho_v1
        f2 = rho_v1 * v1 + p
        f3 = rho_v1 * v2
        f4 = rho_theta * v1
    else
        f1 = rho_v2
        f2 = rho_v2 * v1
        f3 = rho_v2 * v2 + p
        f4 = rho_theta * v2
    end
    return SVector(f1, f2, f3, f4)
end

"""
    flux_nonconservative_isothermal(u_ll, u_rr, aux_ll, aux_rr,
                                    normal_direction::AbstractVector,
                                    equations::CompressibleEulerPotentialTemperatureEquations2D)

Well-balanced gravity term for an isothermal background state
for the `CompressibleEulerPotentialTemperatureEquations2D`
developed by
-  Marco Artiano, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2025)
   Structure-Preserving High-Order Methods for the Compressible Euler Equations
   in Potential Temperature Formulation for Atmospheric Flows
   (https://arxiv.org/abs/2509.10311)
"""
@inline function flux_nonconservative_isothermal(u_ll, u_rr, aux_ll, aux_rr,
                                                 normal_direction::AbstractVector,
                                                 equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_ll = u_ll[1]
    rho_rr = u_rr[1]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    rho_avg = ln_mean(rho_ll, rho_rr)
    phi_jump = phi_rr - phi_ll
    return SVector(zero(eltype(u_ll)),
                   normal_direction[1] * rho_avg * phi_jump,
                   normal_direction[2] * rho_avg * phi_jump, zero(eltype(u_ll)))
end

"""
    flux_nonconservative_artiano_etal(u_ll, u_rr, aux_ll, aux_rr,
                                      normal_direction::AbstractVector,
                                      equations::CompressibleEulerPotentialTemperatureEquations2D)

Well-balanced gravity term for constant potential temperature background state by
-  Marco Artiano, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2025)
   Structure-Preserving High-Order Methods for the Compressible Euler Equations
   in Potential Temperature Formulation for Atmospheric Flows
   (https://arxiv.org/abs/2509.10311)
"""
@inline function flux_nonconservative_artiano_etal(u_ll, u_rr, aux_ll, aux_rr,
                                                   normal_direction::AbstractVector,
                                                   equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_ll = u_ll[1]
    rho_rr = u_rr[1]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    rho_avg = stolarsky_mean(rho_ll, rho_rr, equations.gamma)
    phi_jump = phi_rr - phi_ll
    return SVector(zero(eltype(u_ll)),
                   normal_direction[1] * rho_avg * phi_jump,
                   normal_direction[2] * rho_avg * phi_jump,
                   zero(eltype(u_ll)))
end

"""
    flux_nonconservative_souza_etal(u_ll, u_rr, aux_ll, aux_rr,
                                    normal_direction::AbstractVector,
                                    equations::CompressibleEulerPotentialTemperatureEquations2D)

-  Souza et al.
   The Flux-Differencing Discontinuous {G}alerkin Method Applied to
   an Idealized Fully Compressible Nonhydrostatic Dry Atmosphere
   [DOI: 10.1029/2022MS003527] (https://doi.org/10.1029/2022MS003527)
"""
@inline function flux_nonconservative_souza_etal(u_ll, u_rr, aux_ll, aux_rr,
                                                 normal_direction::AbstractVector,
                                                 equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_ll = u_ll[1]
    rho_rr = u_rr[1]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    rho_avg = 0.5f0 * (rho_ll + rho_rr)
    phi_jump = phi_rr - phi_ll
    return SVector(zero(eltype(u_ll)),
                   normal_direction[1] * rho_avg * phi_jump,
                   normal_direction[2] * rho_avg * phi_jump,
                   zero(eltype(u_ll)))
end

# Low Mach number approximate Riemann solver (LMARS) from
# X. Chen, N. Andronova, B. Van Leer, J. E. Penner, J. P. Boyd, C. Jablonowski, S.
# Lin, A Control-Volume Model of the Compressible Euler Equations with a Vertical Lagrangian
# Coordinate Monthly Weather Review Vol. 141.7, pages 2526–2544, 2013,
# https://journals.ametsoc.org/view/journals/mwre/141/7/mwr-d-12-00129.1.xml.

@inline function (flux_lmars::FluxLMARS)(u_ll, u_rr, aux_ll, aux_rr,
                                         normal_direction::AbstractVector,
                                         equations::CompressibleEulerPotentialTemperatureEquations2D)
    a = flux_lmars.speed_of_sound
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    v_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2]
    v_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2]

    norm_ = norm(normal_direction)

    rho = 0.5f0 * (rho_ll + rho_rr)

    p_interface = 0.5f0 * (p_ll + p_rr) - 0.5f0 * a * rho * (v_rr - v_ll) / norm_
    v_interface = 0.5f0 * (v_ll + v_rr) - 1 / (2 * a * rho) * (p_rr - p_ll) * norm_

    if (v_interface > 0)
        f1, f2, f3, f4 = u_ll * v_interface
    else
        f1, f2, f3, f4 = u_rr * v_interface
    end

    return SVector(f1,
                   f2 + p_interface * normal_direction[1],
                   f3 + p_interface * normal_direction[2],
                   f4)
end

"""
    flux_lmars_combined(u_ll, u_rr, aux_ll, aux_rr, normal_direction::AbstractVector,
                        equations::CompressibleEulerPotentialTemperatureEquations2D)

Version of the low Mach number approximate Riemann solver `FluxLMARS(340)` that returns the
conservative and the nonconservative contribution of the surface flux as a tuple, see
[`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref). It is therefore used as a
single `surface_flux` instead of the tuple `(FluxLMARS(340), flux_zero)`, e.g., on GPUs.

The geopotential is continuous across interfaces, so the nonconservative gravity term, which
is proportional to the jump of the geopotential, vanishes on the surface. Hence both
contributions are given by the plain LMARS flux and no gravity term is computed here.
"""
@inline function flux_lmars_combined(u_ll, u_rr, aux_ll, aux_rr,
                                     normal_direction::AbstractVector,
                                     equations::CompressibleEulerPotentialTemperatureEquations2D)
    flux = FluxLMARS(340)(u_ll, u_rr, aux_ll, aux_rr, normal_direction, equations)
    return flux, flux
end

@inline Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_lmars_combined), ::CompressibleEulerPotentialTemperatureEquations2D) = Trixi.True()

"""
    flux_lmars_es(u_ll, u_rr, aux_ll, aux_rr, normal_direction,
                  equations::CompressibleEulerPotentialTemperatureEquations2D)

Entropy-stable and well-balanced version of the low Mach number approximate Riemann solver
[`FluxLMARS`](@ref) by
- Marco Artiano, Kieran Ricardo, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2026)
  Entropy-Stable and Well-Balanced Discontinuous Galerkin Methods for the Compressible
  Euler Equations in Vector-Invariant Form
  [arXiv: 2610.05820](https://arxiv.org/abs/2610.05820)

It returns the conservative and the nonconservative contribution of the surface flux as a
tuple, see [`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref).
"""
@inline function flux_lmars_es(u_ll, u_rr, aux_ll, aux_rr,
                               normal_direction::AbstractVector,
                               equations::CompressibleEulerPotentialTemperatureEquations2D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    _, _, _, rho_theta_ll = u_ll
    _, _, _, rho_theta_rr = u_rr

    v_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2]
    v_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2]

    norm_ = norm(normal_direction)

    # Arithmetic mean of the local speeds of sound instead of a constant
    c_ll = sqrt(equations.gamma * p_ll / rho_ll)
    c_rr = sqrt(equations.gamma * p_rr / rho_rr)
    c_avg = 0.5f0 * (c_ll + c_rr)

    rho_avg = 0.5f0 * (rho_ll + rho_rr)
    rho_mean = ln_mean(rho_ll, rho_rr)

    p_interface = 0.5f0 * (p_ll + p_rr) -
                  0.5f0 * c_avg * rho_avg * (v_rr - v_ll) / norm_
    v_interface = 0.5f0 * (v_ll + v_rr) -
                  0.5f0 / (c_avg * rho_mean) * (p_rr - p_ll) * norm_

    # Upwinded mass and momentum fluxes
    if v_interface > 0
        f1 = u_ll[1] * v_interface
        f2 = u_ll[2] * v_interface
        f3 = u_ll[3] * v_interface
        sign_v = one(f1)
    else
        f1 = u_rr[1] * v_interface
        f2 = u_rr[2] * v_interface
        f3 = u_rr[3] * v_interface
        sign_v = -one(f1)
    end

    # Entropy-stable flux of the potential temperature: the entropy-conservative mean
    # `1 / {{1/theta}}_ln` of `flux_ec` and an upwind correction scaled by the jump
    theta_ll = rho_theta_ll / rho_ll
    theta_rr = rho_theta_rr / rho_rr
    theta_mean = inv_ln_mean(rho_ll / rho_theta_ll, rho_rr / rho_theta_rr)
    theta_min = min(theta_ll, theta_rr)
    theta_avg = 0.5f0 * (theta_ll + theta_rr)
    f4 = f1 *
         (theta_mean - theta_min / (2 * theta_avg) * (theta_rr - theta_ll) * sign_v)

    flux = SVector(f1,
                   f2 + p_interface * normal_direction[1],
                   f3 + p_interface * normal_direction[2],
                   f4)

    return flux, flux
end

@inline Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_lmars_es), ::CompressibleEulerPotentialTemperatureEquations2D) = Trixi.True()

# The boundary condition must also be specialized for a combined surface flux such that it
# returns only the first contribution of the surface flux.
@inline function boundary_condition_slip_wall(u_inner, aux_inner,
                                              normal_direction::AbstractVector,
                                              x, t,
                                              surface_flux_function::Union{typeof(flux_lmars_combined),
                                                                           typeof(flux_lmars_es)},
                                              equations::CompressibleEulerPotentialTemperatureEquations2D)
    # normalize the outward pointing direction
    normal = normal_direction / norm(normal_direction)
    # compute the normal velocity
    u_normal = normal[1] * u_inner[2] + normal[2] * u_inner[3]

    # create the "external" boundary solution state
    u_boundary = SVector(u_inner[1],
                         u_inner[2] - 2 * u_normal * normal[1],
                         u_inner[3] - 2 * u_normal * normal[2],
                         u_inner[4])

    # calculate the boundary flux
    flux, _ = surface_flux_function(u_inner, u_boundary, aux_inner, aux_inner,
                                    normal_direction, equations)

    return flux
end

# Dirichlet boundary condition for the combined surface fluxes, which returns only the first
# contribution of the surface flux as above. The nonconservative gravity term vanishes on
# the boundary since the inner auxiliary variables are used on both sides.
@inline function (boundary_condition::BoundaryConditionDirichlet)(u_inner, aux_inner,
                                                                  normal_direction::AbstractVector,
                                                                  x, t,
                                                                  surface_flux_function::Union{typeof(flux_lmars_combined),
                                                                                               typeof(flux_lmars_es)},
                                                                  equations::CompressibleEulerPotentialTemperatureEquations2D)
    u_boundary = boundary_condition.boundary_value_function(x, t, equations)

    # calculate the boundary flux
    flux, _ = surface_flux_function(u_inner, u_boundary, aux_inner, aux_inner,
                                    normal_direction, equations)

    return flux
end

"""
    flux_ec(u_ll, u_rr, aux_ll, aux_rr, normal_direction::AbstractVector,
            equations::CompressibleEulerPotentialTemperatureEquations2D)

Entropy conservative two-point flux by
-  Marco Artiano, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2025)
   Structure-Preserving High-Order Methods for the Compressible Euler Equations
   in Potential Temperature Formulation for Atmospheric Flows
   (https://arxiv.org/abs/2509.10311)
"""
@inline function flux_ec(u_ll, u_rr, aux_ll, aux_rr,
                         normal_direction::AbstractVector,
                         equations::CompressibleEulerPotentialTemperatureEquations2D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2]
    _, _, _, rho_theta_ll = u_ll
    _, _, _, rho_theta_rr = u_rr
    # Compute the necessary mean values
    rho_mean = ln_mean(rho_ll, rho_rr)

    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)

    # Calculate fluxes depending on normal_direction
    f1 = rho_mean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = f1 * inv_ln_mean(rho_ll / rho_theta_ll, rho_rr / rho_theta_rr)
    return SVector(f1, f2, f3, f4)
end

"""
    flux_tec(u_ll, u_rr, aux_ll, aux_rr, normal_direction::AbstractVector,
             equations::CompressibleEulerPotentialTemperatureEquations2D)

Total energy conservative two-point flux by
-  Marco Artiano, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2025)
   Structure-Preserving High-Order Methods for the Compressible Euler Equations
   in Potential Temperature Formulation for Atmospheric Flows
   (https://arxiv.org/abs/2509.10311)
"""
@inline function flux_tec(u_ll, u_rr, aux_ll, aux_rr,
                          normal_direction::AbstractVector,
                          equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2]

    rho_theta_ll = u_ll[4]
    rho_theta_rr = u_rr[4]

    # Compute the necessary mean values
    rho_mean = ln_mean(rho_ll, rho_rr)
    gammamean = stolarsky_mean(rho_theta_ll, rho_theta_rr, equations.gamma)

    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)

    # Calculate fluxes depending on normal_direction
    f1 = rho_mean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = gammamean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    return SVector(f1, f2, f3, f4)
end

"""
    flux_etec(u_ll, u_rr, aux_ll, aux_rr, normal_direction::AbstractVector,
              equations::CompressibleEulerPotentialTemperatureEquations2D)

Entropy and total energy conservative two-point flux by
-  Marco Artiano, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2025)
   Structure-Preserving High-Order Methods for the Compressible Euler Equations
   in Potential Temperature Formulation for Atmospheric Flows
   (https://arxiv.org/abs/2509.10311)
"""
@inline function flux_etec(u_ll, u_rr, aux_ll, aux_rr,
                           normal_direction::AbstractVector,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2]
    _, _, _, rho_theta_ll = u_ll
    _, _, _, rho_theta_rr = u_rr

    gammamean = stolarsky_mean(rho_theta_ll, rho_theta_rr, equations.gamma)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)

    f4 = gammamean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f1 = f4 * ln_mean(rho_ll / rho_theta_ll, rho_rr / rho_theta_rr)
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]

    return SVector(f1, f2, f3, f4)
end

"""
    flux_etec_artiano_etal(u_ll, u_rr, aux_ll, aux_rr, normal_direction::AbstractVector,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)

Fused version of [`flux_etec`](@ref) and [`flux_nonconservative_artiano_etal`](@ref) that
computes the conservative and the nonconservative contributions in a single kernel,
returning the tuple

    flux_etec(u_ll, u_rr, aux_ll, aux_rr, n, equations)
        ± 0.5f0 * flux_nonconservative_artiano_etal(u_ll, u_rr, aux_ll, aux_rr, n, equations)

see [`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref). It is therefore used as
a single `volume_flux` instead of the tuple `(flux_etec, flux_nonconservative_artiano_etal)`,
e.g., on GPUs. The gravity term is of the form "symmetric * jump", so its contributions to
both sides differ only in their sign.
"""
@inline function flux_etec_artiano_etal(u_ll, u_rr, aux_ll, aux_rr,
                                        normal_direction::AbstractVector,
                                        equations::CompressibleEulerPotentialTemperatureEquations2D)
    # Unpack left and right state
    rho_theta_ll = u_ll[4]
    rho_theta_rr = u_rr[4]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2]

    gammamean = stolarsky_mean(rho_theta_ll, rho_theta_rr, equations.gamma)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)

    # Conservative part, cf. `flux_etec`
    f4 = gammamean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f1 = f4 * ln_mean(rho_ll / rho_theta_ll, rho_rr / rho_theta_rr)
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]

    # Nonconservative part, cf. `flux_nonconservative_artiano_etal`, scaled by 0.5
    rho_avg = stolarsky_mean(rho_ll, rho_rr, equations.gamma)
    gravity = 0.5f0 * rho_avg * (phi_rr - phi_ll)
    g2 = normal_direction[1] * gravity
    g3 = normal_direction[2] * gravity

    return SVector(f1, f2 + g2, f3 + g3, f4), SVector(f1, f2 - g2, f3 - g3, f4)
end

@inline Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_etec_artiano_etal), ::CompressibleEulerPotentialTemperatureEquations2D) = Trixi.True()

@inline function prim2cons(prim, aux,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, v1, v2, p = prim
    rho_v1 = rho * v1
    rho_v2 = rho * v2
    rho_theta = (p / equations.p_0)^(1 / equations.gamma) * equations.p_0 / equations.R
    return SVector(rho, rho_v1, rho_v2, rho_theta)
end

@inline function cons2prim(u, aux,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, rho_v1, rho_v2, rho_theta = u
    v1 = rho_v1 / rho
    v2 = rho_v2 / rho
    p = equations.K * rho_theta^equations.gamma
    return SVector(rho, v1, v2, p)
end

@inline function cons2cons(u, aux,
                           equations::CompressibleEulerPotentialTemperatureEquations2D)
    return u
end

@inline function cons2entropy(u, aux,
                              equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, rho_v1, rho_v2, rho_theta = u

    w1 = log(equations.K * (rho_theta / rho)^equations.gamma) - equations.gamma
    w4 = rho / rho_theta * equations.gamma

    return SVector(w1, zero(eltype(u)), zero(eltype(u)), w4)
end

@inline function entropy_thermodynamic(cons, aux,
                                       equations::CompressibleEulerPotentialTemperatureEquations2D)
    p = equations.K * (cons[4])^equations.gamma
    s = log(p) - equations.gamma * log(cons[1])
    S = -s * cons[1] / (equations.gamma - 1)
    return S
end

@inline function energy_total(cons, aux,
                              equations::CompressibleEulerPotentialTemperatureEquations2D)
    p = equations.p_0 * (equations.R * cons[4] / equations.p_0)^equations.gamma

    U = (p / (equations.gamma - 1) + 0.5f0 * (cons[2]^2 + cons[3]^2) / (cons[1]))

    return U
end

# Default entropy is the mathematical entropy
@inline function entropy(cons, aux,
                         equations::CompressibleEulerPotentialTemperatureEquations2D)
    entropy_thermodynamic(cons, aux, equations)
end

@inline function pressure(cons, aux,
                          equations::CompressibleEulerPotentialTemperatureEquations2D)
    p = equations.K * exp(equations.gamma * log(cons[4]))
    return p
end

@inline function energy_kinetic(cons, aux,
                                equations::CompressibleEulerPotentialTemperatureEquations2D)
    return 0.5f0 * (cons[2]^2 + cons[3]^2) / (cons[1])
end

@inline function max_abs_speeds(u, aux,
                                equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho, v1, v2, p = cons2prim(u, aux, equations)
    c = sqrt(equations.gamma * p / rho)

    return abs(v1) + c, abs(v2) + c
end

@inline function max_abs_speed_naive(u_ll, u_rr, aux_ll, aux_rr,
                                     normal_direction::AbstractVector,
                                     equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    # Calculate normal velocities and sound speed
    # left
    v_ll = (v1_ll * normal_direction[1]
            +
            v2_ll * normal_direction[2])
    c_ll = sqrt(equations.gamma * p_ll / rho_ll)
    # right
    v_rr = (v1_rr * normal_direction[1]
            +
            v2_rr * normal_direction[2])
    c_rr = sqrt(equations.gamma * p_rr / rho_rr)

    return max(abs(v_ll), abs(v_rr)) + max(c_ll, c_rr) * norm(normal_direction)
end

# Less "cautious", i.e., less overestimating `λ_max` compared to `max_abs_speed_naive`
@inline function max_abs_speed(u_ll, u_rr, aux_ll, aux_rr,
                               normal_direction::AbstractVector,
                               equations::CompressibleEulerPotentialTemperatureEquations2D)
    rho_ll, v1_ll, v2_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    # Calculate normal velocities and sound speeds
    # left
    v_ll = (v1_ll * normal_direction[1]
            +
            v2_ll * normal_direction[2])
    c_ll = sqrt(equations.gamma * p_ll / rho_ll)
    # right
    v_rr = (v1_rr * normal_direction[1]
            +
            v2_rr * normal_direction[2])
    c_rr = sqrt(equations.gamma * p_rr / rho_rr)

    norm_ = norm(normal_direction)
    return max(abs(v_ll) + c_ll * norm_,
               abs(v_rr) + c_rr * norm_)
end
end # @muladd
