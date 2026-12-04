# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

@doc raw"""
    CompressibleEulerTotalEnergyEquations3D(; c_p, c_v, gravity)

The compressible Euler equations with gravity
```math
\frac{\partial}{\partial t}
\begin{pmatrix}
\rho \\ \rho v_1 \\ \rho v_2 \\ \rho v_3 \\ \rho e
\end{pmatrix}
+
\frac{\partial}{\partial x}
\begin{pmatrix}
\rho v_1 \\ \rho v_1^2 + p \\ \rho v_1 v_2 \\ \rho v_1 v_3 \\ ( \rho e + p) v_1
\end{pmatrix}
+
\frac{\partial}{\partial y}
\begin{pmatrix}
\rho v_2 \\ \rho v_1 v_2 \\ \rho v_2^2 + p \\ \rho v_2 v_3 \\ ( \rho e + p) v_2
\end{pmatrix}
+
\frac{\partial}{\partial z}
\begin{pmatrix}
\rho v_3 \\ \rho v_1 v_3 \\ \rho v_2 v_3 \\ \rho v_3^2 + p \\ ( \rho e + p) v_3
\end{pmatrix}
=
\begin{pmatrix}
0 \\ -\rho \frac{\partial}{\partial x} \phi \\ -\rho \frac{\partial}{\partial y} \phi \\
-\rho \frac{\partial}{\partial z} \phi \\ 0
\end{pmatrix}
```
for an ideal gas with ratio of specific heats ``\gamma = c_p / c_v``
in three space dimensions.
Here, ``\rho`` is the density, ``v_1``, ``v_2``, ``v_3`` the velocities, ``\phi`` the
gravitational potential, and ``e`` the specific total energy, which includes the
internal, kinetic, **and potential** energy, such that
```math
p = (\gamma - 1) \left( \rho e - \frac{1}{2} \rho (v_1^2+v_2^2+v_3^2) - \rho \phi \right)
```
is the pressure. In contrast to the [`CompressibleEulerEnergyEquations3D`](@ref),
whose energy does not include the potential energy, the total energy is conserved and
gravity enters only the momentum equations.

The geopotential ``\phi`` is the only auxiliary variable, see `Trixi.nauxvariables`. Its
values are given by the function `aux_field(x, equations)` passed to
`SemidiscretizationHyperbolic`, e.g., [`aux_field_gravity_earth`](@ref). Thus,
the pointwise functions take the auxiliary variables `aux = SVector(phi)` as additional
argument after the state, e.g., `flux(u, aux, normal_direction, equations)` or
`flux_ranocha(u_ll, u_rr, aux_ll, aux_rr, normal_direction, equations)`.

References:
- Souza et al. (2023)
  The Flux-Differencing Discontinuous Galerkin Method Applied to an Idealized Fully
  Compressible Nonhydrostatic Dry Atmosphere
  [DOI: 10.1029/2022MS003527](https://doi.org/10.1029/2022MS003527)
- Waruszewski et al. (2022)
  Entropy stable discontinuous Galerkin methods for balance laws in non-conservative form:
  Applications to the Euler equations with gravity
  [DOI: 10.1016/j.jcp.2022.111507](https://doi.org/10.1016/j.jcp.2022.111507)
"""
struct CompressibleEulerTotalEnergyEquations3D{RealT <: Real} <:
       AbstractCompressibleEulerEquations{3, 5}
    p_0::RealT # reference pressure in Pa
    c_p::RealT # specific heat at constant pressure in J/(kg K)
    c_v::RealT # specific heat at constant volume in J/(kg K)
    g::RealT # gravitational acceleration in m/s²
    R::RealT # gas constant in J/(kg K)
    gamma::RealT # ratio of specific heats
    inv_gamma_minus_one::RealT # = inv(gamma - 1); can be used to write slow divisions as fast multiplications
    function CompressibleEulerTotalEnergyEquations3D(; c_p, c_v,
                                                     gravity)
        c_p, c_v, g = promote(c_p, c_v, gravity)
        p_0 = 100_000
        R = c_p - c_v
        gamma = c_p / c_v
        inv_gamma_minus_one = inv(gamma - 1)
        return new{typeof(c_p)}(p_0, c_p, c_v, g, R,
                                gamma,
                                inv_gamma_minus_one)
    end
end

# Together with the specialization of `Adapt.adapt_structure` in Trixi.jl,
# this allows to move semidiscretizations and their components including
# the equations to GPUs and adapt the floating point type, e.g.,
# to `Float32` to improve performance on GPUs.
function Base.similar(equations::CompressibleEulerTotalEnergyEquations3D,
                      ::Type{NewRealT}) where {NewRealT}
    c_p, c_v, gravity = convert.(NewRealT, (equations.c_p, equations.c_v, equations.g))
    return CompressibleEulerTotalEnergyEquations3D(; c_p, c_v, gravity)
end

function varnames(::typeof(cons2cons),
                  ::CompressibleEulerTotalEnergyEquations3D)
    ("rho", "rho_v1", "rho_v2", "rho_v3", "rho_e")
end
function varnames(::typeof(cons2prim),
                  ::CompressibleEulerTotalEnergyEquations3D)
    ("rho", "v1", "v2", "v3", "p")
end

@inline Trixi.nauxvariables(::CompressibleEulerTotalEnergyEquations3D) = 1

Trixi.auxvarnames(::CompressibleEulerTotalEnergyEquations3D) = ("phi",)

have_nonconservative_terms(::CompressibleEulerTotalEnergyEquations3D) = Trixi.True()

# Calculate 1D flux for a single point
@inline function flux(u, aux, normal_direction::AbstractVector,
                      equations::CompressibleEulerTotalEnergyEquations3D)
    rho_e = energy_total(u, aux, equations)
    rho, v1, v2, v3, p = cons2prim(u, aux, equations)

    v_normal = v1 * normal_direction[1] + v2 * normal_direction[2] +
               v3 * normal_direction[3]
    rho_v_normal = rho * v_normal
    f1 = rho_v_normal
    f2 = rho_v_normal * v1 + p * normal_direction[1]
    f3 = rho_v_normal * v2 + p * normal_direction[2]
    f4 = rho_v_normal * v3 + p * normal_direction[3]
    f5 = (rho_e + p) * v_normal
    return SVector(f1, f2, f3, f4, f5)
end

# There are no separate auxiliary variables outside of the domain, so the inner ones are
# used on both sides. Since the mirrored state has the same density, pressure, and
# geopotential, the total energy is the same on both sides as well.
@inline function boundary_condition_slip_wall(u_inner, aux_inner,
                                              normal_direction::AbstractVector,
                                              x, t,
                                              surface_flux_functions,
                                              equations::CompressibleEulerTotalEnergyEquations3D)
    surface_flux_function, nonconservative_flux_function = surface_flux_functions

    # normalize the outward pointing direction
    normal = normal_direction / norm(normal_direction)

    # compute the normal momentum
    u_normal = normal[1] * u_inner[2] + normal[2] * u_inner[3] + normal[3] * u_inner[4]

    # create the "external" boundary solution state
    u_boundary = SVector(u_inner[1],
                         u_inner[2] - 2 * u_normal * normal[1],
                         u_inner[3] - 2 * u_normal * normal[2],
                         u_inner[4] - 2 * u_normal * normal[3],
                         u_inner[5])

    # calculate the boundary flux
    flux = surface_flux_function(u_inner, u_boundary, aux_inner, aux_inner,
                                 normal_direction, equations)
    noncons_flux = nonconservative_flux_function(u_inner, u_boundary,
                                                 aux_inner, aux_inner,
                                                 normal_direction, equations)
    return flux, noncons_flux
end

# The boundary condition must also be specialized for a combined surface flux such that it
# returns only the first contribution of the surface flux.
@inline function boundary_condition_slip_wall(u_inner, aux_inner,
                                              normal_direction::AbstractVector,
                                              x, t,
                                              surface_flux_function::typeof(flux_lmars_combined),
                                              equations::CompressibleEulerTotalEnergyEquations3D)
    # normalize the outward pointing direction
    normal = normal_direction / norm(normal_direction)

    # compute the normal momentum
    u_normal = normal[1] * u_inner[2] + normal[2] * u_inner[3] + normal[3] * u_inner[4]

    # create the "external" boundary solution state
    u_boundary = SVector(u_inner[1],
                         u_inner[2] - 2 * u_normal * normal[1],
                         u_inner[3] - 2 * u_normal * normal[2],
                         u_inner[4] - 2 * u_normal * normal[3],
                         u_inner[5])

    # calculate the boundary flux
    flux, _ = surface_flux_function(u_inner, u_boundary, aux_inner, aux_inner,
                                    normal_direction, equations)

    return flux
end

# Dirichlet boundary condition for the combined surface flux, which returns only the first
# contribution of the surface flux as above. The nonconservative gravity term vanishes on
# the boundary since the inner auxiliary variables are used on both sides.
@inline function (boundary_condition::BoundaryConditionDirichlet)(u_inner, aux_inner,
                                                                  normal_direction::AbstractVector,
                                                                  x, t,
                                                                  surface_flux_function::typeof(flux_lmars_combined),
                                                                  equations::CompressibleEulerTotalEnergyEquations3D)
    u_boundary = boundary_condition.boundary_value_function(x, t, equations)

    # calculate the boundary flux
    flux, _ = surface_flux_function(u_inner, u_boundary, aux_inner, aux_inner,
                                    normal_direction, equations)

    return flux
end

"""
    flux_nonconservative_isothermal(u_ll, u_rr, aux_ll, aux_rr,
                                    normal_direction::AbstractVector,
                                    equations::CompressibleEulerTotalEnergyEquations3D)

Well-balanced gravity term for an isothermal background state, see
[`flux_nonconservative_isothermal`](@ref) for the
[`CompressibleEulerEnergyEquations3D`](@ref) and
-  Marco Artiano, Oswald Knoth, Peter Spichtinger, Hendrik Ranocha (2025)
   Structure-Preserving High-Order Methods for the Compressible Euler Equations
   in Potential Temperature Formulation for Atmospheric Flows
   (https://arxiv.org/abs/2509.10311)

Since the total energy includes the potential energy, gravity enters only the momentum
equations. Combined with the conservative fluxes [`flux_ranocha`](@ref) or
[`flux_chandrashekar`](@ref), the resulting volume terms are entropy conservative for
isothermal states, see [`flux_nonconservative_waruszewski_etal`](@ref) for the general
case.
"""
@inline function flux_nonconservative_isothermal(u_ll, u_rr, aux_ll, aux_rr,
                                                 normal_direction::AbstractVector,
                                                 equations::CompressibleEulerTotalEnergyEquations3D)
    rho_ll = u_ll[1]
    rho_rr = u_rr[1]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]

    gravity = ln_mean(rho_ll, rho_rr) * (phi_rr - phi_ll)
    return SVector(zero(eltype(u_ll)),
                   normal_direction[1] * gravity,
                   normal_direction[2] * gravity,
                   normal_direction[3] * gravity,
                   zero(eltype(u_ll)))
end

"""
    flux_nonconservative_waruszewski_etal(u_ll, u_rr, aux_ll, aux_rr,
                                          normal_direction::AbstractVector,
                                          equations::CompressibleEulerTotalEnergyEquations3D)

Gravity term of the momentum equations by
-  Maciej Waruszewski and Jeremy E. Kozdon and Lucas C. Wilcox and Thomas H. Gibson and Francis X. Giraldo (2022),
   Entropy stable discontinuous {G}alerkin methods for balance laws
   in non-conservative form: Applications to the {E}uler equations with gravity
   [DOI: 10.1016/j.jcp.2022.111507](https://doi.org/10.1016/j.jcp.2022.111507)

In contrast to [`flux_nonconservative_isothermal`](@ref), it depends on the inverse
temperature ``b = \\varrho / (2 p)`` and is of the form "local * jump". Combined with the
conservative fluxes [`flux_ranocha`](@ref) or [`flux_chandrashekar`](@ref), the resulting
volume terms are entropy conservative. Both gravity terms coincide for isothermal states,
which are thus well balanced.
"""
@inline function flux_nonconservative_waruszewski_etal(u_ll, u_rr, aux_ll, aux_rr,
                                                       normal_direction::AbstractVector,
                                                       equations::CompressibleEulerTotalEnergyEquations3D)
    rho_ll = u_ll[1]
    rho_rr = u_rr[1]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]

    # Factor of the density of the gravity term of the momentum of Eq. (73d), where
    # `b = rho / (2 p)`
    b_ll = 0.5f0 * rho_ll / pressure(u_ll, aux_ll, equations)
    b_rr = 0.5f0 * rho_rr / pressure(u_rr, aux_rr, equations)
    b_factor = 0.5f0 * (b_ll + b_rr) / b_ll

    gravity = ln_mean(rho_ll, rho_rr) * b_factor * (phi_rr - phi_ll)
    return SVector(zero(eltype(u_ll)),
                   normal_direction[1] * gravity,
                   normal_direction[2] * gravity,
                   normal_direction[3] * gravity,
                   zero(eltype(u_ll)))
end

"""
    flux_nonconservative_souza_etal(u_ll, u_rr, aux_ll, aux_rr,
                                    normal_direction::AbstractVector,
                                    equations::CompressibleEulerTotalEnergyEquations3D)

Gravity term of the momentum equations with the arithmetic mean of the density by
-  Souza et al.
   The Flux-Differencing Discontinuous {G}alerkin Method Applied to
   an Idealized Fully Compressible Nonhydrostatic Dry Atmosphere
   [DOI: 10.1029/2022MS003527] (https://doi.org/10.1029/2022MS003527)

See also [`flux_kennedy_gruber_souza_etal`](@ref) for a fused version.
"""
@inline function flux_nonconservative_souza_etal(u_ll, u_rr, aux_ll, aux_rr,
                                                 normal_direction::AbstractVector,
                                                 equations::CompressibleEulerTotalEnergyEquations3D)
    rho_ll = u_ll[1]
    rho_rr = u_rr[1]
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]

    gravity = 0.5f0 * (rho_ll + rho_rr) * (phi_rr - phi_ll)
    return SVector(zero(eltype(u_ll)),
                   normal_direction[1] * gravity,
                   normal_direction[2] * gravity,
                   normal_direction[3] * gravity,
                   zero(eltype(u_ll)))
end

# Since the total energy includes the potential energy, all conservative two-point fluxes
# below are the ones of the compressible Euler equations without gravity plus the
# potential energy `phi_avg` transported with the mass flux in the energy flux. This keeps
# them consistent with `flux`, and the resulting volume terms are entropy conservative
# together with `flux_nonconservative_waruszewski_etal` if the fluxes without gravity are.

"""
    flux_shima_etal(u_ll, u_rr, aux_ll, aux_rr,
                    normal_direction::AbstractVector,
                    equations::CompressibleEulerTotalEnergyEquations3D)

This flux is a modification of the original kinetic energy preserving two-point flux by
- Yuichi Kuya, Kosuke Totani and Soshi Kawai (2018)
  Kinetic energy and entropy preserving schemes for compressible flows
  by split convective forms
  [DOI: 10.1016/j.jcp.2018.08.058](https://doi.org/10.1016/j.jcp.2018.08.058)

The modification is in the energy flux to guarantee pressure equilibrium and was developed by
- Nao Shima, Yuichi Kuya, Yoshiharu Tamaki, Soshi Kawai (JCP 2020)
  Preventing spurious pressure oscillations in split convective form discretizations for
  compressible flows
  [DOI: 10.1016/j.jcp.2020.110060](https://doi.org/10.1016/j.jcp.2020.110060)
"""
@inline function flux_shima_etal(u_ll, u_rr, aux_ll, aux_rr,
                                 normal_direction::AbstractVector,
                                 equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2] +
                 v3_ll * normal_direction[3]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2] +
                 v3_rr * normal_direction[3]

    # Average each factor of products in flux
    rho_avg = 0.5f0 * (rho_ll + rho_rr)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    v3_avg = 0.5f0 * (v3_ll + v3_rr)
    v_dot_n_avg = 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)
    phi_avg = 0.5f0 * (phi_ll + phi_rr)
    velocity_square_avg = 0.5f0 * (v1_ll * v1_rr + v2_ll * v2_rr + v3_ll * v3_rr)

    # Calculate fluxes depending on normal_direction
    f1 = rho_avg * v_dot_n_avg
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = f1 * v3_avg + p_avg * normal_direction[3]
    f5 = (f1 * (velocity_square_avg + phi_avg) +
          p_avg * v_dot_n_avg * equations.inv_gamma_minus_one
          + 0.5f0 * (p_ll * v_dot_n_rr + p_rr * v_dot_n_ll))

    return SVector(f1, f2, f3, f4, f5)
end

"""
    flux_kennedy_gruber(u_ll, u_rr, aux_ll, aux_rr,
                        normal_direction::AbstractVector,
                        equations::CompressibleEulerTotalEnergyEquations3D)

Kinetic energy preserving two-point flux by
- Kennedy and Gruber (2008)
  Reduced aliasing formulations of the convective terms within the
  Navier-Stokes equations for a compressible fluid
  [DOI: 10.1016/j.jcp.2007.09.020](https://doi.org/10.1016/j.jcp.2007.09.020)

Here, the specific total energy includes the potential energy as in Souza et al. (2023).
See also [`flux_kennedy_gruber_souza_etal`](@ref).
"""
@inline function flux_kennedy_gruber(u_ll, u_rr, aux_ll, aux_rr,
                                     normal_direction::AbstractVector,
                                     equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_e_ll = energy_total(u_ll, aux_ll, equations)
    rho_e_rr = energy_total(u_rr, aux_rr, equations)
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    # Average each factor of products in flux
    rho_avg = 0.5f0 * (rho_ll + rho_rr)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    v3_avg = 0.5f0 * (v3_ll + v3_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)
    e_avg = 0.5f0 * (rho_e_ll / rho_ll + rho_e_rr / rho_rr)

    v_dot_n_avg = v1_avg * normal_direction[1] + v2_avg * normal_direction[2] +
                  v3_avg * normal_direction[3]

    # Calculate fluxes depending on normal_direction
    f1 = rho_avg * v_dot_n_avg
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = f1 * v3_avg + p_avg * normal_direction[3]
    f5 = f1 * e_avg + p_avg * v_dot_n_avg

    return SVector(f1, f2, f3, f4, f5)
end

"""
    flux_kennedy_gruber_souza_etal(u_ll, u_rr, aux_ll, aux_rr,
                                   normal_direction::AbstractVector,
                                   equations::CompressibleEulerTotalEnergyEquations3D)

Fused version of [`flux_kennedy_gruber`](@ref) and [`flux_nonconservative_souza_etal`](@ref)
that computes the conservative and the nonconservative contributions in a single kernel,
returning the tuple

    flux_kennedy_gruber(u_ll, u_rr, aux_ll, aux_rr, n, equations)
        ± 0.5f0 * flux_nonconservative_souza_etal(u_ll, u_rr, aux_ll, aux_rr, n, equations)

see [`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref). It is therefore used as
a single `volume_flux` instead of the tuple
`(flux_kennedy_gruber, flux_nonconservative_souza_etal)`.
"""
@inline function flux_kennedy_gruber_souza_etal(u_ll, u_rr, aux_ll, aux_rr,
                                                normal_direction::AbstractVector,
                                                equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_e_ll = energy_total(u_ll, aux_ll, equations)
    rho_e_rr = energy_total(u_rr, aux_rr, equations)
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    # Average each factor of products in flux
    rho_avg = 0.5f0 * (rho_ll + rho_rr)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    v3_avg = 0.5f0 * (v3_ll + v3_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)
    e_avg = 0.5f0 * (rho_e_ll / rho_ll + rho_e_rr / rho_rr)

    v_dot_n_avg = v1_avg * normal_direction[1] + v2_avg * normal_direction[2] +
                  v3_avg * normal_direction[3]

    # Conservative part, cf. `flux_kennedy_gruber`
    f1 = rho_avg * v_dot_n_avg
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = f1 * v3_avg + p_avg * normal_direction[3]
    f5 = f1 * e_avg + p_avg * v_dot_n_avg

    # Nonconservative part, cf. `flux_nonconservative_souza_etal`, scaled by 0.5
    gravity = 0.5f0 * rho_avg * (phi_rr - phi_ll)
    g2 = normal_direction[1] * gravity
    g3 = normal_direction[2] * gravity
    g4 = normal_direction[3] * gravity

    return SVector(f1, f2 + g2, f3 + g3, f4 + g4, f5),
           SVector(f1, f2 - g2, f3 - g3, f4 - g4, f5)
end

@inline Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_kennedy_gruber_souza_etal), ::CompressibleEulerTotalEnergyEquations3D) = Trixi.True()

"""
    flux_chandrashekar(u_ll, u_rr, aux_ll, aux_rr,
                       normal_direction::AbstractVector,
                       equations::CompressibleEulerTotalEnergyEquations3D)

Entropy conserving two-point flux by
- Chandrashekar (2013)
  Kinetic Energy Preserving and Entropy Stable Finite Volume Schemes
  for Compressible Euler and Navier-Stokes Equations
  [DOI: 10.4208/cicp.170712.010313a](https://doi.org/10.4208/cicp.170712.010313a)
"""
@inline function flux_chandrashekar(u_ll, u_rr, aux_ll, aux_rr,
                                    normal_direction::AbstractVector,
                                    equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]

    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2] +
                 v3_ll * normal_direction[3]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2] +
                 v3_rr * normal_direction[3]

    beta_ll = 0.5f0 * rho_ll / p_ll
    beta_rr = 0.5f0 * rho_rr / p_rr
    specific_kin_ll = 0.5f0 * (v1_ll^2 + v2_ll^2 + v3_ll^2)
    specific_kin_rr = 0.5f0 * (v1_rr^2 + v2_rr^2 + v3_rr^2)

    # Compute the necessary mean values
    rho_avg = 0.5f0 * (rho_ll + rho_rr)
    rho_mean = ln_mean(rho_ll, rho_rr)
    beta_mean = ln_mean(beta_ll, beta_rr)
    beta_avg = 0.5f0 * (beta_ll + beta_rr)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    v3_avg = 0.5f0 * (v3_ll + v3_rr)
    p_mean = 0.5f0 * rho_avg / beta_avg
    phi_avg = 0.5f0 * (phi_ll + phi_rr)
    velocity_square_avg = specific_kin_ll + specific_kin_rr

    # Multiply with average of normal velocities
    f1 = rho_mean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f2 = f1 * v1_avg + p_mean * normal_direction[1]
    f3 = f1 * v2_avg + p_mean * normal_direction[2]
    f4 = f1 * v3_avg + p_mean * normal_direction[3]
    f5 = f1 *
         (0.5f0 * (equations.inv_gamma_minus_one / beta_mean - velocity_square_avg) +
          phi_avg) +
         f2 * v1_avg + f3 * v2_avg + f4 * v3_avg

    return SVector(f1, f2, f3, f4, f5)
end

"""
    flux_ranocha(u_ll, u_rr, aux_ll, aux_rr,
                 normal_direction::AbstractVector,
                 equations::CompressibleEulerTotalEnergyEquations3D)

Entropy conserving and kinetic energy preserving two-point flux by
- Hendrik Ranocha (2018)
  Generalised Summation-by-Parts Operators and Entropy Stability of Numerical Methods
  for Hyperbolic Balance Laws
  [PhD thesis, TU Braunschweig](https://cuvillier.de/en/shop/publications/7743)
See also
- Hendrik Ranocha (2020)
  Entropy Conserving and Kinetic Energy Preserving Numerical Methods for
  the Euler Equations Using Summation-by-Parts Operators
  [Proceedings of ICOSAHOM 2018](https://doi.org/10.1007/978-3-030-39647-3_42)
"""
@inline function flux_ranocha(u_ll, u_rr, aux_ll, aux_rr,
                              normal_direction::AbstractVector,
                              equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2] +
                 v3_ll * normal_direction[3]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2] +
                 v3_rr * normal_direction[3]

    # Compute the necessary mean values
    rho_mean = ln_mean(rho_ll, rho_rr)
    # Algebraically equivalent to `inv_ln_mean(rho_ll / p_ll, rho_rr / p_rr)`
    # in exact arithmetic since
    #     log((ϱₗ/pₗ) / (ϱᵣ/pᵣ)) / (ϱₗ/pₗ - ϱᵣ/pᵣ)
    #   = pₗ pᵣ log((ϱₗ pᵣ) / (ϱᵣ pₗ)) / (ϱₗ pᵣ - ϱᵣ pₗ)
    inv_rho_p_mean = p_ll * p_rr * inv_ln_mean(rho_ll * p_rr, rho_rr * p_ll)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    v3_avg = 0.5f0 * (v3_ll + v3_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)
    phi_avg = 0.5f0 * (phi_ll + phi_rr)
    velocity_square_avg = 0.5f0 * (v1_ll * v1_rr + v2_ll * v2_rr + v3_ll * v3_rr)

    # Calculate fluxes depending on normal_direction
    f1 = rho_mean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = f1 * v3_avg + p_avg * normal_direction[3]
    f5 = (f1 * (velocity_square_avg + inv_rho_p_mean * equations.inv_gamma_minus_one +
           phi_avg)
          +
          0.5f0 * (p_ll * v_dot_n_rr + p_rr * v_dot_n_ll))

    return SVector(f1, f2, f3, f4, f5)
end

"""
    flux_ranocha_waruszewski_etal(u_ll, u_rr, aux_ll, aux_rr,
                                  normal_direction::AbstractVector,
                                  equations::CompressibleEulerTotalEnergyEquations3D)

Fused version of [`flux_ranocha`](@ref) and [`flux_nonconservative_waruszewski_etal`](@ref)
that computes the conservative and the nonconservative contributions in a single kernel,
returning the tuple

    flux_ranocha(u_ll, u_rr, aux_ll, aux_rr, n, equations)
        + 0.5f0 * flux_nonconservative_waruszewski_etal(u_ll, u_rr, aux_ll, aux_rr, n, equations),
    flux_ranocha(u_ll, u_rr, aux_ll, aux_rr, n, equations)
        + 0.5f0 * flux_nonconservative_waruszewski_etal(u_rr, u_ll, aux_rr, aux_ll, n, equations)

see [`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref). It is therefore used as
a single `volume_flux` instead of the tuple
`(flux_ranocha, flux_nonconservative_waruszewski_etal)`, e.g., on GPUs. The resulting volume
terms are entropy conservative.
"""
@inline function flux_ranocha_waruszewski_etal(u_ll, u_rr, aux_ll, aux_rr,
                                               normal_direction::AbstractVector,
                                               equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)
    phi_ll = aux_ll[1]
    phi_rr = aux_rr[1]
    v_dot_n_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2] +
                 v3_ll * normal_direction[3]
    v_dot_n_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2] +
                 v3_rr * normal_direction[3]

    # Conservative part, cf. `flux_ranocha`
    rho_mean = ln_mean(rho_ll, rho_rr)
    inv_rho_p_mean = p_ll * p_rr * inv_ln_mean(rho_ll * p_rr, rho_rr * p_ll)
    v1_avg = 0.5f0 * (v1_ll + v1_rr)
    v2_avg = 0.5f0 * (v2_ll + v2_rr)
    v3_avg = 0.5f0 * (v3_ll + v3_rr)
    p_avg = 0.5f0 * (p_ll + p_rr)
    phi_avg = 0.5f0 * (phi_ll + phi_rr)
    velocity_square_avg = 0.5f0 * (v1_ll * v1_rr + v2_ll * v2_rr + v3_ll * v3_rr)

    f1 = rho_mean * 0.5f0 * (v_dot_n_ll + v_dot_n_rr)
    f2 = f1 * v1_avg + p_avg * normal_direction[1]
    f3 = f1 * v2_avg + p_avg * normal_direction[2]
    f4 = f1 * v3_avg + p_avg * normal_direction[3]
    f5 = (f1 * (velocity_square_avg + inv_rho_p_mean * equations.inv_gamma_minus_one +
           phi_avg)
          +
          0.5f0 * (p_ll * v_dot_n_rr + p_rr * v_dot_n_ll))
    f = SVector(f1, f2, f3, f4, f5)

    # Nonconservative parts, cf. `flux_nonconservative_waruszewski_etal`, scaled by 0.5.
    # Since the factor `b_avg / b` depends on the local state, they differ on both sides.
    b_ll = 0.5f0 * rho_ll / p_ll
    b_rr = 0.5f0 * rho_rr / p_rr
    b_avg = 0.5f0 * (b_ll + b_rr)
    gravity = 0.5f0 * rho_mean * b_avg * (phi_rr - phi_ll)
    gravity_ll = gravity / b_ll
    gravity_rr = -gravity / b_rr
    g_ll = SVector(zero(gravity), normal_direction[1] * gravity_ll,
                   normal_direction[2] * gravity_ll, normal_direction[3] * gravity_ll,
                   zero(gravity))
    g_rr = SVector(zero(gravity), normal_direction[1] * gravity_rr,
                   normal_direction[2] * gravity_rr, normal_direction[3] * gravity_rr,
                   zero(gravity))

    return f + g_ll, f + g_rr
end

@inline Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_ranocha_waruszewski_etal), ::CompressibleEulerTotalEnergyEquations3D) = Trixi.True()

"""
    FluxLMARS(c)(u_ll, u_rr, aux_ll, aux_rr,
                 normal_direction::AbstractVector,
                 equations::CompressibleEulerTotalEnergyEquations3D)

Low Mach number approximate Riemann solver (LMARS) for atmospheric flows using
an estimate `c` of the speed of sound.

References:
- Xi Chen et al. (2013)
  A Control-Volume Model of the Compressible Euler Equations with a Vertical
  Lagrangian Coordinate
  [DOI: 10.1175/MWR-D-12-00129.1](https://doi.org/10.1175/mwr-d-12-00129.1)

See also [`flux_lmars_combined`](@ref).
"""
@inline function (flux_lmars::FluxLMARS)(u_ll, u_rr, aux_ll, aux_rr,
                                         normal_direction::AbstractVector,
                                         equations::CompressibleEulerTotalEnergyEquations3D)
    return lmars_flux(u_ll, u_rr, aux_ll, aux_rr, normal_direction,
                      flux_lmars.speed_of_sound, equations)
end

@inline function lmars_flux(u_ll, u_rr, aux_ll, aux_rr,
                            normal_direction::AbstractVector, c,
                            equations::CompressibleEulerTotalEnergyEquations3D)
    # Unpack left and right state
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    v_ll = v1_ll * normal_direction[1] + v2_ll * normal_direction[2] +
           v3_ll * normal_direction[3]
    v_rr = v1_rr * normal_direction[1] + v2_rr * normal_direction[2] +
           v3_rr * normal_direction[3]

    # Note that this is the same as computing v_ll and v_rr with a normalized normal vector
    # and then multiplying v by `norm_` again, but this version is slightly faster.
    norm_ = norm(normal_direction)

    rho = 0.5f0 * (rho_ll + rho_rr)
    p = 0.5f0 * (p_ll + p_rr) - 0.5f0 * c * rho * (v_rr - v_ll) / norm_
    v = 0.5f0 * (v_ll + v_rr) - 1 / (2 * c * rho) * (p_rr - p_ll) * norm_

    # We treat the energy term analogous to the potential temperature term in the paper by
    # Chen et al., i.e. we use p_ll and p_rr, and not p
    if v >= 0
        f1, f2, f3, f4, f5 = v * u_ll
        f5 = f5 + p_ll * v
    else
        f1, f2, f3, f4, f5 = v * u_rr
        f5 = f5 + p_rr * v
    end

    return SVector(f1,
                   f2 + p * normal_direction[1],
                   f3 + p * normal_direction[2],
                   f4 + p * normal_direction[3],
                   f5)
end

"""
    flux_lmars_combined(u_ll, u_rr, aux_ll, aux_rr,
                        normal_direction::AbstractVector,
                        equations::CompressibleEulerTotalEnergyEquations3D)

Version of the low Mach number approximate Riemann solver `FluxLMARS(340)` that returns the
conservative and the nonconservative contribution of the surface flux as a tuple, see
[`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref). It is therefore used as a
single `surface_flux` instead of the tuple `(FluxLMARS(340), flux_zero)`.

The geopotential is continuous across interfaces, so the nonconservative gravity term, which
is proportional to the jump of the geopotential, vanishes on the surface. Hence both
contributions are given by the plain LMARS flux and no gravity term is computed here.
"""
@inline function flux_lmars_combined(u_ll, u_rr, aux_ll, aux_rr,
                                     normal_direction::AbstractVector,
                                     equations::CompressibleEulerTotalEnergyEquations3D)
    flux = lmars_flux(u_ll, u_rr, aux_ll, aux_rr, normal_direction, 340, equations)
    return flux, flux
end

@inline Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_lmars_combined), ::CompressibleEulerTotalEnergyEquations3D) = Trixi.True()

# Calculate maximum wave speed for local Lax-Friedrichs-type dissipation as the
# maximum velocity magnitude plus the maximum speed of sound
@inline function max_abs_speed_naive(u_ll, u_rr, aux_ll, aux_rr,
                                     normal_direction::AbstractVector,
                                     equations::CompressibleEulerTotalEnergyEquations3D)
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    # Calculate normal velocities and sound speed
    # left
    v_ll = (v1_ll * normal_direction[1]
            + v2_ll * normal_direction[2]
            + v3_ll * normal_direction[3])
    c_ll = sqrt(equations.gamma * p_ll / rho_ll)
    # right
    v_rr = (v1_rr * normal_direction[1]
            + v2_rr * normal_direction[2]
            + v3_rr * normal_direction[3])
    c_rr = sqrt(equations.gamma * p_rr / rho_rr)

    return max(abs(v_ll), abs(v_rr)) + max(c_ll, c_rr) * norm(normal_direction)
end

# Less "cautious", i.e., less overestimating `λ_max` compared to `max_abs_speed_naive`
@inline function max_abs_speed(u_ll, u_rr, aux_ll, aux_rr,
                               normal_direction::AbstractVector,
                               equations::CompressibleEulerTotalEnergyEquations3D)
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll = cons2prim(u_ll, aux_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr = cons2prim(u_rr, aux_rr, equations)

    # Calculate normal velocities and sound speeds
    # left
    v_ll = (v1_ll * normal_direction[1]
            + v2_ll * normal_direction[2]
            + v3_ll * normal_direction[3])
    c_ll = sqrt(equations.gamma * p_ll / rho_ll)
    # right
    v_rr = (v1_rr * normal_direction[1]
            + v2_rr * normal_direction[2]
            + v3_rr * normal_direction[3])
    c_rr = sqrt(equations.gamma * p_rr / rho_rr)

    norm_ = norm(normal_direction)
    return max(abs(v_ll) + c_ll * norm_, abs(v_rr) + c_rr * norm_)
end

@inline function max_abs_speeds(u, aux,
                                equations::CompressibleEulerTotalEnergyEquations3D)
    rho, v1, v2, v3, p = cons2prim(u, aux, equations)
    c = sqrt(equations.gamma * p / rho)

    return abs(v1) + c, abs(v2) + c, abs(v3) + c
end

# Convert conservative variables to primitive
@inline function cons2prim(u, aux,
                           equations::CompressibleEulerTotalEnergyEquations3D)
    rho, rho_v1, rho_v2, rho_v3, rho_e = u
    phi = aux[1]

    v1 = rho_v1 / rho
    v2 = rho_v2 / rho
    v3 = rho_v3 / rho
    p = (equations.gamma - 1) *
        (rho_e - 0.5f0 * (rho_v1 * v1 + rho_v2 * v2 + rho_v3 * v3) - rho * phi)

    return SVector(rho, v1, v2, v3, p)
end

# Convert conservative variables to entropy
@inline function cons2entropy(u, aux,
                              equations::CompressibleEulerTotalEnergyEquations3D)
    rho, rho_v1, rho_v2, rho_v3, rho_e = u
    phi = aux[1]

    v1 = rho_v1 / rho
    v2 = rho_v2 / rho
    v3 = rho_v3 / rho
    v_square = v1^2 + v2^2 + v3^2
    p = (equations.gamma - 1) * (rho_e - 0.5f0 * rho * v_square - rho * phi)
    s = log(p) - equations.gamma * log(rho)
    rho_p = rho / p

    # Since the pressure depends on `rho * phi`, the geopotential enters the first entropy
    # variable
    w1 = (equations.gamma - s) * equations.inv_gamma_minus_one -
         rho_p * (0.5f0 * v_square - phi)
    w2 = rho_p * v1
    w3 = rho_p * v2
    w4 = rho_p * v3
    w5 = -rho_p

    return SVector(w1, w2, w3, w4, w5)
end

@inline function entropy2cons(w, aux,
                              equations::CompressibleEulerTotalEnergyEquations3D)
    # See Hughes, Franca, Mallet (1986) A new finite element formulation for CFD
    # [DOI: 10.1016/0045-7825(86)90127-1](https://doi.org/10.1016/0045-7825(86)90127-1)
    @unpack gamma = equations
    phi = aux[1]

    # convert to entropy `-rho * s` used by Hughes, France, Mallet (1986)
    # instead of `-rho * s / (gamma - 1)`
    V1, V2, V3, V4, V5 = w .* (gamma - 1)

    # s = specific entropy, eq. (53), where the geopotential is removed from `V1`
    V_square = V2^2 + V3^2 + V4^2
    s = gamma - V1 + V_square / (2 * V5) - V5 * phi

    # eq. (52)
    rho_iota = ((gamma - 1) / (-V5)^gamma)^(equations.inv_gamma_minus_one) *
               exp(-s * equations.inv_gamma_minus_one)

    # eq. (51) plus the potential energy
    rho = -rho_iota * V5
    rho_v1 = rho_iota * V2
    rho_v2 = rho_iota * V3
    rho_v3 = rho_iota * V4
    rho_e = rho_iota * (1 - V_square / (2 * V5)) + rho * phi
    return SVector(rho, rho_v1, rho_v2, rho_v3, rho_e)
end

# Convert primitive to conservative variables
@inline function prim2cons(prim, aux,
                           equations::CompressibleEulerTotalEnergyEquations3D)
    rho, v1, v2, v3, p = prim
    phi = aux[1]
    rho_v1 = rho * v1
    rho_v2 = rho * v2
    rho_v3 = rho * v3
    rho_e = p * equations.inv_gamma_minus_one +
            0.5f0 * (rho_v1 * v1 + rho_v2 * v2 + rho_v3 * v3) + rho * phi
    return SVector(rho, rho_v1, rho_v2, rho_v3, rho_e)
end

@inline function pressure(u, aux,
                          equations::CompressibleEulerTotalEnergyEquations3D)
    rho, rho_v1, rho_v2, rho_v3, rho_e = u
    phi = aux[1]
    p = (equations.gamma - 1) *
        (rho_e - 0.5f0 * (rho_v1^2 + rho_v2^2 + rho_v3^2) / rho - rho * phi)
    return p
end

# Calculate thermodynamic entropy for a conservative state `u`
@inline function entropy_thermodynamic(u, aux,
                                       equations::CompressibleEulerTotalEnergyEquations3D)
    rho, _ = u
    p = pressure(u, aux, equations)

    # Thermodynamic entropy
    s = log(p) - equations.gamma * log(rho)

    return s
end

# Calculate mathematical entropy for a conservative state `cons`
@inline function entropy_math(cons, aux,
                              equations::CompressibleEulerTotalEnergyEquations3D)
    S = -entropy_thermodynamic(cons, aux, equations) * cons[1] *
        equations.inv_gamma_minus_one
    # Mathematical entropy

    return S
end

# Default entropy is the mathematical entropy
@inline function entropy(cons, aux,
                         equations::CompressibleEulerTotalEnergyEquations3D)
    entropy_math(cons, aux, equations)
end

# Calculate total energy, including the potential energy, for a conservative state `cons`
@inline energy_total(cons, aux, ::CompressibleEulerTotalEnergyEquations3D) = cons[5]

# Calculate kinetic energy for a conservative state `cons`
@inline function energy_kinetic(u, aux,
                                equations::CompressibleEulerTotalEnergyEquations3D)
    rho, rho_v1, rho_v2, rho_v3, _ = u
    return 0.5f0 * (rho_v1^2 + rho_v2^2 + rho_v3^2) / rho
end

# Calculate internal energy for a conservative state `cons`
@inline function energy_internal(cons, aux,
                                 equations::CompressibleEulerTotalEnergyEquations3D)
    return energy_total(cons, aux, equations) - energy_kinetic(cons, aux, equations) -
           cons[1] * aux[1]
end
end # @muladd
