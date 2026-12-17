@muladd begin
#! format: noindent

"""
    DivergenceForm()

Standard covariant divergence formulation with geometric source terms, for constant bottom topography.
"""
struct DivergenceForm end

"""
    SkewSymmetricForm()

Skew-symmetric covariant divergence formulation for entropy-conservative flux differencing with variable bottom topography. Use with [`flux_ec`](@ref) and `source_terms_geometric_coriolis`.
"""
struct SkewSymmetricForm end

@doc raw"""
    CovariantShallowWaterEquations2D(gravity, rotation_rate;
                                   global_coordinate_system = GlobalCartesianCoordinates(),
                                   formulation = DivergenceForm())

    CovariantShallowWaterEquations2D{GlobalCoordinateSystem, Formulation} <:
        AbstractCovariantEquations{2, 3, GlobalCoordinateSystem, 3}

Denoting the [covariant derivative](https://en.wikipedia.org/wiki/Covariant_derivative) by
$\nabla_j$ and summing over repeated indices, the shallow water equations can be expressed
on a two-dimensional surface in three-dimensional ambient space as
```math
\begin{aligned}
\partial_t h + \nabla_j (hv^j) &= 0,\\
\partial_t (hv^i) + \nabla_j \tau^{ij} + gh G^{ij}\partial_j b
&= -fJ G^{ij}\varepsilon_{jk} hv^k,
\end{aligned}
```
where $h$ is the geopotential height (equal to the total geopotential height $H$ for zero
bottom topography), $v^i$ and $G^{ij}$ are the contravariant velocity and metric tensor
components, $g$ is the gravitational acceleration, $b$ is the bottom topography, $f$ is the
Coriolis parameter, $J$ is the area element, $\varepsilon$ is the Levi-Civita symbol, and
$\partial_j$ is used as a shorthand for $\partial / \partial \xi^j$. The contravariant
momentum flux tensor components are given by
```math
\tau^{ij} = hv^i v^j + \frac{1}{2}G^{ij}gh^2.
```
The covariant shallow water equations with constant bottom topography can be formulated on
the reference element as a system of conservation laws with a source term (implemented in
the exported function `source_terms_geometric_coriolis`), as given by
```math
J \frac{\partial}{\partial t}
\left[\begin{array}{c} h \\ hv^1 \\ hv^2 \end{array}\right]
+
\frac{\partial}{\partial \xi^1}
\left[\begin{array}{c} J h v^1 \\ J \tau^{11} \\ J \tau^{12} \end{array}\right]
+
\frac{\partial}{\partial \xi^2}
\left[\begin{array}{c} J h v^2 \\ J \tau^{21} \\ J \tau^{22}  \end{array}\right]
= J \left[\begin{array}{c} 0 \\
-\Gamma^1_{jk}\tau^{jk} - f J \big(G^{12}hv^1 - G^{11}hv^2\big) \\
-\Gamma^2_{jk}\tau^{jk} - f J \big(G^{22}hv^1 - G^{21}hv^2\big)
 \end{array}\right].
```
Note that the geometric contribution to the source term involves the Christoffel symbols of
the second kind, which can been expressed in terms of the covariant metric tensor
components $G_{ij}$ as
```math
\Gamma_{jk}^i =
\frac{1}{2}G^{il}\big(\partial_j G_{kl} + \partial_k G_{jl} - \partial_l G_{jk}\big).
```
Use `formulation = DivergenceForm()` for the standard divergence formulation with constant bottom topography. Use `formulation = SkewSymmetricForm()` with `volume_flux = flux_ec` for entropy-conservative flux differencing with variable bottom topography. The formulation also selects the matching geometric source in `source_terms_geometric_coriolis`. For the skew-symmetric formulation, use `surface_flux = flux_ec` for an entropy-conservative interface flux, or `surface_flux = FluxPlusDissipation(flux_ec, DissipationLocalLaxFriedrichs())` for an entropy-stable interface flux, assuming continuous bottom topography.

## References
- T. Montoya, A. M. Rueda-Ramírez, and G. J. Gassner (2026). Entropy-stable discontinuous spectral-element methods for the spherical shallow water equations in covariant form. Journal of Computational Physics 555:114782. [DOI: 10.1016/j.jcp.2026.114782](https://doi.org/10.1016/j.jcp.2026.114782)
- M. Baldauf (2020). Discontinuous Galerkin solver for the shallow-water equations in
  covariant form on the sphere and the ellipsoid. Journal of Computational Physics
  410:109384. [DOI: 10.1016/j.jcp.2020.109384](https://doi.org/10.1016/j.jcp.2020.109384)
- L. Bao, R. D. Nair, and H. M. Tufo (2014). A mass and momentum flux-form high-order
  discontinuous Galerkin shallow water model on the cubed-sphere. A mass and momentum
  flux-form high-order discontinuous Galerkin shallow water model on the cubed-sphere.
  Journal of Computational Physics 271:224-243.
  [DOI: 10.1016/j.jcp.2013.11.033](https://doi.org/10.1016/j.jcp.2013.11.033)
"""
struct CovariantShallowWaterEquations2D{GlobalCoordinateSystem, Formulation,
                                        RealT <: Real} <:
       AbstractCovariantEquations{2, 3, GlobalCoordinateSystem, 3}
    gravity::RealT  # acceleration due to gravity
    rotation_rate::RealT  # rotation rate for Coriolis term
    global_coordinate_system::GlobalCoordinateSystem
    formulation::Formulation
end

function CovariantShallowWaterEquations2D(gravity::RealT, rotation_rate::RealT;
                                          global_coordinate_system = GlobalCartesianCoordinates(),
                                          formulation = DivergenceForm()) where {RealT <:
                                                                                 Real}
    return CovariantShallowWaterEquations2D(gravity, rotation_rate,
                                            global_coordinate_system, formulation)
end

have_nonconservative_terms(::CovariantShallowWaterEquations2D{<:Any, DivergenceForm}) = False()
have_nonconservative_terms(::CovariantShallowWaterEquations2D{<:Any, SkewSymmetricForm}) = True()

# The conservative variables are the height and contravariant momentum components
function varnames(::typeof(cons2cons), ::CovariantShallowWaterEquations2D)
    return ("h", "h_vcon1", "h_vcon2")
end

# The primitive variables are the height and contravariant velocity components
function varnames(::typeof(cons2prim), ::CovariantShallowWaterEquations2D)
    return ("H", "vcon1", "vcon2")
end

# The change of variables contravariant2global converts the two local contravariant vector
# components u[2] and u[3] to the three global vector components specified by
# equations.global_coordinate_system (e.g. spherical or Cartesian). This transformation
# works for both primitive and conservative variables, although varnames refers
# specifically to transformations from conservative variables.
function varnames(::typeof(contravariant2global),
                  ::CovariantShallowWaterEquations2D)
    return ("h", "h_v1", "h_v2", "h_v3")
end

# Convenience functions to extract physical variables from state vector
@inline waterheight(u, ::CovariantShallowWaterEquations2D) = u[1]
@inline function velocity_contravariant(u, ::CovariantShallowWaterEquations2D)
    return SVector(u[2] / u[1], u[3] / u[1])
end

@inline function momentum_contravariant(u, ::CovariantShallowWaterEquations2D)
    return SVector(u[2], u[3])
end

@inline function cons2prim(u, aux_vars,
                           equations::CovariantShallowWaterEquations2D)
    h, h_vcon1, h_vcon2 = u
    h_s = bottom_topography(aux_vars, equations)
    return SVector(h + h_s, h_vcon1 / h, h_vcon2 / h)
end

@inline function prim2cons(u, aux_vars,
                           equations::CovariantShallowWaterEquations2D)
    H, vcon1, vcon2 = u
    h_s = bottom_topography(aux_vars, equations)
    h = H - h_s
    return SVector(h, h * vcon1, h * vcon2)
end

# Entropy variables are w = (g(h+hₛ) - (v₁v¹ + v₂v²)/2, v₁, v₂)ᵀ
@inline function cons2entropy(u, aux_vars,
                              equations::CovariantShallowWaterEquations2D)
    h = waterheight(u, equations)
    h_s = bottom_topography(aux_vars, equations)
    vcon = velocity_contravariant(u, equations)
    vcov = metric_covariant(aux_vars, equations) * vcon
    return SVector{3}(equations.gravity * (h + h_s) - 0.5f0 * dot(vcov, vcon),
                      vcov[1], vcov[2])
end

# Convert contravariant momentum components to the global coordinate system
@inline function contravariant2global(u, aux_vars,
                                      equations::CovariantShallowWaterEquations2D)
    h_v1, h_v2, h_v3 = basis_covariant(aux_vars, equations) *
                       momentum_contravariant(u, equations)
    return SVector(waterheight(u, equations), h_v1, h_v2, h_v3)
end

# Convert momentum components in the global coordinate system to contravariant components
@inline function global2contravariant(u, aux_vars,
                                      equations::CovariantShallowWaterEquations2D)
    h_vcon1, h_vcon2 = basis_contravariant(aux_vars, equations) *
                       SVector(u[2], u[3], u[4])
    return SVector(u[1], h_vcon1, h_vcon2)
end

# Entropy function (total energy) given by S = (h(v₁v¹ + v₂v²) + gh² + ghhₛ)/2
@inline function entropy(u, aux_vars,
                         equations::CovariantShallowWaterEquations2D)
    h = waterheight(u, equations)
    h_s = bottom_topography(aux_vars, equations)
    vcon = velocity_contravariant(u, equations)
    vcov = metric_covariant(aux_vars, equations) * vcon
    return 0.5f0 * (h * dot(vcov, vcon) + equations.gravity * h^2) +
           equations.gravity * h * h_s
end

# Flux as a function of the state vector u, as well as the auxiliary variables aux_vars,
# which contain the geometric information required for the covariant form
@inline function flux(u, aux_vars, orientation::Integer,
                      equations::CovariantShallowWaterEquations2D)
    # Geometric variables
    Gcon = metric_contravariant(aux_vars, equations)
    J = area_element(aux_vars, equations)

    # Physical variables
    h = waterheight(u, equations)
    h_vcon = momentum_contravariant(u, equations)

    # Compute and store the velocity and gravitational terms
    vcon = h_vcon[orientation] / h
    gravitational_term = 0.5f0 * equations.gravity * h^2

    # Compute the momentum flux components in the desired orientation
    momentum_flux_1 = h_vcon[1] * vcon + Gcon[1, orientation] * gravitational_term
    momentum_flux_2 = h_vcon[2] * vcon + Gcon[2, orientation] * gravitational_term

    return SVector(J * h_vcon[orientation], J * momentum_flux_1, J * momentum_flux_2)
end

# Flux as a function of the state vector u, as well as the auxiliary variables aux_vars,
# which contain the geometric information required for the covariant form
@inline function flux(u, aux_vars, normal_direction::AbstractVector,
                      equations::CovariantShallowWaterEquations2D)
    # Geometric variables
    Gcon = metric_contravariant(aux_vars, equations)
    J = area_element(aux_vars, equations)

    # Physical variables
    h = waterheight(u, equations)
    h_vcon = momentum_contravariant(u, equations)

    # Compute and store the velocity and gravitational terms
    vcon = dot(h_vcon, normal_direction) / h
    gravitational_term = 0.5f0 * equations.gravity * h^2

    # Compute the momentum flux components in the desired orientation
    momentum_flux_1 = h_vcon[1] * vcon +
                      dot(Gcon[1, :], normal_direction) * gravitational_term
    momentum_flux_2 = h_vcon[2] * vcon +
                      dot(Gcon[2, :], normal_direction) * gravitational_term

    return SVector(J * dot(h_vcon, normal_direction), J * momentum_flux_1,
                   J * momentum_flux_2)
end

"""
    flux_ec(u_ll, u_rr, aux_ll, aux_rr, orientation_or_normal_direction,
            equations::CovariantShallowWaterEquations2D{<:Any, SkewSymmetricForm})

Combined entropy-conservative volume and interface flux for the skew-symmetric covariant shallow water equations. Returns the left and right contributions for the same reference-space normal, as required by [`Trixi.combine_conservative_and_nonconservative_fluxes`](@ref). Each contribution includes advection, pressure, bottom topography, and the curvature correction.

The flux and the matching geometric source implement Eqs. (45) and (46) of:
- Tristan Montoya, Andrés M. Rueda-Ramírez, and Gregor J. Gassner (2026). Entropy-stable discontinuous spectral-element methods for the spherical shallow water equations in covariant form. Journal of Computational Physics 555:114782. [DOI: 10.1016/j.jcp.2026.114782](https://doi.org/10.1016/j.jcp.2026.114782)
"""
@inline function flux_ec(u_ll, u_rr, aux_ll, aux_rr, orientation::Integer,
                         equations::CovariantShallowWaterEquations2D{<:Any,
                                                                     SkewSymmetricForm})
    normal_direction = SVector(ntuple(i -> i == orientation ? one(eltype(u_ll)) :
                                           zero(eltype(u_ll)), Val(2)))
    return flux_ec(u_ll, u_rr, aux_ll, aux_rr, normal_direction, equations)
end

@inline function flux_ec(u_ll, u_rr, aux_ll, aux_rr,
                         normal_direction::AbstractVector,
                         equations::CovariantShallowWaterEquations2D{<:Any,
                                                                     SkewSymmetricForm})
    J_ll, J_rr = area_element(aux_ll, equations), area_element(aux_rr, equations)
    normal_momentum_ll = dot(normal_direction, momentum_contravariant(u_ll, equations))
    normal_momentum_rr = dot(normal_direction, momentum_contravariant(u_rr, equations))
    mass_flux_ll, mass_flux_rr = J_ll * normal_momentum_ll, J_rr * normal_momentum_rr
    mass_flux = 0.5f0 * (mass_flux_ll + mass_flux_rr)

    velocity_ll = velocity_contravariant(u_ll, equations)
    velocity_rr = velocity_contravariant(u_rr, equations)
    velocity_cov_ll = metric_covariant(aux_ll, equations) * velocity_ll
    velocity_cov_rr = metric_covariant(aux_rr, equations) * velocity_rr

    h_ll, h_rr = waterheight(u_ll, equations), waterheight(u_rr, equations)
    bottom_jump = bottom_topography(aux_rr, equations) -
                  bottom_topography(aux_ll, equations)
    half_gravity = 0.5f0 * equations.gravity
    pressure_scale_ll = half_gravity * h_ll * (h_rr + bottom_jump)
    pressure_scale_rr = half_gravity * h_rr * (h_ll - bottom_jump)

    # Shared advective contribution to the two non-symmetric fluxes
    momentum_common = 0.25f0 * (mass_flux_ll * velocity_ll + mass_flux_rr * velocity_rr)
    metric_momentum_ll = J_ll * (metric_contravariant(aux_ll, equations) *
                          (0.25f0 * normal_momentum_ll * velocity_cov_rr +
                           pressure_scale_ll * normal_direction))
    metric_momentum_rr = J_rr * (metric_contravariant(aux_rr, equations) *
                          (0.25f0 * normal_momentum_rr * velocity_cov_ll +
                           pressure_scale_rr * normal_direction))
    momentum_flux_ll = momentum_common + 0.25f0 * mass_flux_rr * velocity_ll +
                       metric_momentum_ll
    momentum_flux_rr = momentum_common + 0.25f0 * mass_flux_ll * velocity_rr +
                       metric_momentum_rr

    return SVector(mass_flux, momentum_flux_ll...),
           SVector(mass_flux, momentum_flux_rr...)
end

@inline function Trixi.combine_conservative_and_nonconservative_fluxes(::typeof(flux_ec),
                                                                       ::CovariantShallowWaterEquations2D{<:Any,
                                                                                                          SkewSymmetricForm})
    return True()
end

# Geometric source matching the divergence formulation, and Coriolis forcing
@inline function source_terms_geometric_coriolis(u, x, t, aux_vars,
                                                 equations::CovariantShallowWaterEquations2D)
    # Geometric variables
    Gcon = metric_contravariant(aux_vars, equations)
    Gamma1, Gamma2 = christoffel_symbols(aux_vars, equations)
    J = area_element(aux_vars, equations)

    # Physical variables
    h = waterheight(u, equations)
    h_vcon = momentum_contravariant(u, equations)
    v_con = velocity_contravariant(u, equations)

    # Doubly-contravariant inertial flux tensor
    h_vcon_vcon = h_vcon * v_con'

    # Coriolis parameter
    f = 2 * equations.rotation_rate * x[3] / norm(x)  # 2Ωsinθ

    # Geometric source term
    if equations.formulation isa SkewSymmetricForm
        h_vcov_vcon = metric_covariant(aux_vars, equations) * h_vcon_vcon
        s_geo = 0.5f0 *
                (SVector(sum(Gamma1 .* h_vcon_vcon), sum(Gamma2 .* h_vcon_vcon)) -
                 Gcon * (Gamma1 * h_vcov_vcon[1, :] + Gamma2 * h_vcov_vcon[2, :]))
    else
        momentum_flux = h_vcon_vcon + 0.5f0 * equations.gravity * h^2 * Gcon
        s_geo = SVector(sum(Gamma1 .* momentum_flux), sum(Gamma2 .* momentum_flux))
    end

    # Combined source terms
    source_1 = s_geo[1] + f * J * (Gcon[1, 2] * h_vcon[1] - Gcon[1, 1] * h_vcon[2])
    source_2 = s_geo[2] + f * J * (Gcon[2, 2] * h_vcon[1] - Gcon[2, 1] * h_vcon[2])

    # Do not scale by Jacobian since apply_jacobian! is called before this
    return SVector(zero(eltype(u)), -source_1, -source_2)
end

# Maximum wave speed along the normal direction in reference space
@inline function max_abs_speed(u_ll, u_rr, aux_vars_ll, aux_vars_rr,
                               orientation::Integer,
                               equations::CovariantShallowWaterEquations2D)
    # Geometric variables
    Gcon_ll = metric_contravariant(aux_vars_ll, equations)
    Gcon_rr = metric_contravariant(aux_vars_rr, equations)

    # Physical variables
    h_ll = waterheight(u_ll, equations)
    h_rr = waterheight(u_rr, equations)
    h_vcon_ll = momentum_contravariant(u_ll, equations)
    h_vcon_rr = momentum_contravariant(u_rr, equations)

    return max(abs(h_vcon_ll[orientation] / h_ll) +
               sqrt(Gcon_ll[orientation, orientation] * h_ll * equations.gravity),
               abs(h_vcon_rr[orientation] / h_rr) +
               sqrt(Gcon_rr[orientation, orientation] * h_rr * equations.gravity))
end

# Maximum wave speed along the normal direction in reference space
@inline function max_abs_speed(u_ll, u_rr, aux_vars_ll, aux_vars_rr,
                               normal_direction::AbstractVector,
                               equations::CovariantShallowWaterEquations2D)
    # Geometric variables
    Gcon_ll = metric_contravariant(aux_vars_ll, equations)
    Gcon_rr = metric_contravariant(aux_vars_rr, equations)

    # Physical variables
    h_ll = waterheight(u_ll, equations)
    h_rr = waterheight(u_rr, equations)
    h_vcon_ll = momentum_contravariant(u_ll, equations)
    h_vcon_rr = momentum_contravariant(u_rr, equations)

    return max(abs(dot(normal_direction, h_vcon_ll) / h_ll) +
               sqrt(dot(normal_direction, Gcon_ll * normal_direction) * h_ll *
                    equations.gravity),
               abs(dot(normal_direction, h_vcon_rr) / h_rr) +
               sqrt(dot(normal_direction, Gcon_rr * normal_direction) * h_rr *
                    equations.gravity))
end

# Maximum wave speeds with respect to the covariant basis
@inline function max_abs_speeds(u, aux_vars,
                                equations::CovariantShallowWaterEquations2D)
    vcon = velocity_contravariant(u, equations)
    h = waterheight(u, equations)
    Gcon = metric_contravariant(aux_vars, equations)
    return abs(vcon[1]) + sqrt(Gcon[1, 1] * h * equations.gravity),
           abs(vcon[2]) + sqrt(Gcon[2, 2] * h * equations.gravity)
end

# If the initial velocity field is defined in Cartesian coordinates and the chosen global
# coordinate system is spherical, perform the appropriate conversion
@inline function cartesian2global(u, x,
                                  ::CovariantShallowWaterEquations2D{GlobalSphericalCoordinates})
    h_vlon, h_vlat, h_vrad = cartesian2spherical(u[2], u[3], u[4], x)
    return SVector(u[1], h_vlon, h_vlat, h_vrad)
end

# If the initial velocity field is defined in spherical coordinates and the chosen global
# coordinate system is Cartesian, perform the appropriate conversion
@inline function spherical2global(u, x,
                                  ::CovariantShallowWaterEquations2D{GlobalCartesianCoordinates})
    h_vx, h_vy, h_vz = spherical2cartesian(u[2], u[3], u[4], x)
    return SVector(u[1], h_vx, h_vy, h_vz)
end

# If the initial velocity field is defined in spherical coordinates and the chosen global
# coordinate system is spherical, do not convert
@inline function spherical2global(u, x,
                                  ::CovariantShallowWaterEquations2D{GlobalSphericalCoordinates})
    return u
end
end # @muladd
