@muladd begin
#! format: noindent

using Trixi: AbstractEquations, AbstractCompressibleEulerEquations,
             AbstractShallowWaterEquations

@doc raw"""
    AbstractCovariantEquations{NDIMS,
                               NDIMS_AMBIENT,
                               GlobalCoordinateSystem,
                               NVARS} <: AbstractEquations{NDIMS, NVARS}

Abstract type used to dispatch on systems of equations in covariant form, in which fluxes
and prognostic variables are stored and computed in terms of their contravariant components
defining their expansions in terms of the local covariant tangent basis. The type parameter
`NDIMS` denotes the dimension of the manifold on which the equations are solved, while
`NDIMS_AMBIENT` is the dimension of the ambient space in which such a manifold is embedded.
Some references on discontinuous Galerkin methods in covariant flux form are listed below:

- M. Baldauf (2020). Discontinuous Galerkin solver for the shallow-water equations in
  covariant form on the sphere and the ellipsoid. Journal of Computational Physics
  410:109384. [DOI: 10.1016/j.jcp.2020.109384](https://doi.org/10.1016/j.jcp.2020.109384)
- M. Baldauf (2021). A horizontally explicit, vertically implicit (HEVI) discontinuous
  Galerkin scheme for the 2-dimensional Euler and Navier-Stokes equations using
  terrain-following coordinates. Journal of Computational Physics 446:110635. [DOI: 10.1016/
  j.jcp.2021.110635](https://doi.org/10.1016/j.jcp.2021.110635)
- L. Bao, R. D. Nair, and H. M. Tufo (2014). A mass and momentum flux-form high-order
  discontinuous Galerkin shallow water model on the cubed-sphere. A mass and momentum
  flux-form high-order discontinuous Galerkin shallow water model on the cubed-sphere.
  Journal of Computational Physics 271:224-243.
  [DOI: 10.1016/j.jcp.2013.11.033](https://doi.org/10.1016/j.jcp.2013.11.033)

When using this equation type, functions which are evaluated pointwise, such as fluxes,
source terms, and initial conditions take in the extra argument `aux_vars`, which contains
the geometric information needed for the covariant form. The type parameter
`GlobalCoordinateSystem` specifies the global coordinate system used to define the
covariant tangent basis, and may be either [`GlobalCartesianCoordinates`](@ref) or
[`GlobalSphericalCoordinates`](@ref). The `GlobalCoordinateSystem` type parameter also
specifies the coordinate system with respect to which the initial condition should be
prescribed.
"""
abstract type AbstractCovariantEquations{NDIMS,
                                         NDIMS_AMBIENT,
                                         GlobalCoordinateSystem,
                                         NVARS} <: AbstractEquations{NDIMS, NVARS} end

"""
    GlobalCartesianCoordinates()

Struct used for dispatch, specifying that the covariant tangent basis vectors should be
defined with respect to a global Cartesian coordinate system.
"""
struct GlobalCartesianCoordinates end

"""
    GlobalSphericalCoordinates()

Struct used for dispatch, specifying that the covariant tangent basis vectors should be
defined with respect to a global spherical coordinate system.
"""
struct GlobalSphericalCoordinates end

"""
    have_aux_node_vars(equations)

Trait function determining whether `equations` requires the use of auxiliary variables.
Classical conservation laws such as the [`CompressibleEulerEquations2D`](@ref) do not
require auxiliary variables. The return value will be `True()` or `False()` to allow
dispatching on the return type.
"""
@inline have_aux_node_vars(::AbstractEquations) = False()

"""
    nmoisturevariables(equations)

Number of moisture variables of `equations`, e.g., the densities of water vapor, cloud
water, and rain water of a microphysics scheme. The default is `0`, i.e., dry air.

The variables of `equations` are grouped as the dynamic variables (see
[`ndynamicvariables`](@ref)), followed by the moisture variables and the turbulence
variables (see [`nturbulencevariables`](@ref)).
"""
@inline nmoisturevariables(::AbstractEquations) = 0

"""
    nturbulencevariables(equations)

Number of turbulence variables of `equations`, e.g., the density of the turbulent kinetic
energy of a turbulence model. The default is `0`, i.e., no turbulence variables. See
[`nmoisturevariables`](@ref) for the grouping of the variables.
"""
@inline nturbulencevariables(::AbstractEquations) = 0

"""
    ndynamicvariables(equations)

Number of dynamic variables of `equations`, i.e., the density, the momentum or the velocity,
and the thermodynamic variable, e.g., `(rho, rho_v1, rho_v2, rho_v3, rho_theta)` or
`(rho, v1, v2, v3, rho_theta)` in 3D. They are the variables of `equations` without the
moisture variables and the turbulence variables (see [`nmoisturevariables`](@ref)).
"""
@inline function ndynamicvariables(equations::AbstractEquations)
    return nvariables(equations) - nmoisturevariables(equations) -
           nturbulencevariables(equations)
end

"""
    eachdynamicvariable(equations)

Return an iterator over the indices of the dynamic variables of `equations`, see
[`ndynamicvariables`](@ref). In particular, not the variables themselves are returned.
"""
@inline function eachdynamicvariable(equations::AbstractEquations)
    return Base.OneTo(ndynamicvariables(equations))
end

"""
    eachmoisturevariable(equations)

Return an iterator over the indices of the moisture variables of `equations`, see
[`nmoisturevariables`](@ref). In particular, not the variables themselves are returned.
"""
@inline function eachmoisturevariable(equations::AbstractEquations)
    return ndynamicvariables(equations) .+ Base.OneTo(nmoisturevariables(equations))
end

"""
    eachturbulencevariable(equations)

Return an iterator over the indices of the turbulence variables of `equations`, see
[`nturbulencevariables`](@ref). In particular, not the variables themselves are returned.
"""
@inline function eachturbulencevariable(equations::AbstractEquations)
    return (ndynamicvariables(equations) + nmoisturevariables(equations)) .+
           Base.OneTo(nturbulencevariables(equations))
end

@doc raw"""
    transform_initial_condition(initial_condition, equations)

Takes in a function with the signature `initial_condition(x, t, equations)` which returns
an initial condition given in terms of global Cartesian or zonal/meridional velocity
components, and returns another function `initial_condition_transformed(x, t, equations)`
or `initial_condition_transformed(x, t, aux_vars, equations)` which returns the same
initial data, but transformed to the appropriate prognostic variables used internally by
the solver. For the covariant form, this involves a transformation of the global velocity
components to contravariant components using [`global2contravariant`](@ref) as well as a
conversion from primitive to conservative variables. For standard Cartesian formulations,
this simply involves a conversion from  primitive to conservative variables. The intention
here is to have a set of test cases (for example, [`initial_condition_gaussian`](@ref)) for
which the initial condition is prescribed using a standardized set of primitive variables
in a global coordinate system, and transformed to the specific prognostic variables
required for a given model.
!!! note
    When using the covariant formulation, the initial velocity components should be defined
    in the coordinate system specified by the `GlobalCoordinateSystem` type parameter in
    [`AbstractCovariantEquations`](@ref).
"""
function transform_initial_condition(initial_condition, ::AbstractCovariantEquations)
    function initial_condition_transformed(x, t, aux_vars, equations)
        return Trixi.prim2cons(global2contravariant(initial_condition(x, t, equations),
                                                    aux_vars, equations), aux_vars,
                               equations)
    end
    return initial_condition_transformed
end

# Default version for standard Cartesian formulations
function transform_initial_condition(initial_condition, ::AbstractEquations)
    function initial_condition_transformed(x, t, equations)
        return Trixi.prim2cons(initial_condition(x, t, equations), equations)
    end
    return initial_condition_transformed
end

"""
    contravariant2global(u, aux_vars, equations)

Transform the vector `u` of solution variables with the momentum or velocity given in terms
of local contravariant components into the global coordinate system specified by the
`GlobalCoordinateSystem` type parameter in [`AbstractCovariantEquations`](@ref). `u` is a
vector type of the correct length `nvariables(equations)`. Notice the function doesn't
include any error checks for the purpose of efficiency, so please make sure your input is
correct. The inverse conversion is performed by [`global2contravariant`](@ref).
"""
function contravariant2global end

"""
    global2contravariant(u, aux_vars, equations)

Transform the vector `u` of solution variables with momentum or velocity components
given with respect to the global coordinate system into local contravariant components. The
global coordinate system is specified by the `GlobalCoordinateSystem` type parameter in
[`AbstractCovariantEquations`](@ref). `u` is a vector type of the correct length
`nvariables(equations)`. Notice the function doesn't include any error checks for the
purpose of efficiency, so please make sure your input is correct. The inverse conversion is
performed by [`contravariant2global`](@ref).
"""
function global2contravariant end

# By default, the equations are assumed to be formulated in Cartesian coordinates. This
# function is specialized where needed.
function cartesian2global(u, x, equations::AbstractEquations)
    return u
end

# Default prim2cons method which takes in unused aux_vars variable
@inline Trixi.prim2cons(u, aux_vars, ::AbstractEquations) = u

# For the covariant form, the auxiliary variables are the the NDIMS*NDIMS_AMBIENT entries
# of the exact covariant basis matrix, the NDIMS*NDIMS_AMBIENT entries of the exact
# contravariant basis matrix, the exact area element, the upper-triangular covariant and
# contravariant metric tensor components, and the upper-triangular Christoffel symbols of
# the second kind
@inline have_aux_node_vars(::AbstractCovariantEquations) = True()

# Add up the total number of auxiliary variables for equations in covariant form
@inline function n_aux_node_vars(::AbstractCovariantEquations{NDIMS,
                                                              NDIMS_AMBIENT}) where {
                                                                                     NDIMS,
                                                                                     NDIMS_AMBIENT
                                                                                     }
    nvars_basis_covariant = NDIMS_AMBIENT * NDIMS
    nvars_basis_contravariant = NDIMS * NDIMS_AMBIENT
    nvars_area_element = 1
    nvars_metric_covariant = NDIMS * (NDIMS + 1) ÷ 2
    nvars_metric_contravariant = NDIMS * (NDIMS + 1) ÷ 2
    nvars_bottom_topography = 1
    nvars_christoffel = NDIMS * NDIMS * (NDIMS + 1) ÷ 2

    return nvars_basis_covariant +
           nvars_basis_contravariant +
           nvars_area_element +
           nvars_metric_covariant +
           nvars_metric_contravariant +
           nvars_bottom_topography +
           nvars_christoffel
end

# Return auxiliary variable names for 2D covariant form. Note that e₁, e₂, e₃ are the
# global basis vectors, which may be Cartesian or spherical
@inline function auxvarnames(::AbstractCovariantEquations{2})
    return ("basis_covariant[1,1]",         # e₁ ⋅ a₁
            "basis_covariant[2,1]",         # e₂ ⋅ a₁
            "basis_covariant[3,1]",         # e₃ ⋅ a₁
            "basis_covariant[1,2]",         # e₁ ⋅ a₂
            "basis_covariant[2,2]",         # e₂ ⋅ a₂
            "basis_covariant[3,2]",         # e₃ ⋅ a₂
            "basis_contravariant[1,1]",     # e₁ ⋅ a¹
            "basis_contravariant[2,1]",     # e₂ ⋅ a¹
            "basis_contravariant[3,1]",     # e₃ ⋅ a¹
            "basis_contravariant[1,2]",     # e₁ ⋅ a²
            "basis_contravariant[2,2]",     # e₂ ⋅ a²
            "basis_contravariant[3,2]",     # e₃ ⋅ a²
            "area_element",                 # J = √(G₁₁G₂₂ - G₁₂G₂₁) = ||a₁ × a₂||
            "metric_covariant[1,1]",        # G₁₁
            "metric_covariant[1,2]",        # G₁₂ = G₂₁
            "metric_covariant[2,2]",        # G₂₂
            "metric_contravariant[1,1]",    # G¹¹
            "metric_contravariant[1,2]",    # G¹² = G²¹
            "metric_contravariant[2,2]",    # G²²
            "bottom_topography",            # hₛ
            "christoffel_symbols[1][1,1]",  # Γ¹₁₁
            "christoffel_symbols[1][1,2]",  # Γ¹₁₂ = Γ¹₂₁
            "christoffel_symbols[1][2,2]",  # Γ¹₂₂
            "christoffel_symbols[2][1,1]",  # Γ²₁₁
            "christoffel_symbols[2][1,2]",  # Γ²₁₂ = Γ²₂₁
            "christoffel_symbols[2][2,2]")  # Γ²₂₂
end

# Extract the covariant basis vectors a_i from the auxiliary variables as a matrix A,
# where A[:, i] contains the components of the ith covariant tangent basis vector with
# respect to the global (Cartesian or spherical) coordinate system
@inline function basis_covariant(aux_vars, ::AbstractCovariantEquations{2, 2})
    return SMatrix{2, 2}(aux_vars[1], aux_vars[2],
                         aux_vars[3], aux_vars[4])
end

@inline function basis_covariant(aux_vars, ::AbstractCovariantEquations{2, 3})
    return SMatrix{3, 2}(aux_vars[1], aux_vars[2], aux_vars[3],
                         aux_vars[4], aux_vars[5], aux_vars[6])
end

# Extract the contravariant basis vectors a^i from the auxiliary variables as a matrix B,
# where B[i, :] contains the components of the ith contravariant tangent basis vector with
# respect to the global (Cartesian or spherical) coordinate system
@inline function basis_contravariant(aux_vars, ::AbstractCovariantEquations{2, 2})
    return SMatrix{2, 2}(aux_vars[5], aux_vars[6],
                         aux_vars[7], aux_vars[8])
end

@inline function basis_contravariant(aux_vars, ::AbstractCovariantEquations{2, 3})
    return SMatrix{2, 3}(aux_vars[7], aux_vars[8],
                         aux_vars[9], aux_vars[10],
                         aux_vars[11], aux_vars[12])
end

# Extract the area element J = (det(AᵀA))^(1/2) from the auxiliary variables
@inline function area_element(aux_vars, ::AbstractCovariantEquations{2, 2})
    return aux_vars[9]
end

@inline function area_element(aux_vars, ::AbstractCovariantEquations{2, 3})
    return aux_vars[13]
end

# Extract the covariant metric tensor components Gᵢⱼ from the auxiliary variables
@inline function metric_covariant(aux_vars, ::AbstractCovariantEquations{2, 2})
    return SMatrix{2, 2}(aux_vars[10], aux_vars[11],
                         aux_vars[11], aux_vars[12])
end

@inline function metric_covariant(aux_vars, ::AbstractCovariantEquations{2, 3})
    return SMatrix{2, 2}(aux_vars[14], aux_vars[15],
                         aux_vars[15], aux_vars[16])
end

# Extract the contravariant metric tensor components Gⁱʲ from the auxiliary variables
@inline function metric_contravariant(aux_vars, ::AbstractCovariantEquations{2, 2})
    return SMatrix{2, 2}(aux_vars[13], aux_vars[14],
                         aux_vars[14], aux_vars[15])
end

@inline function metric_contravariant(aux_vars, ::AbstractCovariantEquations{2, 3})
    return SMatrix{2, 2}(aux_vars[17], aux_vars[18],
                         aux_vars[18], aux_vars[19])
end

# Extract the bottom topography hₛ from the auxiliary variables
@inline function bottom_topography(aux_vars, ::AbstractCovariantEquations{2, 3})
    return aux_vars[20]
end

# Extract the geopotential from the auxiliary variables
@inline function geopotential(aux_vars, ::AbstractCovariantEquations{2, 2})
    return aux_vars[16]
end

# Extract the Christoffel symbols of the second kind Γⁱⱼₖ from the auxiliary variables
@inline function christoffel_symbols(aux_vars, ::AbstractCovariantEquations{2, 2})
    return (SMatrix{2, 2}(aux_vars[17], aux_vars[18], aux_vars[18], aux_vars[19]),
            SMatrix{2, 2}(aux_vars[20], aux_vars[21], aux_vars[21], aux_vars[22]))
end

@inline function christoffel_symbols(aux_vars, ::AbstractCovariantEquations{2, 3})
    return (SMatrix{2, 2}(aux_vars[21], aux_vars[22], aux_vars[22], aux_vars[23]),
            SMatrix{2, 2}(aux_vars[24], aux_vars[25], aux_vars[25], aux_vars[26]))
end

# Numerical flux plus dissipation for abstract covariant equations as a function of the
# state vectors u_ll and u_rr, as well as the auxiliary variable vectors aux_vars_ll and
# aux_vars_rr, which contain the geometric information. We assume that u_ll and u_rr have
# been transformed into the same local coordinate system.
@inline function (numflux::Trixi.FluxPlusDissipation)(u_ll, u_rr,
                                                      aux_vars_ll, aux_vars_rr,
                                                      orientation_or_normal_direction,
                                                      equations::AbstractCovariantEquations)

    # The flux and dissipation need to be defined for the specific equation set
    flux = numflux.numerical_flux(u_ll, u_rr, aux_vars_ll, aux_vars_rr,
                                  orientation_or_normal_direction, equations)
    diss = numflux.dissipation(u_ll, u_rr, aux_vars_ll, aux_vars_rr,
                               orientation_or_normal_direction, equations)
    if Trixi.combine_conservative_and_nonconservative_fluxes(numflux.numerical_flux,
                                                             equations) isa True
        flux_ll, flux_rr = flux
        return flux_ll + diss, flux_rr + diss
    else
        return flux + diss
    end
end

@inline function Trixi.combine_conservative_and_nonconservative_fluxes(numflux::FluxPlusDissipation,
                                                                       equations::AbstractCovariantEquations)
    return Trixi.combine_conservative_and_nonconservative_fluxes(numflux.numerical_flux,
                                                                 equations)
end

# Central flux for abstract covariant equations as a function of the state vectors u_ll and
# u_rr, as well as the auxiliary variable vectors aux_vars_ll and aux_vars_rr, which
# contain the geometric information. We assume that u_ll and u_rr have been transformed
# into the same  local coordinate system.
@inline function Trixi.flux_central(u_ll, u_rr, aux_vars_ll, aux_vars_rr,
                                    orientation_or_normal_direction,
                                    equations::AbstractCovariantEquations)
    flux_ll = Trixi.flux(u_ll, aux_vars_ll, orientation_or_normal_direction, equations)
    flux_rr = Trixi.flux(u_rr, aux_vars_rr, orientation_or_normal_direction, equations)
    return 0.5f0 * (flux_ll + flux_rr)
end

# Local Lax-Friedrichs dissipation for abstract covariant equations, where dissipation is
# applied to all conservative variables and the wave speed may depend on auxiliary variables
@inline function (dissipation::DissipationLocalLaxFriedrichs)(u_ll, u_rr, aux_vars_ll,
                                                              aux_vars_rr,
                                                              orientation_or_normal_direction,
                                                              equations::AbstractCovariantEquations)
    λ = dissipation.max_abs_speed(u_ll, u_rr, aux_vars_ll, aux_vars_rr,
                                  orientation_or_normal_direction, equations)
    return -0.5f0 * area_element(aux_vars_ll, equations) * λ * (u_rr - u_ll)
end

# Convert a vector from a global spherical to Cartesian basis representation. A tangent
# vector will have vrad = 0.
@inline function spherical2cartesian(vlon, vlat, vrad, x)
    # compute longitude and latitude
    lon, lat = atan(x[2], x[1]), asin(x[3] / norm(x))

    # compute trigonometric functions
    sinlon, coslon = sincos(lon)
    sinlat, coslat = sincos(lat)

    # return Cartesian components
    vx = -sinlon * vlon - sinlat * coslon * vlat + coslat * coslon * vrad
    vy = coslon * vlon - sinlat * sinlon * vlat + coslat * sinlon * vrad
    vz = coslat * vlat + sinlat * vrad
    return vx, vy, vz
end

# Convert a vector from a global Cartesian to spherical basis representation. A tangent
# vector will have vrad = 0.
@inline function cartesian2spherical(vx, vy, vz, x)
    # compute longitude and latitude
    lon, lat = atan(x[2], x[1]), asin(x[3] / norm(x))

    # compute trigonometric functions
    sinlon, coslon = sincos(lon)
    sinlat, coslat = sincos(lat)

    # return spherical components
    vlon = -sinlon * vx + coslon * vy
    vlat = -sinlat * coslon * vx - sinlat * sinlon * vy + coslat * vz
    vrad = coslat * coslon * vx + coslat * sinlon * vy + sinlat * vz

    return vlon, vlat, vrad
end

abstract type AbstractCompressibleMoistEulerEquations{NDIMS, NVARS} <:
              AbstractEquations{NDIMS, NVARS} end

abstract type AbstractCovariantEulerEquations{NDIMS, GlobalCoordinateSystem, NVARS} <:
              AbstractCovariantEquations{NDIMS, NDIMS, GlobalCoordinateSystem, NVARS} end

abstract type AbstractCompressibleRainyEulerEquations{NDIMS, NVARS} <:
              AbstractEquations{NDIMS, NVARS} end

@inline function flux_zero(u_ll, u_rr, normal_direction, equations)
    return zero(u_ll)
end

# Same as above for equations with auxiliary variables
@inline function flux_zero(u_ll, u_rr, aux_ll, aux_rr, normal_direction, equations)
    return zero(u_ll)
end

include("covariant_advection.jl")
include("covariant_shallow_water.jl")
include("covariant_euler_energy_2d.jl")
include("compressible_moist_euler_2d.jl")
include("compressible_rainy_euler_2d.jl")
include("compressible_euler_potential_temperature_1d.jl")
include("compressible_euler_potential_temperature_2d.jl")
include("compressible_euler_potential_temperature_3d.jl")
include("microphysics/microphysics.jl")
include("compressible_euler_moist_potential_temperature_3d.jl")
include("compressible_euler_energy_2d.jl")
include("compressible_euler_total_energy_2d.jl")
include("compressible_euler_energy_3d.jl")
include("compressible_euler_internal_energy_2d.jl")
include("compressible_euler_vector_invariant_3d.jl")
include("shallow_water_3d.jl")
include("reference_data.jl")
include("initial_condition_compressible_euler_1d.jl")
include("initial_condition_compressible_euler_2d.jl")
include("initial_condition_compressible_euler_3d.jl")
end # @muladd
