# Isothermal atmosphere at rest on a curvilinear mesh, which is a discrete steady state for
# the compressible Euler equations in total energy formulation with the gravity term of
# Waruszewski et al. (2022), see `CompressibleEulerTotalEnergyEquations2D`.
#
# References:
# - Maciej Waruszewski, Jeremy E. Kozdon, Lucas C. Wilcox, Thomas H. Gibson,
#   and Francis X. Giraldo (2022):
#   Entropy stable discontinuous Galerkin methods for balance laws
#   in non-conservative form: Applications to the Euler equations with gravity
#   https://doi.org/10.1016/j.jcp.2022.111507

using OrdinaryDiffEqSSPRK
using Trixi, TrixiAtmo

equations = CompressibleEulerTotalEnergyEquations2D(c_p = 1004,
                                                    c_v = 717,
                                                    gravity = EARTH_GRAVITATIONAL_ACCELERATION)

function initial_condition_isothermal(x, t,
                                      equations::CompressibleEulerTotalEnergyEquations2D)
    T = 250 # temperature in K
    aux = aux_field_gravity(x, equations)
    p = equations.p_0 * exp(-aux[1] / (equations.R * T))
    rho = p / (equations.R * T)
    return prim2cons(SVector(rho, 0, 0, p), aux, equations)
end

polydeg = 2
basis = LobattoLegendreBasis(polydeg)
surface_flux = flux_lmars_combined
volume_flux = (flux_ranocha, flux_nonconservative_waruszewski_etal)
volume_integral = VolumeIntegralFluxDifferencing(volume_flux)
solver = DGSEM(basis, surface_flux, volume_integral)

function mapping(xi, eta)
    x = xi + 0.1 * sinpi(xi) * sinpi(eta)
    y = eta + 0.1 * sinpi(xi) * sinpi(eta)
    return SVector(1000 * 0.5 * (1 + x), 1000 * 0.5 * (1 + y))
end
trees_per_dimension = (16, 16)

mesh = P4estMesh(trees_per_dimension, polydeg = polydeg,
                 mapping = mapping, periodicity = (false, false),
                 initial_refinement_level = 0)

boundary_conditions = (; x_pos = boundary_condition_slip_wall,
                       x_neg = boundary_condition_slip_wall,
                       y_pos = boundary_condition_slip_wall,
                       y_neg = boundary_condition_slip_wall)

aux_field = aux_field_gravity
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition_isothermal, solver,
                                    boundary_conditions = boundary_conditions,
                                    aux_field = aux_field)

dt = 0.01
tspan = (0, 0.4)

summary_callback = SummaryCallback()

analysis_interval = 10
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     analysis_polydeg = polydeg)

alive_callback = AliveCallback(analysis_interval = analysis_interval)

callbacks = CallbackSet(summary_callback, analysis_callback, alive_callback)

ode = semidiscretize(semi, tspan)

sol = solve(ode, SSPRK43(); dt = dt, ode_default_options()..., callback = callbacks,
            adaptive = false)
