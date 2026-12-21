# Inertia-gravity waves in a periodic channel, integrated with the Rosenbrock-W method
# SSPRW32 and the vertically implicit Jacobian `JacobianVerticalTwoSided` (HEVI).
#
# References:
# - Michael Baldauf, Slavko Brdar (2013)
#   An analytic solution for linear gravity waves in a channel as a test for numerical
#   models using the non-hydrostatic, compressible Euler equations
#   [DOI: 10.1002/qj.2105](https://doi.org/10.1002/qj.2105)

using Trixi, TrixiAtmo

equations = CompressibleEulerPotentialTemperatureEquations2D(c_p = 1004,
                                                             c_v = 717,
                                                             gravity = EARTH_GRAVITATIONAL_ACCELERATION)

# We have an isothermal background state with T0 = 250 K.
# The reference speed of sound can be computed as:
# cs = sqrt(gamma * R * T0)
cs = sqrt(equations.gamma * equations.R * 250)
surface_flux = (FluxLMARS(cs), flux_zero)
volume_flux = (flux_tec, flux_nonconservative_isothermal)
polydeg = 3
solver = DGSEM(polydeg = polydeg, surface_flux = surface_flux,
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))

boundary_conditions = (; y_neg = boundary_condition_slip_wall,
                       y_pos = boundary_condition_slip_wall)

# The vertical Jacobian requires the second reference coordinate to point upwards, as in a
# `P4estMesh` created from the number of trees per dimension
coordinates_min = (0.0, 0.0)
coordinates_max = (300_000.0, 10_000.0)
cells_per_dimension = (60, 8)
mesh = P4estMesh(cells_per_dimension, polydeg = 1,
                 coordinates_min = coordinates_min, coordinates_max = coordinates_max,
                 periodicity = (true, false))
source_terms = nothing
initial_condition = initial_condition_gravity_waves
aux_field = aux_field_gravity
semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    source_terms = source_terms,
                                    boundary_conditions = boundary_conditions,
                                    aux_field = aux_field)
tspan = (0.0, 1800.0)
ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()

analysis_interval = 10000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     extra_analysis_integrals = (entropy,))

alive_callback = AliveCallback(analysis_interval = analysis_interval)

callbacks = CallbackSet(summary_callback,
                        analysis_callback,
                        alive_callback)

# Use a Rosenbrock-W method with the vertically implicit Jacobian, such that the time step
# is restricted by the horizontal dynamics only. The Jacobian approximates the dissipation of
# the LMARS flux with the same speed of sound.
jacobian = JacobianVerticalTwoSided(c = cs)
dt = 2.0
sol = Trixi.solve(ode, SSPRW32(); dt = dt, callback = callbacks, jacobian = jacobian)
