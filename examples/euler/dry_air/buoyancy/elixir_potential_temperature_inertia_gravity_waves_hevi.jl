# Inertia-gravity waves in a periodic channel, integrated with the Rosenbrock-W method
# SSPRW32 and the vertically implicit Jacobian `JacobianVerticalTwoSided` (HEVI).
#
# References:
# - Michael Baldauf, Slavko Brdar (2013)
#   An analytic solution for linear gravity waves in a channel as a test for numerical
#   models using the non-hydrostatic, compressible Euler equations
#   [DOI: 10.1002/qj.2105](https://doi.org/10.1002/qj.2105)

using Trixi, TrixiAtmo

equations = CompressibleEulerPotentialTemperatureEquations2D(c_p = 1004, c_v = 717,
                                                             gravity = 9.81)

polydeg = 3
surface_flux = flux_lmars_es
volume_flux = (flux_ec, flux_nonconservative_isothermal)
solver = DGSEM(polydeg = polydeg, surface_flux = surface_flux,
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))

boundary_conditions = (; y_neg = boundary_condition_slip_wall,
                       y_pos = boundary_condition_slip_wall)

# The vertical Jacobian requires the layers of elements to be ordered from the bottom to the
# top, as in a `P4estMesh` created from the number of trees per dimension
coordinates_min = (0.0, 0.0)
coordinates_max = (300_000.0, 10_000.0)
cells_per_dimension = (30, 3)
mesh = P4estMesh(cells_per_dimension, polydeg = polydeg,
                 coordinates_min = coordinates_min, coordinates_max = coordinates_max,
                 periodicity = (true, false))

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition_gravity_waves,
                                    solver, boundary_conditions = boundary_conditions,
                                    aux_field = aux_field_gravity)

###############################################################################
# ODE solvers, callbacks etc.

tspan = (0.0, 1800.0)
ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()

analysis_interval = 1000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval)

alive_callback = AliveCallback(analysis_interval = analysis_interval)

callbacks = CallbackSet(summary_callback, analysis_callback, alive_callback)

###############################################################################
# run the simulation

jacobian = JacobianVerticalTwoSided(c = 340)
dt = 0.1
sol = Trixi.solve(ode, SSPRW32(); dt = dt, callback = callbacks, jacobian = jacobian)
