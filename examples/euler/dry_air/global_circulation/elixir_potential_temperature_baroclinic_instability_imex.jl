# An idealized baroclinic instability test case, integrated with the linear IMEX method
# `ARS343` and the vertically implicit Jacobian `JacobianVerticalTwoSided`, using the
# specialization that combines conservative and nonconservative fluxes in a single kernel,
# see `Trixi.combine_conservative_and_nonconservative_fluxes`.
#
# References:
# - Paul A. Ullrich, Thomas Melvin, Christiane Jablonowski, Andrew Staniforth (2013)
#   A proposed baroclinic wave test case for deep- and shallow-atmosphere dynamical cores
#   https://doi.org/10.1002/qj.2241

using Trixi, TrixiAtmo

equations = CompressibleEulerPotentialTemperatureEquations3D(c_p = 1004,
                                                             c_v = 717,
                                                             gravity = EARTH_GRAVITATIONAL_ACCELERATION)

initial_condition = initial_condition_baroclinic_instability
aux_field = aux_field_gravity_earth

boundary_conditions = (; inside = boundary_condition_slip_wall,
                       outside = boundary_condition_slip_wall)

polydeg = 4
# The surface flux is equivalent to `(FluxLMARS(340), flux_zero)`, but returns both
# contributions from a single kernel. The volume flux is equivalent to
# `(flux_kennedy_gruber, flux_nonconservative_souza_etal)`, but `FluxTurbo` selects a
# SIMD-vectorized implementation of the flux differencing volume integral.
surface_flux = flux_lmars_combined
volume_flux = FluxTurbo(flux_kennedy_gruber, flux_nonconservative_souza_etal)

solver = DGSEM(polydeg = polydeg, surface_flux = surface_flux,
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))
trees_per_cube_face = (20, 13)
mesh = P4estMeshCubedSphereTopography(trees_per_cube_face..., EARTH_RADIUS, 30000,
                                      polydeg = polydeg, initial_refinement_level = 0,
                                      keep_columns_together = true)

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    source_terms = source_terms_coriolis,
                                    boundary_conditions = boundary_conditions,
                                    aux_field = aux_field)

# Setting `real_type` allows to change the real number type, e.g., to `Float32`.
# This is particularly useful when changing the `storage_type` to a GPU array
# type such as `ROCArray` (AMD) or `CuArray` (NVIDIA CUDA).
# On such backends, `tuning` selects performance settings of the kernels, e.g.,
# `Tuning(flux_differencing_kernel = FullSweep())` for the kernel used for the
# flux differencing volume integral.
semi = trixi_adapt(semi; real_type = nothing, storage_type = nothing,
                   tuning = nothing)

###############################################################################
# ODE solvers, callbacks etc.
T = 10 # 10 days
tspan = (0.0, T * SECONDS_PER_DAY) # time in seconds for 10 days

ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()

analysis_interval = 1000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval)

alive_callback = AliveCallback(analysis_interval = analysis_interval)

save_solution = SaveSolutionCallback(dt = SECONDS_PER_DAY / 4, save_initial_solution = true,
                                     save_final_solution = true)

callbacks = CallbackSet(summary_callback,
                        analysis_callback,
                        alive_callback,
                        save_solution)

###############################################################################
# Use a linear IMEX method with the vertically implicit Jacobian. In contrast to the
# Rosenbrock-W methods, the linear IMEX methods treat the difference between the right-hand
# side and the approximate Jacobian explicitly, which restricts the time step further.
jacobian = JacobianVerticalTwoSided(c = 340)

dt = 40 # seconds
sol = Trixi.solve(ode, ARS343(); dt = dt, callback = callbacks, jacobian = jacobian)
