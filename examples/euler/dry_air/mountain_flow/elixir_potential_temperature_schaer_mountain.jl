# References:
# - Christoph Schär, Daniel Leuenberger, Oliver Fuhrer, Daniel Lüthi, Claude Girard (2002)
#   A New Terrain-Following Vertical Coordinate Formulation for Atmospheric Prediction Models
#   Monthly Weather Review, 130(10), 2459–2480
#   https://doi.org/10.1175/1520-0493(2002)130

using OrdinaryDiffEqSSPRK
using Trixi, TrixiAtmo

###############################################################################
# semidiscretization of the compressible Euler equations
equations = CompressibleEulerPotentialTemperatureEquations2D(c_p = 1004,
                                                             c_v = 717,
                                                             gravity = EARTH_GRAVITATIONAL_ACCELERATION)

# The setup is not converted by `trixi_adapt`, so it is created with the real type `RealT`
setup = MountainWaveSetup(theta_0 = RealT(280), u0 = RealT(10),
                          brunt_vaisala_frequency = RealT(0.01),
                          z_damping_start = RealT(13000), z_damping_end = RealT(21000),
                          x_damping_start = RealT(20000), x_damping_end = RealT(25000),
                          damping_rate = RealT(0.03))
aux_field = aux_field_gravity

# `trixi_adapt` converts the setup used as initial condition and source terms, but not the
# one of the Dirichlet boundary conditions
boundary = BoundaryConditionDirichlet(isnothing(real_type) ? setup :
                                      similar(setup, real_type))
boundary_conditions = (; x_neg = boundary,
                       x_pos = boundary,
                       y_neg = boundary_condition_slip_wall,
                       y_pos = boundary)

polydeg = 3
basis = LobattoLegendreBasis(polydeg)
surface_flux = (FluxLMARS(340), flux_zero)
volume_flux = (flux_etec, flux_nonconservative_artiano_etal)
volume_integral = VolumeIntegralFluxDifferencing(volume_flux)

solver = DGSEM(basis, surface_flux, volume_integral)

topography = SchärMountain(height = 250, half_width = 5000, wavelength = 4000)
L = 50000
H = 21000

cells_per_dimension = (100, 50)
mesh = P4estMesh(cells_per_dimension, polydeg = polydeg,
                 faces = terrain_following_faces(topography, -L / 2, L / 2, H),
                 initial_refinement_level = 0, periodicity = (false, false))

semi = SemidiscretizationHyperbolic(mesh, equations, setup, solver,
                                    source_terms = setup,
                                    boundary_conditions = boundary_conditions,
                                    aux_field = aux_field)

# Setting `real_type` allows to change the real number type, e.g., to `Float32`.
# This is particularly useful when changing the `storage_type` to a GPU array
# type such as `MtlArray` (Apple), `ROCArray` (AMD), or `CuArray` (NVIDIA CUDA).
# On GPUs, the surface and volume fluxes must combine the conservative and nonconservative
# contributions, see `Trixi.combine_conservative_and_nonconservative_fluxes`, e.g.,
# `surface_flux = flux_lmars_combined` and
# `volume_flux = flux_etec_artiano_etal`.
semi = trixi_adapt(semi; real_type = nothing, storage_type = nothing)

###############################################################################
# ODE solvers, callbacks etc.
T = 5
tspan = (0.0, T * 3600.0) # 5 hours

ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()

analysis_interval = 1000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     analysis_integrals = ())

alive_callback = AliveCallback(analysis_interval = analysis_interval)

save_solution = SaveSolutionCallback(dt = 600.0,
                                     save_initial_solution = true,
                                     save_final_solution = true,
                                     solution_variables = cons2prim)

callbacks = CallbackSet(summary_callback,
                        analysis_callback,
                        alive_callback,
                        save_solution)

###############################################################################
# run the simulation
# Use `SSPRK43()` without `thread = Trixi.Threaded()` on GPUs
time_integrator = SSPRK43(thread = Trixi.Threaded())
sol = solve(ode, time_integrator;
            maxiters = 1.0e7, ode_default_options()..., callback = callbacks)
