# Warm bubble test case with the compressible Euler equations in total energy formulation,
# using the kinetic energy preserving scheme of Souza et al. (2023).
#
# References:
# - Wicker, L. J., and Skamarock, W. C. (1998)
#   A time-splitting scheme for the elastic equations incorporating
#   second-order Runge–Kutta time differencing
#   https://doi.org/10.1175/1520-0493(1998)126%3C1992:ATSSFT%3E2.0.CO;2
# - Bryan and Fritsch (2002)
#   A Benchmark Simulation for Moist Nonhydrostatic Numerical Models
#   https://doi.org/10.1175/1520-0493(2002)130<2917:ABSFMN>2.0.CO;2
# - Souza et al. (2023)
#   The Flux-Differencing Discontinuous Galerkin Method Applied to an Idealized Fully
#   Compressible Nonhydrostatic Dry Atmosphere
#   https://doi.org/10.1029/2022MS003527

using OrdinaryDiffEqLowStorageRK
using Trixi, TrixiAtmo

function initial_condition_warm_bubble(x, t,
                                       equations::CompressibleEulerTotalEnergyEquations2D)
    RealT = eltype(x)
    @unpack c_p, c_v, R, p_0 = equations
    g = equations.g

    # center of perturbation
    center_x = 10000
    center_z = 2000
    # radius of perturbation
    radius = 2000
    # distance of current x to center of perturbation
    r = sqrt((x[1] - center_x)^2 + (x[2] - center_z)^2)

    # perturbation in potential temperature
    potential_temperature_ref = 300
    potential_temperature_perturbation = zero(RealT)
    if r <= radius
        potential_temperature_perturbation = 2 * cospi(0.5f0 * r / radius)^2
    end
    potential_temperature = potential_temperature_ref + potential_temperature_perturbation

    # Exner pressure, solves hydrostatic equation for x[2]
    exner = 1 - g / (c_p * potential_temperature) * x[2]

    # pressure
    p = p_0 * exner^(c_p / R)

    # temperature
    T = potential_temperature * exner

    # density
    rho = p / (R * T)

    v1 = 20
    v2 = 0
    aux = aux_field_gravity(x, equations)
    return prim2cons(SVector(rho, v1, v2, p), aux, equations)
end

equations = CompressibleEulerTotalEnergyEquations2D(c_p = 1004,
                                                    c_v = 717,
                                                    gravity = EARTH_GRAVITATIONAL_ACCELERATION)

initial_condition = initial_condition_warm_bubble
aux_field = aux_field_gravity

surface_flux = flux_lmars_combined
volume_flux = flux_kennedy_gruber_souza_etal

polydeg = 3
solver = DGSEM(polydeg = polydeg, surface_flux = surface_flux,
               volume_integral = VolumeIntegralFluxDifferencing(volume_flux))

coordinates_min = (0.0, 0.0)
coordinates_max = (20_000.0, 10_000.0)
cells_per_dimension = (64, 32)
mesh = P4estMesh(cells_per_dimension, polydeg = 1,
                 coordinates_min = coordinates_min, coordinates_max = coordinates_max,
                 periodicity = (true, false))

boundary_conditions = (; y_neg = boundary_condition_slip_wall,
                       y_pos = boundary_condition_slip_wall)

semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                    boundary_conditions = boundary_conditions,
                                    aux_field = aux_field)

###############################################################################
# ODE solvers, callbacks etc.

tspan = (0.0, 1000.0)  # 1000 seconds final time
ode = semidiscretize(semi, tspan)

summary_callback = SummaryCallback()

analysis_interval = 1000
analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                     extra_analysis_integrals = (entropy,))

alive_callback = AliveCallback(analysis_interval = analysis_interval)

save_solution = SaveSolutionCallback(dt = 10.0,
                                     save_initial_solution = true,
                                     save_final_solution = true,
                                     solution_variables = cons2prim)

stepsize_callback = StepsizeCallback(cfl = 1.0)

callbacks = CallbackSet(summary_callback,
                        analysis_callback, alive_callback,
                        save_solution,
                        stepsize_callback)

###############################################################################
# run the simulation

sol = solve(ode, CarpenterKennedy2N54(williamson_condition = false),
            dt = 1, # solve needs some value here but it will be overwritten by the stepsize_callback
            save_everystep = false, callback = callbacks);
