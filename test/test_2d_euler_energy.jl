@testsnippet EulerEnergy2D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler energy 2D: elixir_energy_inertia_gravity_waves" setup=[
    Setup,
    EulerEnergy2D
] tags=[:euler_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_energy_inertia_gravity_waves.jl"),
                        l2=[
                            2.3800999105272615e-7,
                            6.190703408721927e-6,
                            3.3821288686132935e-5,
                            0.04382810097184301
                        ],
                        linf=[
                            1.2362858294867607e-6,
                            6.0616987290984525e-5,
                            0.00033470830315131473,
                            0.27272386016556993
                        ], tspan=(0.0, 10.0), atol=5e-11)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler energy 2D: elixir_potential_temperature_inertia_gravity_waves_hevi with CompressibleEulerEnergyEquations2D" setup=[
    Setup,
    EulerEnergy2D
] tags=[:euler_energy_2d] begin
    # The vertical Jacobian of the potential temperature formulation, transformed to the
    # variables of the energy formulation
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_inertia_gravity_waves_hevi.jl"),
                        equations=CompressibleEulerEnergyEquations2D(c_p = 1004, c_v = 717,
                                                                     gravity = 9.81),
                        surface_flux=(FluxLMARS(340), flux_zero),
                        volume_flux=(flux_ranocha, flux_nonconservative_isothermal),
                        l2=[
                            1.150744257818186e-5,
                            0.0002301812087567668,
                            3.38482130895628e-5,
                            2.065039745549723
                        ],
                        linf=[
                            2.548641378008476e-5,
                            0.0005362837422033806,
                            0.0003367726386634371,
                            4.618074956233613
                        ],
                        tspan=(0.0, 10.0))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)

    # Check that the total mass is conserved up to round-off errors
    mass_initial = Trixi.integrate((u, aux, equations) -> u[1], ode.u0, semi)
    mass_final = Trixi.integrate((u, aux, equations) -> u[1], sol.u[end], semi)
    @test isapprox(mass_final, mass_initial, rtol = 1e-13)
end

@testitem "Euler energy 2D: elixir_covariant_energy_inertia_gravity_waves" setup=[
    Setup,
    EulerEnergy2D
] tags=[:euler_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_covariant_energy_inertia_gravity_waves.jl"),
                        l2=[
                            5.986441694838273e-8,
                            1.6527854310546966e-9,
                            5.412117115516673e-8,
                            0.01678917928317668
                        ],
                        linf=[
                            7.415741256622255e-7,
                            2.0783123345566312e-8,
                            5.332369591815093e-7,
                            0.18741797714028507
                        ], tspan=(0.0, 10.0))
end
