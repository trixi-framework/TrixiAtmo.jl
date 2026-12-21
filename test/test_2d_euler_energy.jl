@testsnippet EulerEnergy2D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler energy 2D: elixir_energy_inertia_gravity_waves" setup=[
    Setup,
    EulerEnergy2D
] tags=[:euler_1d_2d] begin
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

@testitem "Euler energy 2D: elixir_potential_temperature_inertia_gravity_waves with CompressibleEulerEnergyEquations2D" setup=[
    Setup,
    EulerEnergy2D
] tags=[:euler_1d_2d] begin
    # The vertical Jacobian of the potential temperature formulation, transformed to the
    # variables of the energy formulation
    cs = sqrt(1004 / 717 * (1004 - 717) * 250)
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_inertia_gravity_waves.jl"),
                        equations=CompressibleEulerEnergyEquations2D(c_p = 1004, c_v = 717,
                                                                     gravity = EARTH_GRAVITATIONAL_ACCELERATION),
                        surface_flux=(FluxLMARS(cs), flux_zero),
                        volume_flux=(flux_ranocha, flux_nonconservative_isothermal),
                        l2=[
                            2.3765005094529005e-7,
                            6.178860800062083e-6,
                            3.3775226610599535e-5,
                            0.04375701372130375
                        ],
                        linf=[
                            1.233000302303111e-6,
                            6.048700926442052e-5,
                            0.00033424654580007924,
                            0.2719439000065904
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
] tags=[:euler_1d_2d] begin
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
