@testsnippet EulerTotalEnergy2D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler total energy 2D: elixir_total_energy_well_balanced" setup=[
    Setup,
    EulerTotalEnergy2D
] tags=[:euler_total_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_total_energy_well_balanced.jl"),
                        l2=[
                            5.916345917827097e-16,
                            1.0858409345409527e-12,
                            1.0867740088635619e-12,
                            1.689060847260525e-10
                        ],
                        linf=[
                            8.659739592076221e-15,
                            1.560717891030328e-11,
                            1.5434719867617588e-11,
                            2.066371962428093e-9
                        ], atol=1e-11)
    # The isothermal atmosphere at rest is a discrete steady state
    @test maximum(abs, Trixi.wrap_array(sol.u[end], semi)[2:3, :, :, :]) < 1.0e-10
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler total energy 2D: elixir_total_energy_well_balanced with isothermal/Souza fluxes" setup=[
    Setup,
    EulerTotalEnergy2D
] tags=[:euler_total_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_total_energy_well_balanced.jl"),
                        l2=[
                            1.0505746864419437e-7,
                            7.519113446271393e-7,
                            1.0448502021630777e-6,
                            0.004344003415888441
                        ],
                        linf=[
                            3.1579291204231197e-7,
                            3.4319387515385967e-6,
                            4.4425059362320825e-6,
                            0.013188520155381411
                        ],
                        surface_flux=(FluxLMARS(340), flux_zero),
                        volume_flux=(flux_kennedy_gruber,
                                     flux_nonconservative_souza_etal))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler total energy 2D: elixir_total_energy_inertia_gravity_waves" setup=[
    Setup,
    EulerTotalEnergy2D
] tags=[:euler_total_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_total_energy_inertia_gravity_waves.jl"),
                        l2=[
                            2.3800966558292577e-7,
                            6.190698961360317e-6,
                            3.382128522184344e-5,
                            0.025214699287484297
                        ],
                        linf=[
                            1.2362349124384053e-6,
                            6.0608227691716365e-5,
                            0.00033470889763584594,
                            0.22875959583325312
                        ],
                        tspan=(0.0, 10.0), atol=5e-11)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler total energy 2D: elixir_total_energy_warm_bubble" setup=[
    Setup,
    EulerTotalEnergy2D
] tags=[:euler_total_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_total_energy_warm_bubble.jl"),
                        l2=[
                            0.00019341553307129596,
                            0.03079255042041846,
                            0.0453735505235167,
                            46.795203604312086
                        ],
                        linf=[
                            0.001548949549581513,
                            0.1748466541614171,
                            0.36989228920812073,
                            332.18738584479433
                        ],
                        tspan=(0.0, 10.0), cells_per_dimension=(16, 8))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler total energy 2D: elixir_total_energy_schaer_mountain" setup=[
    Setup,
    EulerTotalEnergy2D
] tags=[:euler_total_energy_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "mountain_flow",
                                 "elixir_total_energy_schaer_mountain.jl"),
                        l2=[
                            0.00011125845202378635,
                            0.10160758846074451,
                            0.09450230377113614,
                            4.28847206202328
                        ],
                        linf=[
                            0.0018230490010300304,
                            3.0016478006460368,
                            2.340445408461881,
                            61.937493275880115
                        ],
                        tspan=(0.0, 360.0), cells_per_dimension=(20, 12),
                        atol=1e-5)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end
