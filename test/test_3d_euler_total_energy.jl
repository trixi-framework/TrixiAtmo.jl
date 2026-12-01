@testsnippet EulerTotalEnergy3D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler total energy 3D: elixir_total_energy_baroclinic_instability" setup=[
    Setup,
    EulerTotalEnergy3D
] tags=[:euler_total_energy_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_total_energy_baroclinic_instability.jl"),
                        l2=[
                            6.540849633737609e-7,
                            0.00019729478476977877,
                            0.00042458542703196,
                            0.00018720499335852614,
                            0.07684115237589104
                        ],
                        linf=[
                            4.425235646365877e-6,
                            0.024273602880404255,
                            0.0457032189950376,
                            0.02270956143935811,
                            0.7244735884887632
                        ],
                        tspan=(0.0, 0.01), tol=1e-15, atol=1e-8)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler total energy 3D: elixir_total_energy_held_suarez" setup=[
    Setup,
    EulerTotalEnergy3D
] tags=[:euler_total_energy_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_total_energy_held_suarez.jl"),
                        l2=[
                            0.0032103796301603676,
                            0.0051228067033953035,
                            0.005122806703366379,
                            0.004958160346337939,
                            537.3449365753112
                        ],
                        linf=[
                            0.024477912492387732,
                            0.018960233728577837,
                            0.018960233728733636,
                            0.019524935772864443,
                            2982.2566000149527
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY),
                        trees_per_cube_face=(2, 2))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler total energy 3D: well-balancedness of an isothermal atmosphere" setup=[
    Setup
] tags=[:euler_total_energy_3d] begin
    # An isothermal atmosphere at rest is a discrete steady state for the gravity terms
    # for an isothermal background state, which coincide with the ones of Waruszewski
    # et al. for isothermal states.
    equations = CompressibleEulerTotalEnergyEquations3D(c_p = 1004, c_v = 717,
                                                        gravity = EARTH_GRAVITATIONAL_ACCELERATION)
    polydeg = 3
    mesh = P4estMeshCubedSphereTopography(2, 2, EARTH_RADIUS, 30000.0,
                                          polydeg = polydeg, initial_refinement_level = 0)
    boundary_conditions = (; inside = boundary_condition_slip_wall,
                           outside = boundary_condition_slip_wall)
    for (surface_flux, volume_flux) in ((flux_lmars_combined,
                                         (flux_ranocha,
                                          flux_nonconservative_waruszewski_etal)),
                                        ((FluxLMARS(340), flux_zero),
                                         (flux_chandrashekar,
                                          flux_nonconservative_isothermal)))
        solver = DGSEM(polydeg = polydeg, surface_flux = surface_flux,
                       volume_integral = VolumeIntegralFluxDifferencing(volume_flux))
        semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition_isothermal,
                                            solver,
                                            boundary_conditions = boundary_conditions,
                                            aux_field = aux_field_gravity_earth)
        u_ode = compute_coefficients(0.0, semi)
        du_ode = similar(u_ode)
        TrixiAtmo.Trixi.rhs_hyperbolic!(du_ode, u_ode, semi, 0.0)
        u = TrixiAtmo.Trixi.wrap_array(u_ode, semi)
        du = TrixiAtmo.Trixi.wrap_array(du_ode, semi)
        # The density and the total energy do not change since the momentum vanishes
        @test iszero(du[1, ..])
        @test iszero(du[5, ..])
        # The momentum changes only due to round-off errors
        @test maximum(abs, du[2:4, ..]) < 1.0e-10 * maximum(abs, u[1, ..])
    end
end
