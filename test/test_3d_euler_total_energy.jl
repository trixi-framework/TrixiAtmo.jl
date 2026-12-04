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
                            3.277547782104768e-11,
                            1.054094603614835e-6,
                            1.054027998666428e-6,
                            7.125336955547744e-7,
                            9.819690489661386e-6
                        ],
                        linf=[
                            4.182701518473664e-9,
                            1.0643231011105181e-5,
                            1.0643231011105181e-5,
                            7.278734404121372e-6,
                            0.0012428232876118273
                        ],
                        tspan=(0.0, 0.01), tol=1e-15, atol=1e-8)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)

    # The total mass and the total energy are conserved up to round-off errors, since the
    # total energy includes the potential energy, such that gravity enters only the
    # momentum equations
    for v in (1, 5)
        integral_initial = Trixi.integrate((u, aux, equations) -> u[v], ode.u0, semi)
        integral_final = Trixi.integrate((u, aux, equations) -> u[v], sol.u[end], semi)
        @test isapprox(integral_final, integral_initial, rtol = 1e-13)
    end
end

@testitem "Euler total energy 3D: elixir_total_energy_held_suarez" setup=[
    Setup,
    EulerTotalEnergy3D
] tags=[:euler_total_energy_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_total_energy_held_suarez.jl"),
                        l2=[
                            0.001171426987650972,
                            0.005302362267829604,
                            0.005302362267790162,
                            0.005007395054839026,
                            93.95751493295408
                        ],
                        linf=[
                            0.004380586800242892,
                            0.01819577876759933,
                            0.018195778767728512,
                            0.01893467170970496,
                            339.2901573971467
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
