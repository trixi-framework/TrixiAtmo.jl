@testsnippet EulerVectorInvariant3D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler vector invariant 3D: elixir_vector_invariant_baroclinic_instability" setup=[
    Setup,
    EulerVectorInvariant3D
] tags=[:euler_vector_invariant_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_vector_invariant_baroclinic_instability.jl"),
                        l2=[
                            0.0005185551299287267,
                            0.017027946733527123,
                            0.015090140614023183,
                            0.014702882992641452,
                            0.13991185540136739
                        ],
                        linf=[
                            0.0042159768909393325,
                            0.9447573727451608,
                            0.5192256773744095,
                            0.9433479850580011,
                            1.0011213917659916
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY), trees_per_cube_face=(2, 2),
                        dt=20)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler vector invariant 3D: elixir_vector_invariant_baroclinic_instability without FluxTurbo" setup=[
    Setup,
    EulerVectorInvariant3D
] tags=[:euler_vector_invariant_3d] begin
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_vector_invariant_baroclinic_instability.jl"),
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2), dt = 20)
    u_ode_specialized = copy(sol.u[end])

    # Same fluxes, but without the SIMD-vectorized flux differencing volume integral
    # selected by `FluxTurbo`
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_vector_invariant_baroclinic_instability.jl"),
                  volume_flux = flux_etec,
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2), dt = 20)
    u_ode = copy(sol.u[end])

    @test u_ode_specialized ≈ u_ode
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end
