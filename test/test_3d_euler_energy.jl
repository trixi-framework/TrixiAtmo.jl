@testsnippet EulerEnergy3D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler energy 3D: elixir_energy_baroclinic_instability" setup=[
    Setup,
    EulerEnergy3D
] tags=[:euler_energy_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_energy_baroclinic_instability.jl"),
                        l2=[
                            4.719693291743409e-8,
                            1.1804129859963717e-5,
                            2.3893620729210802e-5,
                            1.082676021321086e-5,
                            0.010186605139015205
                        ],
                        linf=[
                            5.220643066738972e-7,
                            0.00187781194152675,
                            0.003385376335397525,
                            0.0019464349206512075,
                            0.1308435811952222
                        ], tspan=(0.0, 0.01), atol=1e-8)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end
