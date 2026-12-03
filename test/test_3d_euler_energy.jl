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
                            6.540827547514395e-7,
                            0.0001972937313811121,
                            0.00042458497371703434,
                            0.00018720446122477726,
                            0.06698234918918748
                        ],
                        linf=[
                            4.42523425103758e-6,
                            0.024276205576123866,
                            0.04570236938186356,
                            0.022711920085996914,
                            0.9490993925137445
                        ], tspan=(0.0, 0.01), atol=1e-8)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end
