@testsnippet KernelAbstractionsMPIExamples begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air", "global_circulation")
end

@testitem "KernelAbstractions MPI backend preference" setup=[Setup] tags=[:kernelabstractions_mpi] begin
    @test TrixiAtmo.Trixi._PREFERENCE_THREADING == :kernelabstractions
end

@testitem "KernelAbstractions MPI CPU 3D: elixir_potential_temperature_baroclinic_instability native" setup=[
    Setup,
    KernelAbstractionsMPIExamples
] tags=[:kernelabstractions_mpi] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR,
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
                        # Expected errors are exactly the same as in the serial test!
                        l2=[
                            0.0030320086112184466,
                            0.05144411394023726,
                            0.05238807358575555,
                            0.012609443441337428,
                            0.8067575925333563
                        ],
                        linf=[
                            0.021751907036954288,
                            0.8297225783677513,
                            1.2589734934841315,
                            0.9103791727770297,
                            4.833051748224818
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY), trees_per_cube_face=(2, 2),
                        dt=20)
    # The kernels of KernelAbstractions.jl are used on the CPU, also for the stages of the
    # Rosenbrock-W method and the vertical Jacobian
    @test Trixi.trixi_backend(ode.u0) isa TrixiAtmo.KernelAbstractions.CPU
    # The elixir adapts `semi` before creating the ODE problem
    @test semi === ode.p
    @test real(semi.solver) == Float64
    @test real(semi.solver.basis) == Float64
    @test real(semi.solver.mortar) == Float64
    # TODO: `mesh` is currently not `adapt`ed correctly
    @test real(semi.mesh) == Float64
    @test typeof(semi.equations.c_p) == Float64

    @test ode.u0 isa Array
    @test semi.solver.basis.derivative_matrix isa Array

    @test Trixi.storage_type(semi.cache.elements) === Array
    @test Trixi.storage_type(semi.cache.interfaces) === Array
    @test Trixi.storage_type(semi.cache.boundaries) === Array
    @test Trixi.storage_type(semi.cache.mortars) === Array
    @test semi.cache.aux_vars.aux isa Array

    # Ensure that the RHS computation overwrites existing data in `du` correctly.
    u_ode = copy(ode.u0)
    du_ode = similar(u_ode)
    fill!(du_ode, convert(eltype(du_ode), NaN))
    Trixi.rhs_hyperbolic!(du_ode, u_ode, semi, first(ode.tspan))
    @test all(isfinite, du_ode)

    # Check that the total mass and the total mass-weighted potential temperature are
    # conserved up to round-off errors also with the kernels of KernelAbstractions.jl.
    # The integrals are reduced on the root rank only.
    for v in (1, 5)
        integral_initial = Trixi.integrate((u, aux, equations) -> u[v], ode.u0, semi)
        integral_final = Trixi.integrate((u, aux, equations) -> u[v], sol.u[end], semi)
        if mpi_isroot()
            @test isapprox(integral_final, integral_initial, rtol = 1e-13)
        end
    end

    # Check partitioning: the vertical Jacobian requires that the columns are kept together
    # on the ranks
    @test nelements(solver, semi.cache) % TrixiAtmo.nlayers(mesh) == 0
end

@testitem "KernelAbstractions MPI CPU 3D: elixir_potential_temperature_baroclinic_instability refined" setup=[
    Setup,
    KernelAbstractionsMPIExamples
] tags=[:kernelabstractions_mpi] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR,
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
                        # Expected errors are exactly the same as in the serial test!
                        l2=[
                            0.0005970872705920791,
                            0.038431289513025116,
                            0.038632756816755355,
                            0.017172852115585058,
                            0.11904500311092245
                        ],
                        linf=[
                            0.018453663392483888,
                            0.5470388155796222,
                            0.5996535815534287,
                            0.4283854036100517,
                            4.4675002320772705
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY), trees_per_cube_face=(2, 1),
                        initial_refinement_level=1, dt=20)
    # The kernels of KernelAbstractions.jl are used on the CPU, also for the stages of the
    # Rosenbrock-W method and the vertical Jacobian
    @test Trixi.trixi_backend(ode.u0) isa TrixiAtmo.KernelAbstractions.CPU
    # The elixir adapts `semi` before creating the ODE problem
    @test semi === ode.p
    @test real(semi.solver) == Float64
    @test real(semi.solver.basis) == Float64
    @test real(semi.solver.mortar) == Float64
    # TODO: `mesh` is currently not `adapt`ed correctly
    @test real(semi.mesh) == Float64
    @test typeof(semi.equations.c_p) == Float64

    @test ode.u0 isa Array
    @test semi.solver.basis.derivative_matrix isa Array

    @test Trixi.storage_type(semi.cache.elements) === Array
    @test Trixi.storage_type(semi.cache.interfaces) === Array
    @test Trixi.storage_type(semi.cache.boundaries) === Array
    @test Trixi.storage_type(semi.cache.mortars) === Array
    @test semi.cache.aux_vars.aux isa Array

    # Ensure that the RHS computation overwrites existing data in `du` correctly.
    u_ode = copy(ode.u0)
    du_ode = similar(u_ode)
    fill!(du_ode, convert(eltype(du_ode), NaN))
    Trixi.rhs_hyperbolic!(du_ode, u_ode, semi, first(ode.tspan))
    @test all(isfinite, du_ode)

    # Check that the total mass and the total mass-weighted potential temperature are
    # conserved up to round-off errors also with the kernels of KernelAbstractions.jl.
    # The integrals are reduced on the root rank only.
    for v in (1, 5)
        integral_initial = Trixi.integrate((u, aux, equations) -> u[v], ode.u0, semi)
        integral_final = Trixi.integrate((u, aux, equations) -> u[v], sol.u[end], semi)
        if mpi_isroot()
            @test isapprox(integral_final, integral_initial, rtol = 1e-13)
        end
    end

    # Check partitioning: the vertical Jacobian requires that the columns are kept together
    # on the ranks
    @test nelements(solver, semi.cache) % TrixiAtmo.nlayers(mesh) == 0
end
