@testsnippet EulerPotentialTemperature2D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_inertia_gravity_waves" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_inertia_gravity_waves.jl"),
                        l2=[
                            1.9339405821677026e-6,
                            0.00013683965376081811,
                            7.29177574669148e-5,
                            4.96882800169264e-5
                        ],
                        linf=[
                            9.429933027771398e-6,
                            0.0007028861243760787,
                            0.00027858379785030096,
                            0.00019017295556977842
                        ], tspan=(0.0, 1800.0))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)

    # Check that the total mass and the total mass-weighted potential temperature are
    # conserved up to round-off errors
    for v in (1, 4)
        integral_initial = Trixi.integrate((u, aux, equations) -> u[v], ode.u0, semi)
        integral_final = Trixi.integrate((u, aux, equations) -> u[v], sol.u[end], semi)
        @test isapprox(integral_final, integral_initial, rtol = 1e-13)
    end

    # The kernels of the vertical Jacobian access the arrays without bounds checks, so the
    # explicit bounds checks before launching them must catch arrays of the wrong size
    jacobian_cache = TrixiAtmo.create_cache_jacobian(jacobian, semi, ode.u0)
    backend = jacobian_cache.backend
    (; u_vertical) = jacobian_cache
    @test isnothing(TrixiAtmo.check_axes_columns(jacobian_cache))
    u_vertical_too_small = similar(u_vertical, Base.front(size(u_vertical))...,
                                   size(u_vertical, 4) - 1)
    @test_throws DimensionMismatch TrixiAtmo.state2columns!(backend,
                                                            u_vertical_too_small,
                                                            Trixi.wrap_array(ode.u0,
                                                                             semi),
                                                            jacobian_cache, semi)

    # Meshes without a bottom boundary or whose second reference coordinate points
    # downwards are rejected
    cases_invalid = (((true, true), (xi, eta) -> SVector(xi, eta),
                      boundary_condition_periodic),
                     ((true, false), (xi, eta) -> SVector(-xi, -eta),
                      boundary_conditions))
    for (periodicity, mapping, boundary_conditions_invalid) in cases_invalid
        mesh_invalid = P4estMesh((4, 3), polydeg = 1, mapping = mapping,
                                 periodicity = periodicity)
        semi_invalid = SemidiscretizationHyperbolic(mesh_invalid, equations,
                                                    initial_condition_gravity_waves, solver,
                                                    boundary_conditions = boundary_conditions_invalid,
                                                    aux_field = aux_field_gravity)
        u0_invalid = Trixi.compute_coefficients(0.0, semi_invalid)
        @test_throws ArgumentError TrixiAtmo.create_cache_jacobian(jacobian, semi_invalid,
                                                                   u0_invalid)
    end
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_inertia_gravity_waves refined" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d] begin
    # The same mesh as `cells_per_dimension = (30, 6)`, with one level of refinement of
    # (15, 3) trees
    mesh_refined = P4estMesh((15, 3), polydeg = 1,
                             coordinates_min = (0.0, 0.0),
                             coordinates_max = (300_000.0, 10_000.0),
                             periodicity = (true, false), initial_refinement_level = 1)
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_inertia_gravity_waves.jl"),
                        l2=[
                            1.1140634454577314e-6,
                            2.319417993053967e-5,
                            0.00011819825965163313,
                            0.0001736418177258794
                        ],
                        linf=[
                            3.12493368270772e-6,
                            9.342274947954365e-5,
                            0.0006327892334868549,
                            0.0004786451538052461
                        ],
                        tspan=(0.0, 10.0), mesh=mesh_refined)
    # Two layers of elements per layer of trees
    @test TrixiAtmo.nlayers(mesh) == 6

    # The same solution as on the mesh without refinement up to round-off errors, since the
    # elements and their columns are the same in another order
    errors_refined = analysis_callback(sol)
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "buoyancy",
                           "elixir_potential_temperature_inertia_gravity_waves.jl"),
                  tspan = (0.0, 10.0), cells_per_dimension = (30, 6))
    errors = analysis_callback(sol)
    @test isapprox(errors_refined.l2, errors.l2, rtol = 1e-8)
    @test isapprox(errors_refined.linf, errors.linf, rtol = 1e-8)

    # The vertical Jacobian requires the same refinement level in all elements. Mark cells
    # for `Trixi.refine!` (> 0) and `Trixi.coarsen!` (< 0) as the AMR callback does.
    function mark_cells!(mesh, lambda)
        iter_volume_c = Trixi.cfunction(Trixi.copy_to_quad_iter_volume, Val(2))
        Trixi.iterate_p4est(mesh.p4est, lambda; iter_volume_c = iter_volume_c)
        return nothing
    end
    function create_cache_jacobian_on(mesh)
        semi_ = SemidiscretizationHyperbolic(mesh, equations,
                                             initial_condition_gravity_waves, solver,
                                             boundary_conditions = boundary_conditions,
                                             aux_field = aux_field_gravity)
        u_ode = Trixi.compute_coefficients(first(ode.tspan), semi_)
        return TrixiAtmo.create_cache_jacobian(jacobian, semi_, u_ode)
    end
    # One refined element: the number of elements is not that of a uniform refinement
    ncells_uniform = Trixi.ncells(mesh_refined)
    lambda = zeros(Int, ncells_uniform)
    lambda[1] = 1
    mark_cells!(mesh_refined, lambda)
    Trixi.refine!(mesh_refined)
    @test Trixi.ncells(mesh_refined) == ncells_uniform + 3
    @test_throws ArgumentError create_cache_jacobian_on(mesh_refined)
    # Additionally one coarsened tree: the number of elements is that of a uniform
    # refinement, but the elements have different levels
    trees = Trixi.unsafe_wrap_sc(Trixi.p4est_tree_t, mesh_refined.p4est.trees)
    offset = trees[2].quadrants_offset
    lambda = zeros(Int, Trixi.ncells(mesh_refined))
    lambda[(offset + 1):(offset + 4)] .= -1
    mark_cells!(mesh_refined, lambda)
    Trixi.coarsen!(mesh_refined)
    @test Trixi.ncells(mesh_refined) == ncells_uniform
    @test_throws ArgumentError create_cache_jacobian_on(mesh_refined)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_inertia_gravity_waves JacobianVerticalOneSided" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d] begin
    # The same reference values as with `JacobianVerticalTwoSided`, since both condensations
    # give the same solution up to round-off errors, with the speed of sound of the elixir
    cs = sqrt(1004 / 717 * (1004 - 717) * 250)
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_inertia_gravity_waves.jl"),
                        l2=[
                            1.9339405821677026e-6,
                            0.00013683965376081811,
                            7.29177574669148e-5,
                            4.96882800169264e-5
                        ],
                        linf=[
                            9.429933027771398e-6,
                            0.0007028861243760787,
                            0.00027858379785030096,
                            0.00019017295556977842
                        ],
                        tspan=(0.0, 1800.0),
                        jacobian=JacobianVerticalOneSided(c = cs))

    # Both condensations give the same solution, also with more layers, with a single layer,
    # with another polynomial degree, on a refined mesh, and for the
    # `CompressibleEulerEnergyEquations2D`
    function test_same_solution(semi, u_ode, t)
        RealT = eltype(u_ode)
        gamma_dt = convert(RealT, 20)
        b_ode = similar(u_ode)
        Trixi.rhs_hyperbolic!(b_ode, u_ode, semi, t)
        x_one_sided, x_two_sided = map((JacobianVerticalOneSided(c = 340),
                                        JacobianVerticalTwoSided(c = 340))) do jacobian
            jacobian_cache = TrixiAtmo.create_cache_jacobian(jacobian, semi, u_ode)
            TrixiAtmo.update_jacobian!(jacobian_cache, u_ode, semi, gamma_dt)
            x_ode = copy(b_ode)
            TrixiAtmo.solve_jacobian!(x_ode, jacobian_cache, u_ode, semi, gamma_dt)
            return x_ode
        end
        # Preserve original memory since it will be `unsafe_wrap`ped and might
        # thus otherwise be garbage collected
        GC.@preserve x_one_sided x_two_sided begin
            x1 = Trixi.wrap_array(x_one_sided, semi)
            x2 = Trixi.wrap_array(x_two_sided, semi)
            # Compare the variables separately, since they have very different magnitudes.
            # The round-off errors of the density reach about 1200 eps with `polydeg = 4`.
            for v in eachvariable(semi.equations)
                @test isapprox(view(x1, v, ..), view(x2, v, ..), rtol = 10_000 * eps(RealT))
            end
        end
        return nothing
    end
    test_same_solution(semi, ode.u0, first(ode.tspan))
    mesh_refined = P4estMesh((2, 3), polydeg = 3,
                             coordinates_min = (0.0, 0.0),
                             coordinates_max = (300_000.0, 10_000.0),
                             periodicity = (true, false), initial_refinement_level = 1)
    for kwargs in ((; cells_per_dimension = (4, 6), polydeg = 4),
                   (; cells_per_dimension = (4, 1)),
                   (; mesh = mesh_refined),
                   (;
                    equations = CompressibleEulerEnergyEquations2D(c_p = 1004, c_v = 717,
                                                                   gravity = EARTH_GRAVITATIONAL_ACCELERATION),
                    surface_flux = (FluxLMARS(cs), flux_zero),
                    volume_flux = (flux_ranocha, flux_nonconservative_isothermal)))
        trixi_include(@__MODULE__,
                      joinpath(EXAMPLES_DIR, "buoyancy",
                               "elixir_potential_temperature_inertia_gravity_waves.jl");
                      sol = nothing, kwargs...)
        test_same_solution(semi, ode.u0, first(ode.tspan))
    end
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_linear_hydrostatic" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "mountain_flow",
                                 "elixir_potential_temperature_linear_hydrostatic.jl"),
                        l2=[
                            2.669332229493225e-6,
                            0.0006518362209690377,
                            0.00011039658133803138,
                            0.00022353351014161769
                        ],
                        linf=[
                            2.7590006774769193e-5,
                            0.017497225180171938,
                            0.0018056117333556639,
                            0.001078532265978538
                        ],
                        tspan=(0.0, 360.0), cells_per_dimension=(20, 12),
                        atol=1e-5)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_linear_nonhydrostatic" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "mountain_flow",
                                 "elixir_potential_temperature_linear_nonhydrostatic.jl"),
                        l2=[
                            4.345825921806206e-7,
                            0.00018887049967917287,
                            0.00012755555800319474,
                            8.576762747892351e-5
                        ],
                        linf=[
                            1.0334839461112466e-5,
                            0.013797647921778733,
                            0.007877448577194057,
                            0.0003272987411264694
                        ], tspan=(0.0, 360.0), cells_per_dimension=(20, 12),
                        atol=1e-5)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_schaer_mountain" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "mountain_flow",
                                 "elixir_potential_temperature_schaer_mountain.jl"),
                        l2=[
                            0.00010948264917453087,
                            0.09903481134935169,
                            0.09822804596320808,
                            0.004246742748260301
                        ],
                        linf=[
                            0.0017570540164735249,
                            2.3792558995181707,
                            2.354163023687955,
                            0.0764797692902448
                        ],
                        tspan=(0.0, 360.0), cells_per_dimension=(20, 12),
                        atol=1e-5)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_schaer_mountain with combined fluxes" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "mountain_flow",
                                 "elixir_potential_temperature_schaer_mountain.jl"),
                        l2=[
                            0.00010948264917453087,
                            0.09903481134935169,
                            0.09822804596320808,
                            0.004246742748260301
                        ],
                        linf=[
                            0.0017570540164735249,
                            2.3792558995181707,
                            2.354163023687955,
                            0.0764797692902448
                        ],
                        tspan=(0.0, 360.0), cells_per_dimension=(20, 12),
                        atol=1e-5,
                        surface_flux=flux_lmars_combined,
                        volume_flux=flux_etec_artiano_etal)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_well_balanced_curvilinear" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_well_balanced_curvilinear.jl"),
                        l2=[
                            1.9638272579852512e-8,
                            9.794074039239054e-13,
                            9.90302138162671e-13,
                            5.891481774330958e-6
                        ],
                        linf=[
                            5.575406336610911e-8,
                            1.5959531831834447e-11,
                            1.575602141459924e-11,
                            1.6726218973417417e-5
                        ], atol=1e-5)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_well_balanced_curvilinear with isothermal/Souza fluxes" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_well_balanced_curvilinear.jl"),
                        l2=[
                            1.9676517857526736e-8,
                            1.5583712851610544e-7,
                            1.9956396607024943e-7,
                            5.902955362653274e-6
                        ],
                        linf=[
                            5.695755511681e-8,
                            9.548396023850076e-7,
                            1.3602645625916122e-6,
                            1.708726631477475e-5
                        ], surface_flux=(flux_ec, flux_nonconservative_isothermal),
                        volume_flux=(flux_etec, flux_nonconservative_souza_etal), atol=1e-5)

    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_well_balanced_curvilinear with flux_lmars_es" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d] begin
    # The combined surface flux `flux_lmars_es` uses its own specialization of the free-slip
    # boundary condition `boundary_condition_slip_wall`. The atmosphere stays at rest up to
    # round-off errors.
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_well_balanced_curvilinear.jl"),
                        l2=[
                            1.963827258116934e-8,
                            9.781039919469813e-13,
                            9.901642220638016e-13,
                            5.8914817741303825e-6
                        ],
                        linf=[
                            5.575406336610911e-8,
                            1.5812657372404322e-11,
                            1.5967695573500046e-11,
                            1.6726218973417417e-5
                        ], surface_flux=flux_lmars_es, atol=1e-5)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_robert_bubble" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_robert_bubble.jl"),
                        l2=[
                            4.3406554813061024e-5,
                            0.0016924594668553596,
                            0.002272895766783168,
                            0.0025209103450235496
                        ],
                        linf=[
                            0.00026253980321122583,
                            0.00764409768320462,
                            0.0111236926691191,
                            0.013215426049498546
                        ],
                        tspan=(0.0, 1.0), cells_per_dimension=(8, 8))

    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: elixir_potential_temperature_robert_bubble with flux_ec/flux_etec" setup=[
    Setup,
    EulerPotentialTemperature2D
] tags=[:euler_1d_2d, :upstream] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "buoyancy",
                                 "elixir_potential_temperature_robert_bubble.jl"),
                        l2=[
                            4.342413055592755e-5,
                            0.0016945803933380045,
                            0.002274914518054041,
                            0.0025178880253885075
                        ],
                        linf=[
                            0.00026378589582520817,
                            0.00781773220859705,
                            0.011480660134785742,
                            0.012652115689945731
                        ],
                        tspan=(0.0, 1.0), cells_per_dimension=(8, 8),
                        surface_flux=(flux_ec, flux_zero),
                        volume_flux=(flux_etec, flux_zero))

    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 2D: trixi_adapt converts MountainWaveSetup" setup=[
    Setup
] tags=[:euler_1d_2d] begin
    setup = MountainWaveSetup(theta_0 = 280, u0 = 10, brunt_vaisala_frequency = 0.01,
                              z_damping_start = 13000, z_damping_end = 21000,
                              x_damping_start = 20000, x_damping_end = 25000,
                              damping_rate = 0.03)
    setup_float32 = @inferred similar(setup, Float32)
    @test setup_float32 isa MountainWaveSetup{Float32}
    @test setup_float32.brunt_vaisala_frequency === 0.01f0
    @test similar(setup_float32, Float64) isa MountainWaveSetup{Float64}

    # The setup is converted as initial condition, source terms, and boundary value function
    # of a Dirichlet boundary condition of a semidiscretization
    equations = CompressibleEulerPotentialTemperatureEquations2D(c_p = 1004, c_v = 717,
                                                                 gravity = EARTH_GRAVITATIONAL_ACCELERATION)
    mesh = P4estMesh((4, 2), polydeg = 1, coordinates_min = (-25000.0, 0.0),
                     coordinates_max = (25000.0, 21000.0), periodicity = false)
    solver = DGSEM(polydeg = 2, surface_flux = (FluxLMARS(340), flux_zero),
                   volume_integral = VolumeIntegralFluxDifferencing((flux_etec,
                                                                     flux_nonconservative_artiano_etal)))
    boundary_conditions = (; x_neg = BoundaryConditionDirichlet(setup),
                           x_pos = BoundaryConditionDirichlet(setup),
                           y_neg = boundary_condition_slip_wall,
                           y_pos = boundary_condition_slip_wall)
    semi = SemidiscretizationHyperbolic(mesh, equations, setup, solver,
                                        source_terms = setup,
                                        boundary_conditions = boundary_conditions,
                                        aux_field = aux_field_gravity)
    semi_float32 = trixi_adapt(semi; real_type = Float32)
    @test semi_float32.initial_condition isa MountainWaveSetup{Float32}
    @test semi_float32.source_terms isa MountainWaveSetup{Float32}
    @test semi_float32.boundary_conditions.boundary_conditions.x_neg.boundary_value_function isa
          MountainWaveSetup{Float32}
    @test semi_float32.equations isa
          CompressibleEulerPotentialTemperatureEquations2D{Float32}
end
