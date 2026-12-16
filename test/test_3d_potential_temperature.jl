@testsnippet EulerPotentialTemperature3D begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_taylor_green_vortex" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_taylor_green_vortex.jl"),
                        l2=[
                            0.007135833158819355,
                            0.05920026666636394,
                            0.058302519710783984,
                            0.09239792853460427,
                            0.0026512482044306874
                        ],
                        linf=[
                            0.025211900914064778,
                            0.1626379859810771,
                            0.1567281830166123,
                            0.2914137341434033,
                            0.010285071822802083
                        ],
                        tspan=(0.0, 1.0))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_taylor_green_vortex with flux_ec" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_taylor_green_vortex.jl"),
                        l2=[
                            0.00713580882298077,
                            0.05920027226189781,
                            0.05830253041920023,
                            0.09239789909513721,
                            0.0026512387869924467
                        ],
                        linf=[
                            0.025211360864895616,
                            0.1626378819726536,
                            0.15673002075139453,
                            0.2914131870829597,
                            0.010284993042893986
                        ],
                        tspan=(0.0, 1.0), surface_flux=(flux_ec, flux_zero),
                        volume_flux=(flux_ec, flux_zero))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_taylor_green_vortex with flux_tec" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_taylor_green_vortex.jl"),
                        l2=[
                            0.007135944983851745,
                            0.05920027807981362,
                            0.05830252313445877,
                            0.09239791128377808,
                            0.0026512477402571037
                        ],
                        linf=[
                            0.02521600221697473,
                            0.16264074629051783,
                            0.15673138446141865,
                            0.29141401520767773,
                            00.010285068999815183
                        ],
                        tspan=(0.0, 1.0), surface_flux=(flux_tec, flux_zero),
                        volume_flux=(flux_tec, flux_zero))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_taylor_green_vortex with FluxLMARS/flux_tec" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "tests",
                                 "elixir_potential_temperature_taylor_green_vortex.jl"),
                        l2=[
                            0.006704842021819753,
                            0.018574880297682488,
                            0.018606626958508878,
                            0.010451109496991842,
                            0.0032071378388946444
                        ],
                        linf=[
                            0.025690924689206418,
                            0.04766269256457434,
                            0.050155417906555394,
                            0.030904595875059383,
                            0.012502671674568866
                        ],
                        tspan=(0.0, 0.2), surface_flux=(FluxLMARS(340.0), flux_zero),
                        volume_flux=(flux_tec, flux_zero), atol=5e-6)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities)
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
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
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)

    # Check that the total mass and the total mass-weighted potential temperature are
    # conserved up to round-off errors. The explicit part of the scheme is conservative, and
    # the implicit stages are conservative as well since the vertical Jacobian is in flux
    # form with the same quadrature weights and metric terms as the semidiscretization.
    for v in (1, 5)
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
    @test_throws DimensionMismatch TrixiAtmo.ldiv_interior_forward!(backend,
                                                                    jacobian_cache,
                                                                    u_vertical_too_small,
                                                                    20.0)
    @test_throws DimensionMismatch TrixiAtmo.state2columns!(backend,
                                                            u_vertical_too_small,
                                                            Trixi.wrap_array(ode.u0,
                                                                             semi),
                                                            jacobian_cache, semi)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability JacobianVerticalOneSided" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    # The same reference values as with `JacobianVerticalTwoSided`, since both condensations
    # give the same solution up to round-off errors
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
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
                        dt=20, jacobian=JacobianVerticalOneSided(c = 340))

    # Check that the total mass and the total mass-weighted potential temperature are
    # conserved up to round-off errors
    for v in (1, 5)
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
    @test_throws DimensionMismatch TrixiAtmo.ldiv_interior_forward!(backend,
                                                                    jacobian_cache,
                                                                    u_vertical_too_small,
                                                                    20.0)
    @test_throws DimensionMismatch TrixiAtmo.ldiv_interior_backward!(backend,
                                                                     jacobian_cache,
                                                                     u_vertical_too_small,
                                                                     20.0)

    # Both condensations give the same solution, also with more layers, with a single layer,
    # with another polynomial degree, with `Float32`, on a refined mesh, and for the other
    # equations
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
            # The condensations differ only in the order of the operations, so the
            # solutions agree up to round-off errors.
            for v in eachvariable(semi.equations)
                @test isapprox(view(x1, v, ..), view(x2, v, ..), rtol = 1000 * eps(RealT))
            end
        end
        return nothing
    end
    elixir_dry = joinpath(EXAMPLES_DIR, "global_circulation",
                          "elixir_potential_temperature_baroclinic_instability.jl")
    for (elixir, kwargs) in ((elixir_dry, (; trees_per_cube_face = (2, 4), polydeg = 3)),
                             (elixir_dry, (; trees_per_cube_face = (2, 1))),
                             (elixir_dry,
                              (; trees_per_cube_face = (1, 2),
                               initial_refinement_level = 1)),
                             (elixir_dry,
                              (; trees_per_cube_face = (2, 4), polydeg = 3,
                               real_type = Float32)),
                             (joinpath(EXAMPLES_DIR, "global_circulation",
                                       "elixir_energy_baroclinic_instability.jl"),
                              (; trees_per_cube_face = (2, 4))),
                             (joinpath(EXAMPLES_DIR, "global_circulation",
                                       "elixir_vector_invariant_baroclinic_instability.jl"),
                              (; trees_per_cube_face = (2, 4))),
                             (joinpath(examples_dir(), "euler", "precipitation",
                                       "global_circulation",
                                       "elixir_potential_temperature_kessler_baroclinic_instability.jl"),
                              (; trees_per_cube_face = (2, 4))))
        trixi_include(@__MODULE__, elixir; sol = nothing, kwargs...)
        # Call through `invokelatest` since the source terms of the elixir were just eval'ed
        Base.invokelatest(test_same_solution, semi, ode.u0, first(ode.tspan))
    end
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability refined" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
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
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
    # Two layers of elements per layer of trees
    @test TrixiAtmo.nlayers(mesh) == 2

    # Check that the total mass and the total mass-weighted potential temperature are
    # conserved up to round-off errors, as on the mesh without refinement
    for v in (1, 5)
        integral_initial = Trixi.integrate((u, aux, equations) -> u[v], ode.u0, semi)
        integral_final = Trixi.integrate((u, aux, equations) -> u[v], sol.u[end], semi)
        @test isapprox(integral_final, integral_initial, rtol = 1e-13)
    end

    # The vertical Jacobian requires the same refinement level in all elements. Mark cells
    # for `Trixi.refine!` (> 0) and `Trixi.coarsen!` (< 0) as the AMR callback does.
    function mark_cells!(mesh, lambda)
        iter_volume_c = Trixi.cfunction(Trixi.copy_to_quad_iter_volume, Val(3))
        Trixi.iterate_p4est(mesh.p4est, lambda; iter_volume_c = iter_volume_c)
        return nothing
    end
    function create_cache_jacobian_on(mesh, jacobian)
        semi_ = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver,
                                             source_terms = source_terms_coriolis,
                                             boundary_conditions = boundary_conditions,
                                             aux_field = aux_field)
        u_ode = Trixi.compute_coefficients(first(ode.tspan), semi_)
        return TrixiAtmo.create_cache_jacobian(jacobian, semi_, u_ode)
    end
    # One refined element: the number of elements is not that of a uniform refinement
    ncells_uniform = Trixi.ncells(mesh)
    lambda = zeros(Int, ncells_uniform)
    lambda[1] = 1
    mark_cells!(mesh, lambda)
    Trixi.refine!(mesh)
    @test Trixi.ncells(mesh) == ncells_uniform + 7
    for jacobian_ in (jacobian, JacobianVerticalOneSided(c = 340))
        @test_throws ArgumentError create_cache_jacobian_on(mesh, jacobian_)
    end
    # Additionally one coarsened tree: the number of elements is that of a uniform
    # refinement, but the elements have different levels
    trees = Trixi.unsafe_wrap_sc(Trixi.p8est_tree_t, mesh.p4est.trees)
    offset = trees[2].quadrants_offset
    lambda = zeros(Int, Trixi.ncells(mesh))
    lambda[(offset + 1):(offset + 8)] .= -1
    mark_cells!(mesh, lambda)
    Trixi.coarsen!(mesh)
    @test Trixi.ncells(mesh) == ncells_uniform
    for jacobian_ in (jacobian, JacobianVerticalOneSided(c = 340))
        @test_throws ArgumentError create_cache_jacobian_on(mesh, jacobian_)
    end
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability Souza" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
                        l2=[
                            0.003030220313693854,
                            0.05335666293346016,
                            0.05427229406574965,
                            0.012822475231476501,
                            0.8068192103031516
                        ],
                        linf=[
                            0.019652674426639427,
                            0.8433669261309379,
                            1.17137194041459,
                            0.9095778771181094,
                            4.8231112405632075
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY), trees_per_cube_face=(2, 2),
                        dt=20,
                        volume_flux=(flux_tec, flux_nonconservative_souza_etal))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability FluxTurbo(flux_ec, flux_nonconservative_isothermal)" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability.jl"),
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2), dt = 20)
    u_ode_specialized = copy(sol.u[end])

    # Standard implementation with tuples of conservative and nonconservative fluxes
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability.jl"),
                  volume_flux = (flux_ec, flux_nonconservative_isothermal),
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

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability Artiano" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_baroclinic_instability.jl"),
                        l2=[
                            0.0030269733595988573,
                            0.0524806653891805,
                            0.05340928705922288,
                            0.012749946942035753,
                            0.8068491880533599
                        ],
                        linf=[
                            0.02037252533491385,
                            0.8360193905634581,
                            1.2146162508728153,
                            0.9110979159038155,
                            4.832699312170291
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY), trees_per_cube_face=(2, 2),
                        dt=20,
                        volume_flux=(flux_etec, flux_nonconservative_artiano_etal))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability with combined fluxes" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2))
    u_ode_specialized = copy(sol.u[end])

    # Same combined surface flux, but with the fused combined volume flux instead of the
    # SIMD-vectorized flux differencing volume integral selected by `FluxTurbo`.
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  volume_flux = flux_kennedy_gruber_souza_etal,
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2))
    u_ode_combined = copy(sol.u[end])

    # Standard implementation with tuples of conservative and nonconservative fluxes
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  surface_flux = (FluxLMARS(340), flux_zero),
                  volume_flux = (flux_kennedy_gruber, flux_nonconservative_souza_etal),
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2))
    u_ode = copy(sol.u[end])

    @test u_ode_specialized ≈ u_ode
    @test u_ode_combined ≈ u_ode
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_baroclinic_instability_turbo (Float32)" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                        l2=Float32[0.0030434907,
                                   0.066690765,
                                   0.06750743,
                                   0.028488727,
                                   0.81622857],
                        linf=Float32[0.018927574,
                                     0.7999214,
                                     1.2551441,
                                     1.0855689,
                                     4.8206787],
                        tspan=(0.0, 20.0), trees_per_cube_face=(2, 2),
                        RealT_for_test_tolerances=Float32,
                        real_type=Float32)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
    # The elixir uses the adapted `semi` for the ODE problem and the time span
    @test semi === ode.p
    @test eltype(ode.tspan) == Float32
    @test sol.t[end] isa Float32
    @test eltype(sol.u[end]) == Float32
    @test real(semi.solver) == Float32
    @test real(semi.solver.basis) == Float32
    @test real(semi.solver.mortar) == Float32
    @test typeof(semi.equations.c_p) == Float32
    # TODO: `mesh` is currently not `adapt`ed correctly
    @test real(semi.mesh) == Float64
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_held_suarez" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_held_suarez.jl"),
                        l2=[
                            0.0031433402527420522,
                            0.00013536587447942196,
                            0.00013536587437556246,
                            0.00015149211045683043,
                            0.7578322879391005
                        ],
                        linf=[
                            0.023356676497849893,
                            0.00134394267048436,
                            0.0013439426698080832,
                            0.0005286910440922876,
                            4.886076573747346
                        ],
                        tspan=(0.0, 0.01 * SECONDS_PER_DAY),
                        trees_per_cube_face=(2, 2),
                        dt=20)
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_vortex_shedding" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_vortex_shedding.jl"),
                        l2=[
                            0.0002472935642850582,
                            0.03785590289317188,
                            0.03700136566137954,
                            0.04850406780962191,
                            0.061753021566208564
                        ],
                        linf=[
                            0.015926827077433536,
                            1.0391087511584747,
                            0.22352684784582166,
                            0.6295104556231944,
                            3.296719606724537
                        ],
                        rtol=1e-9,
                        tspan=(0.0, 0.0001 * SECONDS_PER_DAY),
                        trees_per_cube_face=(2, 2))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end

@testitem "Euler potential temperature 3D: elixir_potential_temperature_vortex_shedding with Sleve" setup=[
    Setup,
    EulerPotentialTemperature3D
] tags=[:euler_potential_temperature_3d] begin
    @test_trixi_include(joinpath(EXAMPLES_DIR, "global_circulation",
                                 "elixir_potential_temperature_vortex_shedding.jl"),
                        l2=[
                            0.0002470772223049815,
                            0.03783688802270748,
                            0.036995358587850885,
                            0.048502497577383535,
                            0.061664159862410355
                        ],
                        linf=[
                            0.015925450471889757,
                            1.0369967194025114,
                            0.2301554045667693,
                            0.6324693656096603,
                            3.296487472137926
                        ],
                        rtol=1e-9,
                        tspan=(0.0, 0.0001 * SECONDS_PER_DAY),
                        trees_per_cube_face=(2, 2), adapt_vertical_grid=Sleve(0.7, 0.8))
    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
end
