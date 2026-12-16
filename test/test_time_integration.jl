@testsnippet TimeIntegration begin
    EXAMPLES_DIR = joinpath(examples_dir(), "euler", "dry_air")
end

@testitem "Time integration: SSPRW32 without Jacobian equals SimpleSSPRK33" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    # With `jacobian = nothing`, i.e., a zero Jacobian, the Rosenbrock-W method reduces to
    # its explicit part, the SSPRK(3,3) method of Shu and Osher, which is also available as
    # `Trixi.SimpleSSPRK33`. The right-hand side of the elixir does not depend on the time,
    # so both time integrators yield the same solution up to round-off errors.
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 10.0), trees_per_cube_face = (2, 2), sol = nothing)

    # Explicit time step restricted by the vertical acoustic waves
    sol_rosenbrock = Trixi.solve(ode, SSPRW32(); dt = 0.5, callback = callbacks)
    sol_ssprk33 = Trixi.solve(ode, Trixi.SimpleSSPRK33(); dt = 0.5,
                              callback = callbacks)

    @test sol_rosenbrock.t[end] == 10.0
    # Compare the variables separately, since they differ by orders of magnitude and the
    # largest ones would dominate a comparison of the vectors
    u_rosenbrock = Trixi.wrap_array(sol_rosenbrock.u[end], semi)
    u_ssprk33 = Trixi.wrap_array(sol_ssprk33.u[end], semi)
    u_initial = Trixi.wrap_array(ode.u0, semi)
    for v in eachvariable(equations)
        @test view(u_rosenbrock, v, ..) ≈ view(u_ssprk33, v, ..)
    end
    # The solution changed, i.e., the stages were actually computed
    @test !(view(u_rosenbrock, 2, ..) ≈ view(u_initial, 2, ..))

    # Ensure that we do not have excessive memory allocations
    # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside the
    # timer section "main loop", so the first call outside of it creates new timer
    # sections, which allocates.
    TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol_rosenbrock.u[end]), sol_rosenbrock.u[end],
                                    semi, sol_rosenbrock.t[end])
    @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol_rosenbrock, 100)
end

@testitem "Time integration: SSPRW32 with time stops" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    # `SaveSolutionCallback(dt = 0.75)` adds time stops, which shorten the time steps of
    # `dt = 0.5` such that the solution is saved at the multiples of `0.75`. As for the
    # `Trixi.SimpleSSPRK33`, the Rosenbrock-W method without Jacobian must respect them;
    # otherwise, both methods use different time steps and their solutions differ.
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 3.0), trees_per_cube_face = (2, 2), sol = nothing)

    save_solution = SaveSolutionCallback(dt = 0.75, save_initial_solution = false,
                                         save_final_solution = false)
    sol_rosenbrock = Trixi.solve(ode, SSPRW32(); dt = 0.5,
                                 callback = CallbackSet(save_solution))
    sol_ssprk33 = Trixi.solve(ode, Trixi.SimpleSSPRK33(); dt = 0.5,
                              callback = CallbackSet(save_solution))

    @test sol_rosenbrock.t[end] == 3.0
    u_rosenbrock = Trixi.wrap_array(sol_rosenbrock.u[end], semi)
    u_ssprk33 = Trixi.wrap_array(sol_ssprk33.u[end], semi)
    for v in eachvariable(equations)
        @test view(u_rosenbrock, v, ..) ≈ view(u_ssprk33, v, ..)
    end
end

@testitem "Time integration: last time step in Float32" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    # At `t = 1e5` in `Float32`, a relative tolerance with respect to the time (as of
    # `isapprox`) is about 35, which would stretch the first time step of `dt = 0.5` to the
    # whole time span of 2 and violate the stability limit of the explicit (parts of the)
    # methods. The last time step must only be stretched by a small fraction of `dt`.
    t_start = 1.0e5
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (t_start, t_start + 2.0), trees_per_cube_face = (2, 2),
                  real_type = Float32, sol = nothing)
    @test eltype(ode.u0) == Float32

    for alg in (SSPRW32(), ARS343())
        integrator = Trixi.init(ode, alg; dt = 0.5)
        Trixi.solve!(integrator)
        @test integrator.iter == 4
        @test integrator.t == last(ode.tspan)
        @test all(isfinite, integrator.u)
    end
end

@testitem "Time integration: SSPRW32 resize!" setup=[Setup, TimeIntegration] tags=[:time_integration] begin
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 1.0), trees_per_cube_face = (2, 2), sol = nothing)

    # Resizing the integrator, e.g., for AMR, resizes all vectors of the same length as `u`
    integrator = Trixi.init(ode, SSPRW32(); dt = 0.5)
    new_size = length(ode.u0) + 6
    resize!(integrator, new_size)
    @test length(integrator.u) == length(integrator.du) == length(integrator.u_tmp) ==
          new_size
    @test all(stage -> length(stage) == new_size && iszero(stage), integrator.stages)
end

@testitem "Time integration: SSPRW32 with tspan = (0.0, 0.0)" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    # A vanishing time span is convenient to get a `sol` object with minimal costs. The
    # stages divide by `dt` and must be skipped, such that the solution does not change.
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 0.0), trees_per_cube_face = (2, 2), sol = nothing)

    # As for the time integrators of Trixi.jl, the `SaveSolutionCallback` with `dt` does
    # not support a vanishing time span
    sol = Trixi.solve(ode, SSPRW32(); dt = 0.5,
                      callback = CallbackSet(summary_callback, analysis_callback,
                                             alive_callback))
    @test sol.t[end] == 0.0
    @test sol.u[end] == ode.u0
end

@testitem "Time integration: convergence of Rosenbrock-W methods" setup=[Setup] tags=[:time_integration] begin
    # Linear test problem `y' = lambda y` with the exact solution `exp(lambda t)`. Without
    # Jacobian, the Rosenbrock-W methods reduce to their explicit parts, i.e., `SSPRW32` to
    # the third-order SSPRK(3,3) method and `ROS2` to a second-order method.
    lambda = -2.0
    rhs!(du, u, p, t) = (du .= lambda .* u; nothing)
    ode = TrixiAtmo.ODEProblem(rhs!, [1.0], (0.0, 1.0))

    for (alg, order_expected) in ((SSPRW32(), 3), (ROS2(), 2))
        errors = map((0.05, 0.025, 0.0125)) do dt
            sol = Trixi.solve(ode, alg; dt = dt)
            return abs(sol.u[end][1] - exp(lambda))
        end
        orders = log2.(errors[1:(end - 1)] ./ errors[2:end])
        @test all(order -> isapprox(order, order_expected, atol = 0.1), orders)
    end
end

@testitem "Time integration: linear IMEX methods without Jacobian" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    # With `jacobian = nothing`, i.e., a zero Jacobian, the linear IMEX methods reduce to
    # their explicit parts
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 10.0), trees_per_cube_face = (2, 2), sol = nothing)

    for alg in (ARK2(), ARS232(), ARS343())
        # Explicit time step restricted by the vertical acoustic waves
        sol = Trixi.solve(ode, alg; dt = 0.5, callback = callbacks)

        @test sol.t[end] == 10.0
        u = Trixi.wrap_array(sol.u[end], semi)
        u_initial = Trixi.wrap_array(ode.u0, semi)
        @test all(isfinite, u)
        # The solution changed, i.e., the stages were actually computed
        @test !(view(u, 2, ..) ≈ view(u_initial, 2, ..))

        # Ensure that we do not have excessive memory allocations
        # (e.g., from type instabilities). `Trixi.solve!` calls the right-hand side inside
        # the timer section "main loop", so the first call outside of it creates new timer
        # sections, which allocates.
        TrixiAtmo.Trixi.rhs_hyperbolic!(similar(sol.u[end]), sol.u[end], semi, sol.t[end])
        @test_allocations(TrixiAtmo.Trixi.rhs_hyperbolic!, semi, sol, 100)
    end
end

@testitem "Time integration: linear IMEX resize!" setup=[Setup, TimeIntegration] tags=[:time_integration] begin
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 1.0), trees_per_cube_face = (2, 2), sol = nothing)

    # Resizing the integrator, e.g., for AMR, resizes all vectors of the same length as `u`
    integrator = Trixi.init(ode, ARK2(); dt = 0.5)
    new_size = length(ode.u0) + 6
    resize!(integrator, new_size)
    @test length(integrator.u) == length(integrator.du) == length(integrator.u_tmp) ==
          new_size
    # The first stage value is the solution itself
    @test integrator.stages[1] === integrator.u
    @test all(stage -> length(stage) == new_size && iszero(stage),
              Base.tail(integrator.stages))
    @test all(stage -> length(stage) == new_size && iszero(stage),
              integrator.rhs_stages)
end

@testitem "Time integration: linear IMEX with tspan = (0.0, 0.0)" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    # A vanishing time span is convenient to get a `sol` object with minimal costs. The
    # stages divide by `dt` and must be skipped, such that the solution does not change.
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability_turbo.jl"),
                  tspan = (0.0, 0.0), trees_per_cube_face = (2, 2), sol = nothing)

    sol = Trixi.solve(ode, ARS232(); dt = 0.5,
                      callback = CallbackSet(summary_callback, analysis_callback,
                                             alive_callback))
    @test sol.t[end] == 0.0
    @test sol.u[end] == ode.u0
end

@testitem "Time integration: convergence of linear IMEX methods" setup=[Setup] tags=[:time_integration] begin
    # Linear test problem `y' = lambda y` with the exact solution `exp(lambda t)`. Without
    # Jacobian, the linear IMEX methods reduce to their explicit parts. The stability
    # polynomial of the explicit parts of `ARK2` and `ARS232` is the one of the third-order
    # SSPRK(3,3) method. The explicit part of `ARS343` is a third-order method whose
    # stability polynomial is fourth-order accurate, so it converges with fourth order
    # for this linear problem.
    lambda = -2.0
    rhs!(du, u, p, t) = (du .= lambda .* u; nothing)
    ode = TrixiAtmo.ODEProblem(rhs!, [1.0], (0.0, 1.0))

    for (alg, order_expected) in ((ARK2(), 3), (ARS232(), 3), (ARS343(), 4))
        errors = map((0.05, 0.025, 0.0125)) do dt
            sol = Trixi.solve(ode, alg; dt = dt)
            return abs(sol.u[end][1] - exp(lambda))
        end
        orders = log2.(errors[1:(end - 1)] ./ errors[2:end])
        @test all(order -> isapprox(order, order_expected, atol = 0.1), orders)
    end
end

@testitem "Time integration: convergence of SSPRW32 with JacobianVerticalTwoSided" setup=[
    Setup,
    TimeIntegration
] tags=[:time_integration] begin
    using LinearAlgebra: norm
    # With a Jacobian, `SSPRW32` is a second-order Rosenbrock-W method. Since there is no
    # exact solution, the order is estimated from the differences of the solutions with
    # successively halved time steps, which are small enough to be in the asymptotic regime.
    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR, "global_circulation",
                           "elixir_potential_temperature_baroclinic_instability.jl"),
                  tspan = (0.0, 100.0), trees_per_cube_face = (2, 2), sol = nothing)
    solutions = map((2.5, 1.25, 0.625, 0.3125)) do dt
        sol = Trixi.solve(ode, SSPRW32(); dt = dt, jacobian = jacobian)
        return sol.u[end]
    end
    # Preserve original memory since it will be `unsafe_wrap`ped and might
    # thus otherwise be garbage collected
    GC.@preserve solutions begin
        u = map(u_ode -> Trixi.wrap_array(u_ode, semi), solutions)
        # Compare the variables separately, since they have very different magnitudes.
        for v in eachvariable(equations)
            differences = [norm(view(u[i], v, ..) - view(u[i + 1], v, ..), Inf)
                           for i in 1:3]
            orders = log2.(differences[1:(end - 1)] ./ differences[2:end])
            @test all(order -> isapprox(order, 2, atol = 0.1), orders)
        end
    end
end
