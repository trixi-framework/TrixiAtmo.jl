# Constructs cache variables including auxiliary variables for covariant equations and DGMultiMeshes
function Trixi.create_cache_hyperbolic(mesh::DGMultiMesh{NDIMS},
                                       equations::AbstractCovariantEquations,
                                       dg::Trixi.DGMultiWeakForm,
                                       RealT, metric_terms, auxiliary_field,
                                       uEltype) where {NDIMS}
    if auxiliary_field != nothing &&
       equations isa CovariantShallowWaterEquations2D{<:Any, DivergenceForm}
        error("
            Currently, bottom topography in the shallow water equations is implemented as a
            nonconservative flux term. The weak-form solver in Trixi only handles conservative fluxes,
            so please use the flux-differencing solver instead.
        ")
    end
    rd = dg.basis
    md = mesh.md

    # volume quadrature weights, volume interpolation matrix, mass matrix, differentiation matrices
    @unpack wq, Vq, M, Drst = rd

    # ∫f(u) * dv/dx_i = ∑_j (Vq*Drst[i])'*diagm(wq)*(rstxyzJ[i,j].*f(Vq*u))
    weak_differentiation_matrices = map(D -> -M \ ((Vq * D)' * Diagonal(wq)), Drst)

    nvars = nvariables(equations)
    naux = n_aux_node_vars(equations)

    aux_values = Trixi.allocate_nested_array(uEltype, naux, size(md.x), dg)
    aux_quad_values = Trixi.allocate_nested_array(uEltype, naux, size(md.xq), dg)
    aux_face_values = Trixi.allocate_nested_array(uEltype, naux, size(md.xf), dg)
    auxiliary_container = (; aux_values, aux_quad_values, aux_face_values)

    if typeof(rd.approximation_type) <:
       Union{SBP, Trixi.AbstractNonperiodicDerivativeOperator}
        lift_scalings = rd.wf ./ rd.wq[rd.Fmask] # lift scalings for diag-norm SBP operators
    else
        lift_scalings = nothing
    end

    init_auxiliary_node_variables!(aux_values, mesh, equations, dg, metric_terms,
                                   auxiliary_field)

    # Interpolate auxiliary variables to quadrature and face points
    Trixi.apply_to_each_field(Trixi.mul_by!(rd.Vq), aux_quad_values, aux_values)
    Trixi.apply_to_each_field(Trixi.mul_by!(rd.Vf), aux_face_values, aux_values)

    # interpolate J to quadrature points for weight-adjusted DG (WADG)
    invJ = inv.(area_element.(aux_quad_values, equations))

    solution_container = Trixi.init_dgmulti_solution_container(mesh, equations, dg,
                                                               uEltype)

    cache = (; md, weak_differentiation_matrices, lift_scalings, invJ,
             solution_container, auxiliary_container)
    return cache
end

include("containers_manifold_covariant.jl")
include("dg_manifold_covariant.jl")
include("flux_differencing_covariant.jl")
