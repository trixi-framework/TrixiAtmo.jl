@muladd begin
#! format: noindent

function Trixi.create_cache_hyperbolic(mesh::DGMultiMesh,
                                       equations::AbstractCovariantEquations,
                                       dg::Trixi.DGMultiFluxDiffSBP,
                                       RealT, metric_terms, auxiliary_field,
                                       uEltype)
    rd = dg.basis
    md = mesh.md

    # for use with flux differencing schemes
    Qrst_skew = Trixi.compute_flux_differencing_SBP_matrices(dg)

    lift_scalings = rd.wf ./ rd.wq[rd.Fmask] # lift scalings for diag-norm SBP operators

    nvars = nvariables(equations)
    naux = n_aux_node_vars(equations)
    # Use an array of SVectors (chunks of `nvars` are contiguous in memory) to speed up flux differencing
    du_local_threaded = [zeros(SVector{nvars, uEltype}, rd.Nq)
                         for _ in 1:Threads.maxthreadid()]

    solution_container = Trixi.init_dgmulti_solution_container(mesh, equations,
                                                               dg,
                                                               uEltype)

    aux_values = Trixi.allocate_nested_array(uEltype, naux, size(md.x), dg)
    aux_quad_values = Trixi.allocate_nested_array(uEltype, naux, size(md.xq), dg)
    aux_face_values = Trixi.allocate_nested_array(uEltype, naux, size(md.xf), dg)
    # use StructArray for better memory access in flux differencing
    aux_values, aux_quad_values, aux_face_values = StructArray.((aux_values,
                                                                 aux_quad_values,
                                                                 aux_face_values))
    auxiliary_container = (; aux_values, aux_quad_values, aux_face_values)

    init_auxiliary_node_variables!(aux_values, mesh, equations, dg, metric_terms,
                                   auxiliary_field)
    aux_quad_values .= aux_values
    Trixi.apply_to_each_field(Trixi.mul_by!(rd.Vf), aux_face_values, aux_values)

    invJ = inv.(area_element.(aux_quad_values, equations))

    return (; md, Qrst_skew,
            invJ = invJ, lift_scalings, inv_wq = inv.(rd.wq),
            solution_container, auxiliary_container,
            du_local_threaded,)
end

# Both nodal fluxes use the same direction. The traversal applies the skew sign.
@inline function flux_covariant_volume_pair(u_i, u_j, aux_i, aux_j, direction,
                                            ::False, ::False, volume_flux, equations)
    forward_flux = volume_flux(u_i, u_j, aux_i, aux_j, direction, equations)
    return forward_flux, forward_flux
end

@inline function flux_covariant_volume_pair(u_i, u_j, aux_i, aux_j, direction,
                                            ::True, ::False, volume_flux, equations)
    flux_conservative, flux_nonconservative = volume_flux
    conservative = flux_conservative(u_i, u_j, aux_i, aux_j, direction, equations)
    nonconservative_ij = flux_nonconservative(u_i, u_j, aux_i, aux_j, direction,
                                              equations)
    nonconservative_ji = flux_nonconservative(u_j, u_i, aux_j, aux_i, direction,
                                              equations)

    return (conservative + 0.5f0 * nonconservative_ij,
            conservative + 0.5f0 * nonconservative_ji)
end

@inline function flux_covariant_volume_pair(u_i, u_j, aux_i, aux_j, direction,
                                            ::True, ::True, volume_flux, equations)
    return volume_flux(u_i, u_j, aux_i, aux_j, direction, equations)
end

@inline function Trixi.local_flux_differencing!(du_local, u_local, aux_local,
                                                element_index,
                                                nonconservative_terms::True,
                                                volume_flux,
                                                has_sparse_operators::False,
                                                mesh,
                                                equations::AbstractCovariantEquations{NDIMS},
                                                dg, cache) where {NDIMS}
    Qrst_skew = cache.Qrst_skew
    nodes = axes(first(Qrst_skew), 1)
    combined = Trixi.combine_conservative_and_nonconservative_fluxes(volume_flux,
                                                                     equations)
    @inbounds for i in nodes
        u_i, aux_i = u_local[i], aux_local[i]
        for j in (i + 1):last(nodes)
            # The dense cache stores half the skew difference.
            direction = SVector(ntuple(d -> 2 * Qrst_skew[d][i, j], Val(NDIMS)))
            flux_i, flux_j = flux_covariant_volume_pair(u_i, u_local[j], aux_i,
                                                        aux_local[j], direction,
                                                        nonconservative_terms, combined,
                                                        volume_flux, equations)
            du_local[i] += flux_i
            du_local[j] -= flux_j
        end
    end
    return nothing
end

@inline function Trixi.volume_integral_kernel!(du, u, element, mesh::DGMultiMesh,
                                               have_nonconservative_terms,
                                               equations::AbstractCovariantEquations,
                                               volume_integral::VolumeIntegralFluxDifferencing,
                                               dg::Trixi.DGMultiFluxDiffSBP, cache,
                                               alpha = true)
    @unpack du_local_threaded, inv_wq = cache
    (; aux_values) = cache.auxiliary_container

    du_local = du_local_threaded[Threads.threadid()]
    fill!(du_local, zero(eltype(du_local)))
    u_local = view(u, :, element)
    aux_local = view(aux_values, :, element)

    Trixi.local_flux_differencing!(du_local, u_local, aux_local, element,
                                   have_nonconservative_terms,
                                   volume_integral.volume_flux,
                                   Trixi.has_sparse_operators(dg),
                                   mesh, equations, dg, cache)

    for i in Trixi.each_quad_node(mesh, dg, cache)
        du[i, element] = du[i, element] + alpha * du_local[i] * inv_wq[i]
    end

    return nothing
end

# Specialize since `u_values` isn't computed for DGMultiFluxDiffSBP solvers.
function Trixi.calc_sources!(du, u, t, source_terms,
                             mesh, equations::AbstractCovariantEquations,
                             dg::Trixi.DGMultiFluxDiffSBP, cache)
    md = mesh.md
    (; aux_values) = cache.auxiliary_container

    Trixi.@threaded for e in Trixi.eachelement(mesh, dg, cache)
        for i in Trixi.each_quad_node(mesh, dg, cache)
            du[i, e] += source_terms(u[i, e], SVector(getindex.(md.xyzq, i, e)), t,
                                     aux_values[i, e], equations)
        end
    end
end
end # @muladd
