# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Vertical layout of the degrees of freedom and metric terms of vertical Jacobians on
# a `P4estMeshCubedSphereTopography`, computed once on the CPU

# The number of layers of elements of a `P4estMeshCubedSphereTopography` is the number of
# layers of trees, stored in the registry of the mesh (see
# `src/meshes/p4est_cubed_sphere_topography.jl`), times the number of layers of elements
# per tree. For parallel meshes, the columns must be kept together on one rank.
function nlayers(mesh::Trixi.P4estMesh{3})
    key = UInt64(Trixi.P4est.PointerWrappers.pointer(mesh.p4est))
    if !haskey(MeshContextRegistry.REGISTRY, key)
        throw(ArgumentError("the vertical Jacobians require a " *
                            "`P4estMeshCubedSphereTopography`"))
    end
    ctx = MeshContextRegistry.REGISTRY[key]::ColumnPartitionContext
    if mesh isa Trixi.P4estMeshParallel{3} && !ctx.keep_columns_together
        throw(ArgumentError("the vertical Jacobians require " *
                            "`keep_columns_together = true` for parallel meshes"))
    end
    return Int(ctx.num_layers_per_column) * 2^refinement_level(mesh)
end

# Level of the refinement of all trees, which must be the same, since the layers of the
# columns are conforming
function refinement_level(mesh::Trixi.P4estMesh{3})
    ncells = Trixi.ncellsglobal(mesh)
    level = 0
    while Trixi.ntrees(mesh) * 8^level < ncells
        level += 1
    end
    if Trixi.ntrees(mesh) * 8^level != ncells
        throw(ArgumentError("the vertical Jacobians require a uniformly refined mesh"))
    end
    return level
end

# Column and layer of every element, used to copy data between Trixi.jl's layout and the
# columns. The indices are specific to the ordering of the trees of the
# `P4estMeshCubedSphereTopography` (see `calc_tree_node_coordinates!` in
# `src/meshes/p4est_cubed_sphere_topography.jl`), where the trees of a column are
# consecutive, with the lowest layer first, and the third coordinate of the quadrants
# points upwards; other meshes are rejected by `nlayers`, and the ordering is checked by
# `check_vertical_ordering`. The columns are numbered in the order of their first element.
function compute_element_index_maps(nlayers_, mesh, solver, cache)
    level = refinement_level(mesh)
    nlayers_per_tree = 2^level
    ntree_layers = nlayers_ ÷ nlayers_per_tree
    quadrant_length = 1 << (Trixi.P4EST_MAXLEVEL - level)
    horizontal_index_of_element = zeros(Int, nelements(solver, cache))
    vertical_index_of_element = zeros(Int, nelements(solver, cache))
    column_of_position = Dict{NTuple{3, Int}, Int}()

    trees = Trixi.unsafe_wrap_sc(Trixi.p8est_tree_t, mesh.p4est.trees)
    for tree in eachindex(trees)
        offset = trees[tree].quadrants_offset
        quadrants = Trixi.unsafe_wrap_sc(Trixi.p8est_quadrant_t, trees[tree].quadrants)
        tree_column, tree_layer = divrem(tree - 1, ntree_layers)
        for i in eachindex(quadrants)
            element = offset + i
            quadrant = quadrants[i]
            if quadrant.level != level
                throw(ArgumentError("the vertical Jacobians require a uniformly " *
                                    "refined mesh"))
            end
            position = (tree_column, quadrant.x ÷ quadrant_length,
                        quadrant.y ÷ quadrant_length)
            horizontal_index_of_element[element] = get!(column_of_position, position,
                                                        length(column_of_position) + 1)
            vertical_index_of_element[element] = (tree_layer * nlayers_per_tree +
                                                  quadrant.z ÷ quadrant_length + 1)
        end
    end
    return horizontal_index_of_element, vertical_index_of_element
end

# Index of the column of the nodes `(i, j, k)` of `element` (for all `k`), i.e., the first
# index of the arrays laid out `[column, ...]`
Base.@propagate_inbounds function column_index(horizontal_index_of_element, nnodes_,
                                               i, j, element)
    return (horizontal_index_of_element[element] - 1) * nnodes_ * nnodes_ +
           (j - 1) * nnodes_ + i
end

# Check the assumptions of the layout of the columns on the geometry of the mesh: every
# column has one element in each layer, the third reference coordinate points outwards
# (`Ja^3 . x > 0`), and the last nodes (`k = nnodes`) of every element except the top ones
# coincide with the first nodes (`k = 1`) of the element in the next layer of its column
function check_vertical_ordering(nlayers_, semi, horizontal_index_of_element,
                                 vertical_index_of_element)
    (; solver, equations, cache) = semi
    nnodes_ = nnodes(solver)
    nelements_ = nelements(solver, cache)
    if nelements_ % nlayers_ != 0
        throw(ArgumentError("the number of elements $nelements_ is not a multiple of " *
                            "the number of layers $nlayers_"))
    end
    element_of_column_and_layer = zeros(Int, nelements_ ÷ nlayers_, nlayers_)
    for element in eachelement(solver, cache)
        column = horizontal_index_of_element[element]
        layer = vertical_index_of_element[element]
        if !(column in axes(element_of_column_and_layer, 1)) ||
           element_of_column_and_layer[column, layer] != 0
            throw(ArgumentError("the columns of elements must be complete, i.e., " *
                                "kept together on one rank for parallel meshes"))
        end
        element_of_column_and_layer[column, layer] = element
    end
    node_coordinates = Adapt.adapt(Array, cache.elements.node_coordinates)
    contravariant_vectors = Adapt.adapt(Array, cache.elements.contravariant_vectors)
    RealT = eltype(node_coordinates)
    tolerance = sqrt(eps(RealT))
    for element in eachelement(solver, cache)
        for k in eachnode(solver), j in eachnode(solver), i in eachnode(solver)
            Ja3 = get_contravariant_vector(3, contravariant_vectors, i, j, k, element)
            x = get_node_coords(node_coordinates, equations, solver, i, j, k, element)
            if !(dot(Ja3, x) > 0)
                throw(ArgumentError("the third reference coordinate of element " *
                                    "$element must point outwards"))
            end
        end
        # The top element of a column has no element above it in the same column
        layer = vertical_index_of_element[element]
        layer == nlayers_ && continue
        element_above = element_of_column_and_layer[horizontal_index_of_element[element],
                                                    layer + 1]
        for j in eachnode(solver), i in eachnode(solver)
            x_top = get_node_coords(node_coordinates, equations, solver, i, j, nnodes_,
                                    element)
            x_bottom = get_node_coords(node_coordinates, equations, solver, i, j, 1,
                                       element_above)
            if !isapprox(x_top, x_bottom; rtol = tolerance)
                throw(ArgumentError("the elements $element and $element_above are not " *
                                    "consecutive layers of a column"))
            end
        end
    end
    return nothing
end

# Vertical direction and norm of every node: `vertical_direction_and_norm[1:3, ...]` holds
# the unit contravariant direction `nu = Ja^3 / n` of the third reference coordinate,
# oriented outwards, and `vertical_direction_and_norm[4, ...]` the norm `n = |Ja^3|` of the
# diagonal similarity transformation `N` of the copies in `jacobian_3d_gpu.jl`
function compute_vertical_direction_and_norm(semi)
    (; solver, cache) = semi
    node_coordinates = Adapt.adapt(Array, semi.cache.elements.node_coordinates)
    contravariant_vectors = Adapt.adapt(Array,
                                        semi.cache.elements.contravariant_vectors)
    vertical_direction_and_norm = zeros(eltype(node_coordinates), 4,
                                        size(node_coordinates)[2:end]...)
    for element in eachelement(solver, cache)
        for k in eachnode(solver), j in eachnode(solver), i in eachnode(solver)
            Ja3 = get_contravariant_vector(3, contravariant_vectors, i, j, k, element)
            norm_Ja3 = norm(Ja3)
            # `Ja3` points outwards, see `check_vertical_ordering`
            vertical_direction_and_norm[1:3, i, j, k, element] .= Ja3 / norm_Ja3
            vertical_direction_and_norm[4, i, j, k, element] = norm_Ja3
        end
    end
    return vertical_direction_and_norm
end

# Metric factor `n / J` of the vertical operator of every node, with the norm
# `n = |Ja^3|` of the contravariant vector of the third reference coordinate and the
# Jacobian `J`, laid out `[column, node, layer]`
function compute_metric_factor(ncolumns, nlayers_, semi, horizontal_index_of_element,
                               vertical_index_of_element)
    (; solver, cache) = semi
    nnodes_ = nnodes(solver)
    contravariant_vectors = Adapt.adapt(Array,
                                        semi.cache.elements.contravariant_vectors)
    inverse_jacobian = Adapt.adapt(Array, semi.cache.elements.inverse_jacobian)
    metric_factor = zeros(eltype(inverse_jacobian), ncolumns, nnodes_,
                          nlayers_)
    for element in eachelement(solver, cache), k in eachnode(solver),
        j in eachnode(solver), i in eachnode(solver)

        Ja3 = get_contravariant_vector(3, contravariant_vectors, i, j, k, element)
        column = column_index(horizontal_index_of_element, nnodes_, i, j, element)
        layer = vertical_index_of_element[element]
        metric_factor[column, k, layer] = norm(Ja3) *
                                          inverse_jacobian[i, j, k, element]
    end
    return metric_factor
end

# Consistent pointwise gravity `g * (nu . r_hat)`, the projection of the gravitational
# acceleration on the unit contravariant direction `nu` of the third reference coordinate
# (see `compute_vertical_direction_and_norm`).
function compute_gravity(ncolumns, nlayers_, semi, horizontal_index_of_element,
                         vertical_index_of_element)
    (; solver, equations, cache) = semi
    nnodes_ = nnodes(solver)
    node_coordinates = Adapt.adapt(Array, semi.cache.elements.node_coordinates)
    contravariant_vectors = Adapt.adapt(Array,
                                        semi.cache.elements.contravariant_vectors)
    gravity = zeros(eltype(node_coordinates), ncolumns, nnodes_, nlayers_)
    for element in eachelement(solver, cache)
        for k in eachnode(solver), j in eachnode(solver), i in eachnode(solver)
            Ja3 = get_contravariant_vector(3, contravariant_vectors, i, j, k, element)
            x = get_node_coords(node_coordinates, equations, solver, i, j, k, element)
            # `nu . r_hat` is positive since `Ja3` points outwards, see
            # `check_vertical_ordering`
            projection = dot(Ja3, x) / (norm(Ja3) * norm(x))
            column = column_index(horizontal_index_of_element, nnodes_, i, j, element)
            layer = vertical_index_of_element[element]
            gravity[column, k, layer] = equations.g * projection
        end
    end
    return gravity
end
end # @muladd
