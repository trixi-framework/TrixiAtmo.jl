# By default, Julia/LLVM does not use fused multiply-add operations (FMAs).
# Since these FMAs can increase the performance of many numerical algorithms,
# we need to opt-in explicitly.
# See https://ranocha.de/blog/Optimizing_EC_Trixi for further details.
@muladd begin
#! format: noindent

# Vertical layout of the degrees of freedom and metric terms of vertical Jacobians on
# a two-dimensional `P4estMesh`, whose second reference coordinate is the vertical one,
# computed once on the CPU

# Column and layer of every tree (`column_of_tree[tree]` and `layer_of_tree[tree]` for the
# trees `1, ..., ntrees`) and the number of layers of trees of a two-dimensional `P4estMesh`.
# The columns of trees start at the trees whose bottom face, i.e., the face in the negative
# direction of the second reference coordinate, is at the boundary and follow the
# connectivity of p4est through the top faces up to a tree whose top face is at the
# boundary. The connectivity contains all trees on every MPI rank, so the result is the
# same on all ranks.
function compute_tree_columns_and_layers(mesh::Trixi.P4estMesh{2})
    connectivity = mesh.p4est.connectivity
    ntrees = Trixi.ntrees(mesh)
    # p4est numbers the trees and faces from zero, with the bottom face `2` and the top face
    # `3`, connects a face at the boundary to itself, and adds `4 * orientation` to the
    # face of the neighbor if the faces are connected with a rotation
    face_bottom, face_top = 2, 3
    function neighbor(tree, face)
        index = 4 * tree + face + 1
        return Int(connectivity.tree_to_tree[index]),
               Int(connectivity.tree_to_face[index])
    end
    column_of_tree = zeros(Int, ntrees)
    layer_of_tree = zeros(Int, ntrees)
    ncolumns = 0
    ntree_layers = 0
    for tree_bottom in 0:(ntrees - 1)
        neighbor(tree_bottom, face_bottom) == (tree_bottom, face_bottom) || continue
        ncolumns += 1
        tree = tree_bottom
        layer = 1
        while true
            if column_of_tree[tree + 1] != 0
                throw(ArgumentError("the tree $(tree + 1) is in more than one column of " *
                                    "trees"))
            end
            column_of_tree[tree + 1] = ncolumns
            layer_of_tree[tree + 1] = layer
            tree_above, face_above = neighbor(tree, face_top)
            (tree_above, face_above) == (tree, face_top) && break
            if face_above != face_bottom
                throw(ArgumentError("the top face of the tree $(tree + 1) must be " *
                                    "connected to the bottom face of the tree above " *
                                    "without rotation"))
            end
            tree = tree_above
            layer += 1
        end
        if ncolumns == 1
            ntree_layers = layer
        elseif layer != ntree_layers
            throw(ArgumentError("all columns of trees must have the same number of " *
                                "layers"))
        end
    end
    if ncolumns == 0 || any(iszero, column_of_tree)
        throw(ArgumentError("the vertical Jacobians require columns of trees from a " *
                            "boundary at the bottom to a boundary at the top in the " *
                            "direction of the second reference coordinate"))
    end
    return column_of_tree, layer_of_tree, ntree_layers
end

# The number of layers of elements of a two-dimensional `P4estMesh` is the number of layers
# of trees times the number of layers of elements per tree
function nlayers(mesh::Trixi.P4estMesh{2})
    if mesh isa Trixi.P4estMeshParallel{2}
        throw(ArgumentError("the vertical Jacobians do not support parallel " *
                            "two-dimensional meshes"))
    end
    _, _, ntree_layers = compute_tree_columns_and_layers(mesh)
    return ntree_layers * 2^refinement_level(mesh)
end

# Column and layer of every element, used to copy data between Trixi.jl's layout and the
# columns, from the column and layer of its tree (see `compute_tree_columns_and_layers`)
# and the coordinates of its quadrant in the tree, whose second coordinate points upwards.
# The columns are numbered in the order of their first element on the MPI rank.
function compute_element_index_maps(nlayers_, mesh::Trixi.P4estMesh{2}, solver, cache)
    level = refinement_level(mesh)
    nlayers_per_tree = 2^level
    column_of_tree, layer_of_tree, _ = compute_tree_columns_and_layers(mesh)
    quadrant_length = 1 << (Trixi.P4EST_MAXLEVEL - level)
    horizontal_index_of_element = zeros(Int, nelements(solver, cache))
    vertical_index_of_element = zeros(Int, nelements(solver, cache))
    column_of_position = Dict{NTuple{2, Int}, Int}()

    # The trees of p4est are all trees of the mesh, without quadrants on other MPI ranks
    trees = Trixi.unsafe_wrap_sc(Trixi.p4est_tree_t, mesh.p4est.trees)
    for tree in eachindex(trees)
        offset = trees[tree].quadrants_offset
        quadrants = Trixi.unsafe_wrap_sc(Trixi.p4est_quadrant_t, trees[tree].quadrants)
        for i in eachindex(quadrants)
            element = offset + i
            quadrant = quadrants[i]
            if quadrant.level != level
                throw(ArgumentError("the vertical Jacobians require a uniformly " *
                                    "refined mesh"))
            end
            position = (column_of_tree[tree], quadrant.x ÷ quadrant_length)
            horizontal_index_of_element[element] = get!(column_of_position, position,
                                                        length(column_of_position) + 1)
            vertical_index_of_element[element] = ((layer_of_tree[tree] - 1) *
                                                  nlayers_per_tree +
                                                  quadrant.y ÷ quadrant_length + 1)
        end
    end
    return horizontal_index_of_element, vertical_index_of_element
end

# Index of the column of the nodes `(i, j)` of `element` (for all `j`), i.e., the first
# index of the arrays laid out `[column, ...]`
Base.@propagate_inbounds function column_index(horizontal_index_of_element, nnodes_,
                                               i, element)
    return (horizontal_index_of_element[element] - 1) * nnodes_ + i
end

# Check the assumptions of the layout of the columns on the geometry of the mesh: every
# column has one element in each layer, the second reference coordinate points upwards
# (`Ja^2 . y_hat > 0`), and the last nodes (`j = nnodes`) of every element except the top
# ones coincide with the first nodes (`j = 1`) of the element in the next layer of its
# column
function check_vertical_ordering(nlayers_,
                                 semi::SemidiscretizationHyperbolic{<:Trixi.P4estMesh{2}},
                                 horizontal_index_of_element, vertical_index_of_element)
    (; solver, equations, cache) = semi
    nnodes_ = nnodes(solver)
    element_of_column_and_layer = compute_element_of_column_and_layer(nlayers_, solver,
                                                                      cache,
                                                                      horizontal_index_of_element,
                                                                      vertical_index_of_element)
    node_coordinates = Adapt.adapt(Array, cache.elements.node_coordinates)
    contravariant_vectors = Adapt.adapt(Array, cache.elements.contravariant_vectors)
    RealT = eltype(node_coordinates)
    tolerance = sqrt(eps(RealT))
    for element in eachelement(solver, cache)
        for j in eachnode(solver), i in eachnode(solver)
            Ja2 = get_contravariant_vector(2, contravariant_vectors, i, j, element)
            if !(Ja2[2] > 0)
                throw(ArgumentError("the second reference coordinate of element " *
                                    "$element must point upwards"))
            end
        end
        # The top element of a column has no element above it in the same column
        column = horizontal_index_of_element[element]
        layer = vertical_index_of_element[element]
        layer == nlayers_ && continue
        element_above = element_of_column_and_layer[column, layer + 1]
        for i in eachnode(solver)
            x_top = get_node_coords(node_coordinates, equations, solver, i, nnodes_,
                                    element)
            x_bottom = get_node_coords(node_coordinates, equations, solver, i, 1,
                                       element_above)
            if !isapprox(x_top, x_bottom; rtol = tolerance)
                throw(ArgumentError("the elements $element and $element_above are not " *
                                    "consecutive layers of a column"))
            end
        end
    end
    return nothing
end

# Vertical direction and norm of every node: `vertical_direction_and_norm[1:2, ...]` holds
# the unit contravariant direction `nu = Ja^2 / n` of the second reference coordinate,
# oriented upwards, and `vertical_direction_and_norm[3, ...]` the norm `n = |Ja^2|` of the
# diagonal similarity transformation `N` of the copies in `jacobian_gpu.jl`
function compute_vertical_direction_and_norm(semi::SemidiscretizationHyperbolic{<:Trixi.P4estMesh{2}})
    (; solver, cache) = semi
    contravariant_vectors = Adapt.adapt(Array, cache.elements.contravariant_vectors)
    vertical_direction_and_norm = zeros(eltype(contravariant_vectors), 3,
                                        size(contravariant_vectors)[3:end]...)
    for element in eachelement(solver, cache)
        for j in eachnode(solver), i in eachnode(solver)
            Ja2 = get_contravariant_vector(2, contravariant_vectors, i, j, element)
            norm_Ja2 = norm(Ja2)
            # `Ja2` points upwards, see `check_vertical_ordering`
            vertical_direction_and_norm[1:2, i, j, element] .= Ja2 / norm_Ja2
            vertical_direction_and_norm[3, i, j, element] = norm_Ja2
        end
    end
    return vertical_direction_and_norm
end

# Metric factor `n / J` of the vertical operator of every node, with the norm
# `n = |Ja^2|` of the contravariant vector of the second reference coordinate and the
# Jacobian `J`, laid out `[column, node, layer]`
function compute_metric_factor(ncolumns, nlayers_,
                               semi::SemidiscretizationHyperbolic{<:Trixi.P4estMesh{2}},
                               horizontal_index_of_element, vertical_index_of_element)
    (; solver, cache) = semi
    nnodes_ = nnodes(solver)
    contravariant_vectors = Adapt.adapt(Array, cache.elements.contravariant_vectors)
    inverse_jacobian = Adapt.adapt(Array, cache.elements.inverse_jacobian)
    metric_factor = zeros(eltype(inverse_jacobian), ncolumns, nnodes_, nlayers_)
    for element in eachelement(solver, cache), j in eachnode(solver),
        i in eachnode(solver)

        Ja2 = get_contravariant_vector(2, contravariant_vectors, i, j, element)
        column = column_index(horizontal_index_of_element, nnodes_, i, element)
        layer = vertical_index_of_element[element]
        metric_factor[column, j, layer] = norm(Ja2) * inverse_jacobian[i, j, element]
    end
    return metric_factor
end

# Consistent pointwise gravity `g * (nu . y_hat)`, the projection of the gravitational
# acceleration on the unit contravariant direction `nu` of the second reference coordinate
# (see `compute_vertical_direction_and_norm`)
function compute_gravity(ncolumns, nlayers_,
                         semi::SemidiscretizationHyperbolic{<:Trixi.P4estMesh{2}},
                         horizontal_index_of_element, vertical_index_of_element)
    (; solver, equations, cache) = semi
    nnodes_ = nnodes(solver)
    contravariant_vectors = Adapt.adapt(Array, cache.elements.contravariant_vectors)
    gravity = zeros(eltype(contravariant_vectors), ncolumns, nnodes_, nlayers_)
    for element in eachelement(solver, cache), j in eachnode(solver),
        i in eachnode(solver)

        Ja2 = get_contravariant_vector(2, contravariant_vectors, i, j, element)
        column = column_index(horizontal_index_of_element, nnodes_, i, element)
        layer = vertical_index_of_element[element]
        # `nu . y_hat` is positive, see `check_vertical_ordering`
        gravity[column, j, layer] = equations.g * Ja2[2] / norm(Ja2)
    end
    return gravity
end
end # @muladd
