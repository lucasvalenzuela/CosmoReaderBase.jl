"""
    abstract type AbstractMergerTree{S} end

Abstract type representing the merger tree of a simulation `S<:AbstractCosmoSimulation`.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractMergerTree`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref).
"""
abstract type AbstractMergerTree{S} end

Base.broadcastable(tree::AbstractMergerTree) = Ref(tree)

"""
    abstract type AbstractSimulationMergerTreeNode <: MergerTreeInterface.AbstractMergerTreeNode end

Abstract type representing a halo in the merger tree of a simulation.

The nodes implement the interface of
[`MergerTreeInterface.AbstractMergerTreeNode`](@extref), which provides the functions that traverse the
merger tree, such as [`first_progenitor`](@extref MergerTreeInterface.first_progenitor) and
[`first_progenitors`](@extref MergerTreeInterface.first_progenitors).

This type is not exported; it is accessible as `CosmoReaderBase.AbstractSimulationMergerTreeNode`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref).
"""
abstract type AbstractSimulationMergerTreeNode <: MergerTreeInterface.AbstractMergerTreeNode end

"""
    get_tree(halo::AbstractHalo) -> AbstractMergerTree

Returns the merger tree of the simulation the halo belongs to.

See [`get_tree(::AbstractCosmoSimulation)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> halo = Halo(get_snapshot(sim, 2), 1);

julia> get_tree(halo) == get_tree(sim)
true
```
"""
get_tree(h::AbstractHalo; kwargs...) = get_tree(h |> get_snapshot |> get_simulation; kwargs...)

"""
    get_tree(halonode::AbstractSimulationMergerTreeNode)

Returns the merger tree of the merger tree halo node.

By default returns `halonode.tree`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> get_tree(node) == get_tree(sim)
true
```
"""
get_tree(h::AbstractSimulationMergerTreeNode) = h.tree

"""
    get_simulation(tree::AbstractMergerTree)

Returns the simulation to which the merger tree belongs.

By default returns `tree.simulation`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> tree = get_tree(sim);

julia> get_simulation(tree) == sim
true
```
"""
get_simulation(tree::AbstractMergerTree) = tree.simulation

"""
    get_snapshot(halonode::AbstractSimulationMergerTreeNode)

Returns the snapshot of the merger tree halo node.

By default returns the snapshot of the simulation of the merger tree with the ID
[`get_snapshotid(halonode)`](@ref get_snapshotid(::AbstractSimulationMergerTreeNode)). Readers whose nodes hold
their snapshots can implement this method to return them.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> node = get_tree_node(Subhalo(snapshot, 1));

julia> get_snapshot(node) == snapshot
true
```
"""
function get_snapshot(h::AbstractSimulationMergerTreeNode)
    snapshotid = get_snapshotid(h)
    return get_snapshot(get_simulation(get_tree(h)), snapshotid)
end

"""
    get_snapshotid(halonode::AbstractSimulationMergerTreeNode)

Returns the ID of the snapshot of the merger tree halo node.

Merger tree nodes implement this method. The snapshot of the node is constructed from its ID, and the traversal
functions that find nodes at a snapshot ID or redshift, such as [`first_progenitor_at`](@ref), compare the snapshot
IDs of the nodes. Since snapshot IDs increase with time, the progenitors of a node have lower snapshot IDs than the
node, and its descendants higher ones.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> get_snapshotid(node)
2
```
"""
get_snapshotid(::AbstractSimulationMergerTreeNode)

"""
    has_prop(halonode::AbstractSimulationMergerTreeNode, prop) -> Bool

Returns `true` if the halo node has the passed property.

Also see [`read_prop`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> has_prop(node, :msub), has_prop(node, :rvir)
(true, false)
```
"""
has_prop(::AbstractSimulationMergerTreeNode, prop)

"""
    read_prop(halonode::AbstractSimulationMergerTreeNode, prop; units=:physical, unitful=false)

Returns the property of the halo node.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> node = get_tree_node(Subhalo(snapshot, 1));

julia> read_prop(node, :msub)
4.0

julia> read_prop(node, :msub; unitful=true)
4.0 M⊙
```
"""
function read_prop(
    halonode::AbstractSimulationMergerTreeNode,
    prop;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    val = read_prop_simunits(halonode, prop)
    return convert_halonode_prop(val, prop, get_tree(halonode), get_snapshotid(halonode); units, unitful)
end

"""
    CosmoReaderBase.read_prop_simunits(halonode::AbstractSimulationMergerTreeNode, prop)

Returns the halo property in simulation units.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> CosmoReaderBase.read_prop_simunits(node, :msub)
2.0
```
"""
read_prop_simunits(::AbstractSimulationMergerTreeNode, prop)

function convert_halonode_prop end

"""
    CosmoReaderBase.convert_halonode_prop(val, prop, tree::AbstractMergerTree, snapshotid; units::Symbol, unitful::Bool)

Returns the property or properties of nodes of the merger tree at the snapshot with the ID `snapshotid` converted from
simulation units to the specified units.

For the allowed values of `units` and `unitful`, see [`read_prop`](@ref). The passed value can be the value of a
node, a number or a vector for a vector property, or the values of several nodes at the snapshot, a vector or a
matrix with one column per node for a vector property.

Readers implement this method for their merger trees. It converts the properties of the nodes, e.g., in
[`read_prop`](@ref), and those of the columns of a
[`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree) read from the tree. The conversion multiplies
the values by a factor, a number that depends on the snapshot, and adds the unit with `unitful=true`. To find this
factor, the method is also called with the value `1` for any property, also for vector properties.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> cosmology(sim).h, redshift(get_snapshot(sim, 2))
(0.5, 1.0)

julia> CosmoReaderBase.convert_halonode_prop(2.0, :msub, get_tree(sim), 2; units=:physical, unitful=true)
4.0 M⊙
```
"""
convert_halonode_prop(_, _, ::AbstractMergerTree, _)

"""
    get_halo(halonode::AbstractSimulationMergerTreeNode) -> Halo

Returns the halo object corresponding to the halo node from the merger tree.

By default returns the halo of the corresponding subhalo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> get_halo(node)
Halo 1 at z = 1.0 in Box
```
"""
get_halo(h::AbstractSimulationMergerTreeNode) = get_halo(get_subhalo(h))

function get_subhalo end

"""
    get_subhalo(::AbstractSimulationMergerTreeNode) -> Subhalo

Returns the subhalo object corresponding to the halo node from the merger tree.

By default returns the subhalo that the values
[`get_tree_subhalo_identifiers(halonode)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers) identify, with
[`get_subhalo(tree, snapshot, tree_subhalo_identifiers)`](@ref get_subhalo(::AbstractMergerTree, ::AbstractSnapshot, ::NamedTuple)).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> get_subhalo(node)
Subhalo 1 at z = 1.0 in Box
```
"""
get_subhalo(h::AbstractSimulationMergerTreeNode) =
    get_subhalo(get_tree(h), get_snapshot(h), get_tree_subhalo_identifiers(h))

"""
    get_tree_node(halo::AbstractHalo; kwargs...) -> AbstractSimulationMergerTreeNode

Returns the merger tree node corresponding to the halo object.

The keyword arguments are passed on to [`get_tree`](@ref).
For a `Halo`, see [`get_tree_node(::AbstractMergerTree, ::Halo)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_snapshot(sim, 2), 1);

julia> node = get_tree_node(subhalo);

julia> get_subhalo(node) == subhalo
true
```
"""
get_tree_node(h::AbstractHalo; kwargs...) = get_tree_node(get_tree(h; kwargs...), h)

"""
    get_tree_node(tree::AbstractMergerTree, subhalo::Subhalo) -> AbstractSimulationMergerTreeNode

Returns the node of the merger tree that corresponds to the subhalo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> tree = get_tree(sim);

julia> node = get_tree_node(tree, Subhalo(get_snapshot(sim, 2), 2));

julia> get_subhalo(node)
Subhalo 2 at z = 1.0 in Box
```
"""
get_tree_node(::AbstractMergerTree, ::Subhalo)

"""
    get_tree_node(tree::AbstractMergerTree, halo::Halo) -> AbstractSimulationMergerTreeNode

Returns the node of the merger tree that corresponds to the main subhalo of the halo.

Merger trees of halos instead of subhalos can implement this method.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> tree = get_tree(sim);

julia> node = get_tree_node(tree, Halo(get_snapshot(sim, 2), 1));

julia> get_subhalo(node)
Subhalo 1 at z = 1.0 in Box
```
"""
function get_tree_node(tree::AbstractMergerTree, h::Halo)
    s = get_main_subhalo(h)
    isnothing(s) &&
        throw(ArgumentError("halo $(get_id(h)) has no subhalos and so no node in the merger tree"))
    return get_tree_node(tree, s)
end

"""
    has_tree_node(halo::AbstractHalo; kwargs...) -> Bool
    has_tree_node(tree::AbstractMergerTree, halo::AbstractHalo) -> Bool

Returns whether the subhalo or halo has a node in the merger tree, so that [`get_tree_node`](@ref) returns it.

The keyword arguments are passed on to [`get_tree`](@ref). The node of a halo is that of its main subhalo, so a halo
without subhalos has none. A simulation without a merger tree throws an error; see [`has_tree`](@ref).

Packages implement the method for their merger tree type and a `Subhalo`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalos = [Subhalo(get_snapshot(sim, 2), id) for id in (1, 2)];

julia> nodes = [get_tree_node(subhalo) for subhalo in subhalos if has_tree_node(subhalo)];

julia> length(nodes)
2
```
"""
has_tree_node(h::AbstractHalo; kwargs...) = has_tree_node(get_tree(h; kwargs...), h)

function has_tree_node(tree::AbstractMergerTree, h::Halo)
    s = get_main_subhalo(h)
    return !isnothing(s) && has_tree_node(tree, s)
end

"""
    CosmoReaderBase.tree_subhalo_identifier_columns(tree::AbstractMergerTree) -> Tuple{Vararg{Symbol}}

Returns the names of the values that identify the subhalos of the nodes in the merger tree, which
[`read_tree`](@ref read_tree(::AbstractHalo, ::Any)) reads as columns on request.

The default is `(:subhaloid,)`, the ID of the subhalo. Readers whose merger trees identify subhalos by other
values, e.g., by the number of the file of the subhalo catalog and the index of the subhalo in it, implement
this method together with
[`get_tree_subhalo_identifiers(tree, subhalo)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers) and
[`get_subhalo(tree, snapshot, identifiers)`](@ref get_subhalo(::AbstractMergerTree, ::AbstractSnapshot, ::NamedTuple)).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.tree_subhalo_identifier_columns(get_tree(sim))
(:subhaloid,)
```
"""
tree_subhalo_identifier_columns(::AbstractMergerTree) = (:subhaloid,)

function get_tree_subhalo_identifiers end

"""
    CosmoReaderBase.get_tree_subhalo_identifiers(halonode::AbstractSimulationMergerTreeNode) -> NamedTuple
    CosmoReaderBase.get_tree_subhalo_identifiers(tree::AbstractMergerTree, subhalo::Subhalo) -> NamedTuple

Returns the values that identify the subhalo of the node, or the subhalo, in the merger tree, named as in
[`tree_subhalo_identifier_columns`](@ref CosmoReaderBase.tree_subhalo_identifier_columns).

Merger tree nodes implement the first method, e.g., from their properties, and
[`get_subhalo(halonode)`](@ref get_subhalo) is derived from it. For the second method, the default is the ID of the
subhalo, `(; subhaloid)`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_snapshot(sim, 2), 1);

julia> CosmoReaderBase.get_tree_subhalo_identifiers(get_tree_node(subhalo))
(subhaloid = 1,)

julia> CosmoReaderBase.get_tree_subhalo_identifiers(get_tree(sim), subhalo)
(subhaloid = 1,)
```
"""
get_tree_subhalo_identifiers(::AbstractSimulationMergerTreeNode)
get_tree_subhalo_identifiers(::AbstractMergerTree, subhalo::Subhalo) = (; subhaloid=get_id(subhalo))

"""
    get_subhalo(tree::AbstractMergerTree, snapshot::AbstractSnapshot, tree_subhalo_identifiers::NamedTuple) -> Subhalo

Returns the subhalo of the snapshot that the values `tree_subhalo_identifiers` identify in the merger tree, i.e.,
the subhalo of which they are the
[`get_tree_subhalo_identifiers`](@ref CosmoReaderBase.get_tree_subhalo_identifiers).

The default is the subhalo with the ID `tree_subhalo_identifiers.subhaloid`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> get_subhalo(get_tree(sim), get_snapshot(sim, 2), (; subhaloid=1))
Subhalo 1 at z = 1.0 in Box
```
"""
get_subhalo(::AbstractMergerTree, snapshot::AbstractSnapshot, tree_subhalo_identifiers::NamedTuple) =
    Subhalo(snapshot, tree_subhalo_identifiers.subhaloid)

"""
    read_prop(halonodes::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop; units=:physical, unitful=false)

Returns the property of each of the halo nodes, as a vector for scalar properties and as a matrix with one column
per node for vector properties such as positions. The last axis of the returned array is the axis of `halonodes`.

The values are those of `read_prop(halonode, prop; units, unitful)` for each node, but the values are converted with
[`convert_halonode_props`](@ref CosmoReaderBase.convert_halonode_props), i.e., with one call of
[`convert_halonode_prop`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any)) per snapshot
instead of one per node, and the returned array has a concrete element type. The nodes have to be nodes of the same
merger tree, i.e., their trees have to be identical (`===`), as for the nodes reached from one node through its
relations, and there has to be at least one node. With `units=:sim`, the values are those of
[`read_prop_simunits`](@ref read_prop_simunits(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)), and
neither the snapshots nor their IDs are needed. The return type is not inferred, so loops over the values are
fastest behind a function barrier.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> nodes = collect(first_progenitors_and_self(get_tree_node(Subhalo(get_snapshot(sim, 3), 1))));

julia> read_prop(nodes, :msub)
3-element Vector{Float64}:
 4.0
 4.0
 4.0
```
"""
function read_prop(
    halonodes::AbstractVector{<:AbstractSimulationMergerTreeNode},
    prop;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    _check_nodes(halonodes)
    vals = read_prop_simunits(halonodes, prop)
    axes(vals, ndims(vals)) == axes(halonodes, 1) || throw(
        DimensionMismatch(
            "read_prop_simunits returned values with axes $(axes(vals)) for nodes with axes $(axes(halonodes))",
        ),
    )
    # values in simulation units are not converted, as by convert_halonode_prop
    units === :sim && return vals
    tree = get_tree(first(halonodes))
    return convert_halonode_props(vals, prop, tree, map(get_snapshotid, halonodes); units, unitful)
end

# Throws unless there are nodes and they are nodes of the same merger tree, i.e., their trees are identical (`===`),
# which converts their values.
function _check_nodes(halonodes)
    _check_nonempty(halonodes)
    tree = get_tree(first(halonodes))
    all(h -> get_tree(h) === tree, halonodes) ||
        throw(ArgumentError("the nodes have to be nodes of the same merger tree"))
    return nothing
end

_check_nonempty(halonodes) =
    isempty(halonodes) &&
    throw(ArgumentError("the values of no nodes cannot be read, since their type depends on the nodes"))

"""
    CosmoReaderBase.convert_halonode_props(vals, prop, tree::AbstractMergerTree, snapshotids; units::Symbol, unitful::Bool)

Returns the values `vals` of the property `prop` of nodes of the merger tree, whose snapshots have the IDs
`snapshotids`, converted from simulation units to the specified units with one call of
[`convert_halonode_prop(val, prop, tree, snapshotid)`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any))
for each snapshot. For real numbers, `val` is a value of 1, whose converted value is the factor of all values of the
snapshot. For other types of values, `val` holds the values of the nodes of the snapshot.

`vals` is a vector for a scalar property and a matrix with one column per node for a vector property, whose last
axis is the axis of `snapshotids`. Readers can use this function to convert the columns of the merger trees of
[`read_tree`](@ref read_tree(::AbstractHalo, ::Any)), e.g., when they read the columns from files.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.convert_halonode_props([2.0, 2.0, 2.0], :msub, get_tree(sim), [1, 2, 3]; units=:physical, unitful=false)
3-element Vector{Float64}:
 4.0
 4.0
 4.0
```
"""
function convert_halonode_props(
    vals,
    prop,
    tree::AbstractMergerTree,
    snapshotids;
    units::Symbol,
    unitful::Bool,
)
    axes(vals, ndims(vals)) == axes(snapshotids, 1) || throw(
        DimensionMismatch(
            "the values with axes $(axes(vals)) do not match the snapshot IDs with axes $(axes(snapshotids))",
        ),
    )
    isempty(snapshotids) && throw(
        ArgumentError(
            "the values of no nodes cannot be converted, since their type depends on the snapshots",
        ),
    )
    convert(val, snapshotid) = convert_halonode_prop(val, prop, tree, snapshotid; units, unitful)
    T = eltype(vals)
    T <: Real && isconcretetype(T) || return _convert_by_snapshot(convert, vals, snapshotids)
    firstid, factors = _snapshot_factors(id -> convert(one(T), id), snapshotids)
    return _multiply_by_snapshot(vals, factors, snapshotids, firstid)
end

# The smallest of the snapshot IDs, and the factors `factor(snapshotid)` of the snapshots from this one to the last one.
# The conversions multiply by a factor and add the unit, so the factor of a snapshot is its converted value of 1.
function _snapshot_factors(factor, snapshotids)
    firstid, lastid = extrema(snapshotids)
    present = fill(false, lastid - firstid + 1)
    for id in snapshotids
        present[id - firstid + 1] = true
    end
    inds = findall(present)
    vals = map(i -> factor(firstid + i - 1), inds)
    factors = Vector{mapreduce(typeof, promote_type, vals)}(undef, length(present))
    factors[inds] = vals
    return firstid, factors
end

# The last dimension of `vals` runs over the nodes, as `snapshotids`.
function _multiply_by_snapshot(
    vals::AbstractArray{T},
    factors::AbstractVector{F},
    snapshotids,
    firstid,
) where {T,F}
    out = similar(vals, Base.promote_op(*, T, F))
    inds = CartesianIndices(Base.front(axes(vals)))
    for (i, id) in pairs(snapshotids)
        factor = factors[id - firstid + 1]
        for ind in inds
            out[ind, i] = vals[ind, i] * factor
        end
    end
    return out
end

# The values `vals` converted with `convert(groupvals, snapshotid)` for the values of each snapshot. The last dimension
# of `vals` runs over the nodes, of which there is at least one.
function _convert_by_snapshot(convert, vals, snapshotids)
    d = ndims(vals)
    inds = sortperm(snapshotids)
    groups = Tuple{typeof(view(inds, 1:0)),Any}[]
    lo = firstindex(inds)
    while lo <= lastindex(inds)
        hi = lo
        while hi < lastindex(inds) && snapshotids[inds[hi + 1]] == snapshotids[inds[lo]]
            hi += 1
        end
        group = view(inds, lo:hi)
        groupvals = copy(selectdim(vals, d, group))
        push!(groups, (group, convert(groupvals, snapshotids[inds[lo]])))
        lo = hi + 1
    end
    out = similar(vals, mapreduce(g -> eltype(g[2]), promote_type, groups))
    for (group, converted) in groups
        selectdim(out, d, group) .= converted
    end
    return out
end

"""
    CosmoReaderBase.read_prop_simunits(halonodes::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)

Returns the property of each of the halo nodes in simulation units, as a vector for scalar properties and as a
matrix with one column per node for vector properties. The last axis of the returned array is the axis of
`halonodes`.

By default calls [`read_prop_simunits`](@ref read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Any))
for each node. Readers can implement this method to read the values with a type-stable loop.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> nodes = collect(first_progenitors_and_self(get_tree_node(Subhalo(get_snapshot(sim, 3), 1))));

julia> CosmoReaderBase.read_prop_simunits(nodes, :msub)
3-element Vector{Float64}:
 2.0
 2.0
 2.0
```
"""
function read_prop_simunits(halonodes::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)
    # the values in simulation units are those of the nodes, whatever their trees; read_prop checks the trees
    _check_nonempty(halonodes)
    vals = map(halonode -> read_prop_simunits(halonode, prop), halonodes)
    return eltype(vals) <: AbstractVector ? stack(vals) : vals
end

for func in [
    :first_progenitor,
    :descendant,
    :next_progenitor_sibling,
    :prev_progenitor_sibling,
    :first_progenitor_sibling,
]
    @eval $func(h::Union{Halo,Subhalo}; kwargs...) =
        _halo_of_node(h, $func(get_tree_node(h; kwargs...)::AbstractSimulationMergerTreeNode))
end

"""
    first_progenitor(halo::Union{Halo,Subhalo}; kwargs...) -> Union{typeof(halo),Nothing}

Returns the first or main progenitor of the halo, or `nothing` if it does not exist.

The progenitor is not necessarily from the immediate previous snapshot of the passed halo.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`first_progenitor`](@extref MergerTreeInterface.first_progenitor).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> first_progenitor(Subhalo(snapshot, 1))
Subhalo 1 at z = 2.0 in Box
```
"""
first_progenitor(::Union{Halo,Subhalo})

"""
    descendant(halo::Union{Halo,Subhalo}; kwargs...) -> Union{typeof(halo),Nothing}

Returns the descendant of the halo, or `nothing` if it does not exist.

The descendant is not necessarily from the immediate next snapshot of the passed halo.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`descendant`](@extref MergerTreeInterface.descendant).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> descendant(Subhalo(snapshot, 2))
Subhalo 1 at z = 0.0 in Box
```
"""
descendant(::Union{Halo,Subhalo})

"""
    next_progenitor_sibling(halo::Union{Halo,Subhalo}; kwargs...) -> Union{typeof(halo),Nothing}

Returns the next progenitor sibling of the halo, or `nothing` if it does not exist.

Next progenitor sibling means the next halo that has the same descendant as the passed halo.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`next_progenitor_sibling`](@extref MergerTreeInterface.next_progenitor_sibling).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> next_progenitor_sibling(Subhalo(snapshot, 1))
Subhalo 2 at z = 1.0 in Box
```
"""
next_progenitor_sibling(::Union{Halo,Subhalo})

"""
    prev_progenitor_sibling(halo::Union{Halo,Subhalo}; kwargs...) -> Union{typeof(halo),Nothing}

Returns the previous progenitor sibling of the halo, or `nothing` if it does not exist.

Previous progenitor sibling means the halo before the passed halo among the halos with the same descendant.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`prev_progenitor_sibling`](@extref MergerTreeInterface.prev_progenitor_sibling).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> prev_progenitor_sibling(Subhalo(snapshot, 2))
Subhalo 1 at z = 1.0 in Box
```
"""
prev_progenitor_sibling(::Union{Halo,Subhalo})

"""
    first_progenitor_sibling(halo::Union{Halo,Subhalo}; kwargs...) -> Union{typeof(halo),Nothing}

Returns the first or main progenitor sibling of the halo, or `nothing` if it does not exist.

First progenitor sibling means the first progenitor of the descendant of the passed halo, i.e., the halo that the
passed halo merged into, or the passed halo itself if it is the first progenitor.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`first_progenitor_sibling`](@extref MergerTreeInterface.first_progenitor_sibling).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> first_progenitor_sibling(Subhalo(snapshot, 2))
Subhalo 1 at z = 1.0 in Box

julia> first_progenitor_sibling(Subhalo(snapshot, 1))
Subhalo 1 at z = 1.0 in Box
```
"""
first_progenitor_sibling(::Union{Halo,Subhalo})


# Iterator over the halos or subhalos of the nodes of `nodes`, which iterates over the relation `f` of `halo`, so
# that it is shown as the call `f(halo)`.
struct HaloRelations{F,H<:Union{Halo,Subhalo},I}
    f::F
    halo::H
    nodes::I
end

Base.IteratorSize(::Type{<:HaloRelations}) = Base.SizeUnknown()
Base.IteratorEltype(::Type{<:HaloRelations}) = Base.EltypeUnknown()

function Base.iterate(S::HaloRelations, state...)
    next = iterate(S.nodes, state...)
    isnothing(next) && return nothing
    node, nextstate = next
    return _halo_of_node(S.halo, node), nextstate
end

function Base.show(io::IO, S::HaloRelations)
    print(io, nameof(S.f), "(")
    show(io, S.halo)
    _print_snapshot(io, get_snapshot(S.halo))
    print(io, ")")
    return nothing
end

for func in [
    :first_progenitors,
    :first_progenitors_and_self,
    :descendants,
    :descendants_and_self,
    :direct_progenitors,
    :progenitor_siblings,
]
    @eval $func(h::Union{Halo,Subhalo}; kwargs...) =
        HaloRelations($func, h, $func(get_tree_node(h; kwargs...)::AbstractSimulationMergerTreeNode))
end

"""
    first_progenitors(halo::Union{Halo,Subhalo}; kwargs...)

Returns an iterator over the respective first progenitors of the passed halo back through the snapshots.

Note it is possible that snapshots are skipped from one halo to its progenitor due to halos not always
being identified in all snapshots.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`first_progenitors`](@extref MergerTreeInterface.first_progenitors).

Also see [`first_progenitors_and_self`](@ref first_progenitors_and_self(::Union{Halo,Subhalo})).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> first_progenitors(subhalo)
first_progenitors(Subhalo 1 at z = 0.0 in Box)

julia> [redshift(prog) for prog in first_progenitors(subhalo)]
2-element Vector{Float64}:
 1.0
 2.0
```
"""
first_progenitors(::Union{Halo,Subhalo})

"""
    first_progenitors_and_self(halo::Union{Halo,Subhalo}; kwargs...)

Returns an iterator over the halo and its respective first progenitors of the passed halo back through
the snapshots.

Note it is possible that snapshots are skipped from one halo to its progenitor due to halos not always
being identified in all snapshots.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`first_progenitors_and_self`](@extref MergerTreeInterface.first_progenitors_and_self).

Also see [`first_progenitors`](@ref first_progenitors(::Union{Halo,Subhalo})).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> [redshift(prog) for prog in first_progenitors_and_self(subhalo)]
3-element Vector{Float64}:
 0.0
 1.0
 2.0
```
"""
first_progenitors_and_self(::Union{Halo,Subhalo})

"""
    descendants(halo::Union{Halo,Subhalo}; kwargs...)

Returns an iterator over the respective descendants of the passed halo forward through the snapshots.

Note it is possible that snapshots are skipped from one halo to its descendant due to halos not always
being identified in all snapshots.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`descendants`](@extref MergerTreeInterface.descendants).

Also see [`descendants_and_self`](@ref descendants_and_self(::Union{Halo,Subhalo})).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_first_snapshot(sim), 1);

julia> [redshift(desc) for desc in descendants(subhalo)]
2-element Vector{Float64}:
 1.0
 0.0
```
"""
descendants(::Union{Halo,Subhalo})

"""
    descendants_and_self(halo::Union{Halo,Subhalo}; kwargs...)

Returns an iterator over the halo and its respective descendants forward through
the snapshots.

Note it is possible that snapshots are skipped from one halo to its descendant due to halos not always
being identified in all snapshots.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`descendants_and_self`](@extref MergerTreeInterface.descendants_and_self).

Also see [`descendants`](@ref descendants(::Union{Halo,Subhalo})).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_first_snapshot(sim), 1);

julia> [redshift(desc) for desc in descendants_and_self(subhalo)]
3-element Vector{Float64}:
 2.0
 1.0
 0.0
```
"""
descendants_and_self(::Union{Halo,Subhalo})

"""
    direct_progenitors(halo::Union{Halo,Subhalo}; kwargs...)

Returns an iterator over all direct progenitors of the passed halo starting with the largest.

Note it is possible that not all direct progenitors are from the same snapshot due to halos not always
being identified in all snapshots.
It is also possible that the halos following the first are not ordered by size or mass.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`direct_progenitors`](@extref MergerTreeInterface.direct_progenitors).

Also see [`progenitor_siblings`](@ref progenitor_siblings(::Union{Halo,Subhalo})).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> [prog.id for prog in direct_progenitors(subhalo)]
2-element Vector{Int64}:
 1
 2
```
"""
direct_progenitors(::Union{Halo,Subhalo})

"""
    progenitor_siblings(halo::Union{Halo,Subhalo}; kwargs...)

Returns an iterator over the progenitor siblings that follow the passed halo, i.e., the halos reached by
repeatedly calling [`next_progenitor_sibling`](@ref next_progenitor_sibling(::Union{Halo,Subhalo})).

For the first progenitor of a descendant, these are all smaller halos that merge into the same descendant. For any
other progenitor, the siblings that come before it are not included, and neither is the halo itself.

Note it is possible that not all progenitor siblings are from the same snapshot as the passed halo due to halos
not always being identified in all snapshots.
Depending on the merger tree, these will not necessarily be ordered by size or mass.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)). For merger tree nodes, see
[`progenitor_siblings`](@extref MergerTreeInterface.progenitor_siblings).

Also see [`direct_progenitors`](@ref direct_progenitors(::Union{Halo,Subhalo})).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_snapshot(sim, 2), 1);

julia> [sibling.id for sibling in progenitor_siblings(subhalo)]
1-element Vector{Int64}:
 2
```
"""
progenitor_siblings(::Union{Halo,Subhalo})

"""
    main_branch(halo::Union{Halo,Subhalo}; kwargs...) -> Vector

Returns a vector of the first progenitors of the passed halo, the halo, and its descendants, from the earliest to the
latest in time.

The halos are those of the nodes returned by [`main_branch`](@extref MergerTreeInterface.main_branch) for the node
of the halo. Its default implementation is not lazy, unlike
[`first_progenitors`](@ref first_progenitors(::Union{Halo,Subhalo})) and
[`descendants`](@ref descendants(::Union{Halo,Subhalo})): it traverses the whole branch of the merger tree when it is
called and returns a `Vector`. Readers can specialize `main_branch` for their merger tree nodes, e.g., if the tree
stores the branches, which this method then uses.

If the halo merges into a halo that it is not the first progenitor of, the descendants are those of that halo.

The keyword arguments are passed on to [`get_tree`](@ref get_tree(::AbstractHalo)).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_snapshot(sim, 2), 1);

julia> [redshift(halo) for halo in main_branch(subhalo)]
3-element Vector{Float64}:
 2.0
 1.0
 0.0
```
"""
function main_branch(h::Union{Halo,Subhalo}; kwargs...)
    node = get_tree_node(h; kwargs...)::AbstractSimulationMergerTreeNode
    return [_halo_of_node(h, n) for n in main_branch(node)]
end


# Returns the node of `start` and `nodes` whose scale factor is closest to the one at redshift `z`, or `nothing` if
# `start` is already beyond `z`, i.e. `z` lies in the other direction of the tree. The iteration stops after the
# first node beyond `z`, as determined by `isbeyond(z_node, z)`.
function _closest_to_redshift(start, nodes, z::Real, isbeyond)
    current = prev = start
    current_z = prev_z = redshift(get_snapshot(start))
    isbeyond(current_z, z) && return nothing

    for node in nodes
        node_z = redshift(get_snapshot(node))
        prev, current = current, node
        prev_z, current_z = current_z, node_z
        isbeyond(node_z, z) && break
    end

    a = scale_factor(z)
    current_a = scale_factor(current_z)
    prev_a = scale_factor(prev_z)

    return abs(current_a - a) < abs(prev_a - a) ? current : prev
end

# Returns the node in `nodes` at the snapshot with the given id, or `nothing`. The snapshot of the ID is constructed
# once, since `get_snapshot` throws for IDs of snapshots that the simulation does not have, and the nodes are
# compared by their snapshot IDs. Since the snapshot IDs increase with time, the search stops at the first node
# whose ID is beyond the given one, as determined by `isbeyond(nodeid, id)`.
function _node_at(halonode::AbstractSimulationMergerTreeNode, nodes, snapshotid, isbeyond)
    id = get_snapshotid(get_snapshot(get_simulation(get_tree(halonode)), snapshotid))
    for node in nodes
        nodeid = get_snapshotid(node)
        nodeid == id && return node
        isbeyond(nodeid, id) && return nothing
    end
    return nothing
end

_halo_of_node(::Halo, node) = isnothing(node) ? nothing : get_halo(node)
_halo_of_node(::Subhalo, node) = isnothing(node) ? nothing : get_subhalo(node)

"""
    first_progenitor_at(halo::AbstractHalo, z::Real; kwargs...)
    first_progenitor_at(halonode::AbstractSimulationMergerTreeNode, z::Real)

Returns the first progenitor whose scale factor is closest to the one at redshift `z`, which can be the passed
halo itself, or `nothing` if `z` is lower than the redshift of the halo.

The keyword arguments are passed on to [`get_tree`](@ref).
See [`first_progenitors`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> first_progenitor_at(subhalo, 1.2)
Subhalo 1 at z = 1.0 in Box
```
"""
first_progenitor_at(halonode::AbstractSimulationMergerTreeNode, z::Real) =
    _closest_to_redshift(halonode, first_progenitors(halonode), z, >)
first_progenitor_at(halo::AbstractHalo, z::Real; kwargs...) =
    _halo_of_node(halo, first_progenitor_at(get_tree_node(halo; kwargs...), z))

"""
    first_progenitor_at(halo::AbstractHalo; snapshotid, kwargs...)
    first_progenitor_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...)
    first_progenitor_at(halonode::AbstractSimulationMergerTreeNode; snapshotid)
    first_progenitor_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot)

Returns the first progenitor at the snapshot `snapshot` or of the snapshot ID `snapshotid`, which can be the passed
halo itself, or `nothing` if there is no progenitor at the snapshot.

The keyword arguments are passed on to [`get_tree`](@ref).
See [`first_progenitors`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> first_progenitor_at(subhalo; snapshotid=1)
Subhalo 1 at z = 2.0 in Box
```
"""
first_progenitor_at(halonode::AbstractSimulationMergerTreeNode; snapshotid) =
    _node_at(halonode, first_progenitors_and_self(halonode), snapshotid, <)
first_progenitor_at(halo::AbstractHalo; snapshotid, kwargs...) =
    _halo_of_node(halo, first_progenitor_at(get_tree_node(halo; kwargs...); snapshotid))
first_progenitor_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot) =
    first_progenitor_at(halonode; snapshotid=get_snapshotid(snapshot))
first_progenitor_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...) =
    first_progenitor_at(halo; snapshotid=get_snapshotid(snapshot), kwargs...)


"""
    descendant_at(halo::AbstractHalo, z::Real; kwargs...)
    descendant_at(halonode::AbstractSimulationMergerTreeNode, z::Real)

Returns the descendant whose scale factor is closest to the one at redshift `z`, which can be the passed halo
itself, or `nothing` if `z` is higher than the redshift of the halo.

The keyword arguments are passed on to [`get_tree`](@ref).
See [`descendants`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_first_snapshot(sim), 1);

julia> descendant_at(subhalo, 0.1)
Subhalo 1 at z = 0.0 in Box
```
"""
descendant_at(halonode::AbstractSimulationMergerTreeNode, z::Real) =
    _closest_to_redshift(halonode, descendants(halonode), z, <)
descendant_at(halo::AbstractHalo, z::Real; kwargs...) =
    _halo_of_node(halo, descendant_at(get_tree_node(halo; kwargs...), z))

"""
    descendant_at(halo::AbstractHalo; snapshotid, kwargs...)
    descendant_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...)
    descendant_at(halonode::AbstractSimulationMergerTreeNode; snapshotid)
    descendant_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot)

Returns the descendant at the snapshot `snapshot` or of the snapshot ID `snapshotid`, which can be the passed halo
itself, or `nothing` if there is no descendant at the snapshot.

The keyword arguments are passed on to [`get_tree`](@ref).
See [`descendants`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_first_snapshot(sim), 1);

julia> descendant_at(subhalo, get_snapshot(sim, 2))
Subhalo 1 at z = 1.0 in Box
```
"""
descendant_at(halonode::AbstractSimulationMergerTreeNode; snapshotid) =
    _node_at(halonode, descendants_and_self(halonode), snapshotid, >)
descendant_at(halo::AbstractHalo; snapshotid, kwargs...) =
    _halo_of_node(halo, descendant_at(get_tree_node(halo; kwargs...); snapshotid))
descendant_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot) =
    descendant_at(halonode; snapshotid=get_snapshotid(snapshot))
descendant_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...) =
    descendant_at(halo; snapshotid=get_snapshotid(snapshot), kwargs...)

"""
    struct SimulationMergerTreeNode{T<:AbstractMergerTree,N<:MergerTreeInterface.AbstractMergerTreeNode} <: AbstractSimulationMergerTreeNode
        tree::T
        node::N
    end

Node of the merger tree `tree` of a simulation that wraps the node `node` of another implementation of
[MergerTreeInterface](https://github.com/lucasvalenzuela/MergerTreeInterface.jl), e.g., of a package that reads
the files of a merger tree.

The relations of the node, such as [`first_progenitor`](@extref MergerTreeInterface.first_progenitor) and
[`first_halo_in_fof`](@extref MergerTreeInterface.first_halo_in_fof), are those of `node`, wrapped with the same
`tree`. They require the relations of `node` to return nodes of its own type. Two nodes are equal if their trees
are identical (`===`) and their wrapped nodes are equal (`==`).

The iterators over related nodes, such as [`first_progenitors`](@extref MergerTreeInterface.first_progenitors),
and the collections of [`main_branch`](@extref MergerTreeInterface.main_branch) and `nodes_in_tree` are also
those of `node`, so that the methods of a reader for its own nodes are used, e.g., a main branch read from a
stored pointer. The iterators wrap each node when it is iterated. If a collection is a vector of nodes of the type
of `node`, the returned vector has its axes and wraps each node when it is accessed, without traversing the tree;
other collections are collected into a vector of wrapped nodes.

The properties of `node` are also properties of the node itself, e.g., `halonode.snapnum` for `halonode.node.snapnum`,
except for properties named `tree` or `node`, which are the fields of the node. With a literal name, the access is
inferred as precisely as for `node`.

This type is not exported; it is accessible as `CosmoReaderBase.SimulationMergerTreeNode`. The methods that a
reader implements for it are listed in [Implementing a Reader](@ref).
"""
struct SimulationMergerTreeNode{T<:AbstractMergerTree,N<:MergerTreeInterface.AbstractMergerTreeNode} <:
       AbstractSimulationMergerTreeNode
    tree::T
    node::N
end

@inline Base.getproperty(h::SimulationMergerTreeNode, prop::Symbol) =
    prop === :tree ? getfield(h, :tree) :
    prop === :node ? getfield(h, :node) : getproperty(getfield(h, :node), prop)
# The properties of the wrapped node that the fields of the node hide are left out.
Base.propertynames(h::SimulationMergerTreeNode) =
    (:tree, :node, Iterators.filter(∉((:tree, :node)), propertynames(getfield(h, :node)))...)

_wrap(::SimulationMergerTreeNode, ::Nothing) = nothing
_wrap(h::SimulationMergerTreeNode{T,N}, node::N) where {T,N} = SimulationMergerTreeNode{T,N}(h.tree, node)

for func in [
    :first_progenitor,
    :descendant,
    :next_progenitor_sibling,
    :first_progenitor_sibling,
    :prev_progenitor_sibling,
    :first_halo_in_fof,
    :next_halo_in_fof,
    :prev_halo_in_fof,
]
    @eval $func(h::SimulationMergerTreeNode) = _wrap(h, $func(h.node))
end

# The nodes of a vector of wrapped nodes, which are wrapped with the same tree when they are accessed.
struct WrappedNodes{T,N,V<:AbstractVector{N}} <: AbstractVector{SimulationMergerTreeNode{T,N}}
    tree::T
    nodes::V
end

Base.IndexStyle(::Type{<:WrappedNodes{T,N,V}}) where {T,N,V} = IndexStyle(V)
Base.size(nodes::WrappedNodes) = size(nodes.nodes)
Base.axes(nodes::WrappedNodes) = axes(nodes.nodes)
Base.getindex(nodes::WrappedNodes{T,N}, i::Int) where {T,N} =
    SimulationMergerTreeNode{T,N}(nodes.tree, nodes.nodes[i])

_wrap_nodes(h::SimulationMergerTreeNode{T,N}, nodes::AbstractVector{N}) where {T,N} =
    WrappedNodes{T,N,typeof(nodes)}(h.tree, nodes)
_wrap_nodes(h::SimulationMergerTreeNode{T,N}, nodes) where {T,N} =
    SimulationMergerTreeNode{T,N}[SimulationMergerTreeNode{T,N}(h.tree, node) for node in nodes]

nodes_in_tree(h::SimulationMergerTreeNode) = _wrap_nodes(h, nodes_in_tree(h.node))
main_branch(h::SimulationMergerTreeNode) = _wrap_nodes(h, main_branch(h.node))

# The nodes of an iterator over wrapped nodes, which are wrapped with the same tree when they are iterated.
struct WrappedIterator{T,N,I}
    tree::T
    nodes::I
end

Base.IteratorSize(::Type{<:WrappedIterator{T,N,I}}) where {T,N,I} = Base.IteratorSize(I)
Base.eltype(::Type{<:WrappedIterator{T,N}}) where {T,N} = SimulationMergerTreeNode{T,N}
Base.length(nodes::WrappedIterator) = length(nodes.nodes)
Base.size(nodes::WrappedIterator) = size(nodes.nodes)
Base.axes(nodes::WrappedIterator) = axes(nodes.nodes)

function Base.iterate(nodes::WrappedIterator{T,N}, state...) where {T,N}
    next = iterate(nodes.nodes, state...)
    isnothing(next) && return nothing
    return SimulationMergerTreeNode{T,N}(nodes.tree, first(next)), last(next)
end

Base.show(io::IO, nodes::WrappedIterator) = show(io, nodes.nodes)

for func in [
    :first_progenitors,
    :first_progenitors_and_self,
    :descendants,
    :descendants_and_self,
    :direct_progenitors,
    :progenitor_siblings,
    :halos_in_fof,
]
    @eval $func(h::SimulationMergerTreeNode{T,N}) where {T,N} =
        (nodes=($func(h.node)); WrappedIterator{T,N,typeof(nodes)}(h.tree, nodes))
end

Base.:(==)(a::SimulationMergerTreeNode, b::SimulationMergerTreeNode) = a.tree === b.tree && a.node == b.node
# Equal nodes have equal wrapped nodes, so the hash leaves out the tree, which would be hashed as a whole.
Base.hash(h::SimulationMergerTreeNode, u::UInt) = hash(h.node, u ⊻ _SIMULATION_MERGER_TREE_NODE_SEED)
const _SIMULATION_MERGER_TREE_NODE_SEED = 0x5c1f6ab3e4d29870 % UInt

function Base.show(io::IO, h::SimulationMergerTreeNode)
    print(io, "SimulationMergerTreeNode(")
    show(io, h.node)
    print(io, ")")
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", h::SimulationMergerTreeNode)
    print(io, "Merger tree node")
    _print_snapshot(io, get_snapshot(h))
    return nothing
end

# The relations that every merger tree has.
const _DEFAULT_RELATIONS = (:first_progenitor, :descendant, :next_progenitor_sibling)

"""
    read_tree(halo::AbstractHalo, props; relations, ids=false, units=:physical, unitful=false, kwargs...)
    read_tree(tree::AbstractMergerTree, halo::AbstractHalo, props; relations, ids=false, units=:physical, unitful=false)

Returns a [`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree) of the nodes in the merger tree of
the halo, with the columns of the relations `relations` and of the properties `props` of the nodes. The node of the
halo in the returned tree is [`get_tree_node(columntree, halo)`](@ref get_tree_node(::AbstractMergerTree, ::Subhalo)).

The merger tree is [`get_tree(halo; kwargs...)`](@ref get_tree(::AbstractHalo)) with the further keyword
arguments, or `tree`. Both methods check the arguments and read the columns with
[`read_tree(tree, halo, relations, propnames, idnames; units, unitful)`](@ref read_tree(::AbstractMergerTree, ::AbstractHalo, ::Tuple, ::Tuple, ::Tuple)),
which readers can implement for their tree types.

The relation columns hold the indices of the related nodes in the returned tree, or 0 if there is none.
`relations` is a tuple of the names of the relation functions `:first_progenitor`, `:descendant`,
`:next_progenitor_sibling`, `:first_halo_in_fof`, and `:next_halo_in_fof`; the default are the first three,
which every merger tree has.

`props` is a collection of distinct property names. The property columns hold the values of the property for the
nodes in the units given by `units` and `unitful`: a vector for scalar properties, and a vector of `SVector`s, one
per node, for vector properties such as positions. The properties of the nodes of the returned tree, e.g.,
`node.mvir` or `node.pos`, are thus inferred as precisely as the columns.

The snapshot IDs of the nodes and the values that identify their subhalos in the merger tree, e.g., their IDs, are
read as the columns `snapshotid` and those named by
[`tree_subhalo_identifier_columns`](@ref CosmoReaderBase.tree_subhalo_identifier_columns), e.g., `subhaloid`, if
they are among `props`, or all of them with `ids=true`. With the snapshot IDs, the snapshots of the nodes and the
nodes at a snapshot ID are found, and the properties can be read in other units with `read_prop`; with all of
them, the subhalos of the nodes and the nodes of other subhalos are found.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_snapshot(sim, 2), 1);

julia> tree = read_tree(subhalo, [:msub]; ids=true)
SimulationColumnTree with 6 nodes of Box
 first_progenitor descendant next_progenitor_sibling msub snapshotid subhaloid

julia> node = get_tree_node(tree, subhalo);

julia> [n.msub for n in first_progenitors_and_self(node)]
2-element Vector{Float64}:
 4.0
 4.0

julia> get_subhalo(descendant(node))
Subhalo 1 at z = 0.0 in Box
```
"""
MergerTreeInterface.read_tree(
    h::AbstractHalo,
    props;
    relations=_DEFAULT_RELATIONS,
    ids::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
    kwargs...,
) = read_tree(get_tree(h; kwargs...), h, props; relations, ids, units, unitful)

function MergerTreeInterface.read_tree(
    tree::AbstractMergerTree,
    h::AbstractHalo,
    props;
    relations=_DEFAULT_RELATIONS,
    ids::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
)
    relations, propnames, idnames = _tree_column_names(tree, props, relations, ids)
    return read_tree(tree, h, relations, propnames, idnames; units, unitful)
end

"""
    read_tree(tree::AbstractMergerTree, halo::AbstractHalo, relations::Tuple, propnames::Tuple, idnames::Tuple; units::Symbol, unitful::Bool)

Returns the [`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree) of
[`read_tree(tree, halo, props)`](@ref read_tree(::AbstractHalo, ::Any)) with the relation columns `relations`, the
property columns `propnames`, and the columns `idnames` of the snapshot IDs and the values that identify the
subhalos, a selection of `:snapshotid` and the names of
[`tree_subhalo_identifier_columns(tree)`](@ref CosmoReaderBase.tree_subhalo_identifier_columns), in this order.
`read_tree(tree, halo, props)` checks these arguments.

By default, the columns are those of the nodes of `nodes_in_tree` of the node of the halo, in that order, read with
[`read_prop`](@ref read_prop(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)),
[`get_snapshotid`](@ref get_snapshotid(::AbstractSimulationMergerTreeNode)), and
[`get_tree_subhalo_identifiers`](@ref CosmoReaderBase.get_tree_subhalo_identifiers). Readers can implement this
method for their tree types, e.g., to read only the requested data of the tree from the files, with
[`convert_halonode_props`](@ref CosmoReaderBase.convert_halonode_props) for the units and the constructor of
`SimulationColumnTree` from the columns.
"""
function MergerTreeInterface.read_tree(
    tree::AbstractMergerTree,
    h::AbstractHalo,
    relations::Tuple,
    propnames::Tuple,
    idnames::Tuple;
    units::Symbol,
    unitful::Bool,
)
    node = get_tree_node(tree, h)
    # the rows of the tree are one-based, whatever the axes of the collection of nodes
    nodes = nodes_in_tree(node)
    treenodes = copyto!(Vector{eltype(nodes)}(undef, length(nodes)), nodes)
    halorow = findfirst(==(node), treenodes)
    isnothing(halorow) && throw(
        ErrorException(
            "inconsistent merger tree at $(repr(node)): the node is not among the nodes in its tree",
        ),
    )
    propcolumns = map(prop -> read_prop(treenodes, prop; units, unitful), propnames)
    identifiers = all(==(:snapshotid), idnames) ? nothing : map(get_tree_subhalo_identifiers, treenodes)
    idcolumns = map(name -> _id_values(name, treenodes, identifiers), idnames)
    columns = _columns(merge(NamedTuple{propnames}(propcolumns), NamedTuple{idnames}(idcolumns)))
    return SimulationColumnTree(
        tree,
        ColumnTree(treenodes, columns; relations);
        units,
        unitful,
        halo=h,
        halorow,
    )
end

# The relations, the names of the property columns, and the names of the columns of the snapshot IDs and the
# identifiers of the subhalos, which `read_tree` reads for the requested properties `props` from the merger tree.
function _tree_column_names(tree, props, relations, ids)
    props isa Symbol && throw(
        ArgumentError("props has to be a collection of property names, e.g., [:$props], not a single Symbol"),
    )
    relations isa Symbol && throw(
        ArgumentError(
            "relations has to be a tuple of relation names, e.g., (:$relations,), not a single Symbol",
        ),
    )
    _check_unique(props, "properties")
    _check_unique(relations, "relations")
    for name in relations
        name in RELATION_COLUMNS ||
            throw(ArgumentError("$name is not a relation; the relations are $(join(RELATION_COLUMNS, ", "))"))
    end
    for prop in props
        prop in RELATION_COLUMNS &&
            throw(ArgumentError("the property $prop has the name of a relation; request it with `relations`"))
    end
    allidnames = (:snapshotid, tree_subhalo_identifier_columns(tree)...)
    idnames = Tuple(name for name in allidnames if ids || name in props)
    propnames = Tuple(prop for prop in props if !(prop in allidnames))
    return Tuple(relations), propnames, idnames
end

function _check_unique(names, what)
    allunique(names) && return nothing
    repeated = unique(filter(name -> count(==(name), names) > 1, collect(names)))
    throw(ArgumentError("the $what $repeated are requested more than once"))
end

# The column of the snapshot IDs, or of one of the values that identify the subhalos of the nodes.
_id_values(name, treenodes, identifiers) =
    name === :snapshotid ? map(get_snapshotid, treenodes) : map(i -> getfield(i, name), identifiers)

# The columns of a ColumnTree: the vectors of scalar properties, and the matrices of vector properties
# reinterpreted as vectors of `SVector`s, one per column, without copying.
_columns(columns::NamedTuple) = NamedTuple{keys(columns)}(map(_column, keys(columns), values(columns)))
_column(_, vals::AbstractVector) = vals
_column(_, vals::AbstractMatrix) = reinterpret(reshape, SVector{size(vals, 1),eltype(vals)}, vals)
_column(name, vals::AbstractArray) = throw(
    ArgumentError(
        "the property $name has values with $(ndims(vals) - 1) dimensions; a column holds scalar or vector values",
    ),
)

# The fields of a SimulationColumnTree and of its nodes, which cannot be columns since the properties of both are
# their columns.
const _SIMULATION_COLUMN_TREE_FIELDS = (:sourcetree, :columntree, :units, :unitful, :halo, :halorow, :node)

"""
    struct SimulationColumnTree{S,T<:AbstractMergerTree{S},C<:ColumnTree,H<:AbstractHalo} <: AbstractMergerTree{S}
        sourcetree::T
        columntree::C
        units::Symbol
        unitful::Bool
        halo::H
        halorow::Int
    end

    SimulationColumnTree(sourcetree::AbstractMergerTree, columntree::ColumnTree; units=:physical, unitful=false, halo, halorow)
    SimulationColumnTree(sourcetree::AbstractMergerTree, columns::NamedTuple; units=:physical, unitful=false, halo, halorow)

Merger tree of the simulation of the merger tree `sourcetree` whose node data, read from `sourcetree`, are stored
in the columns of the `ColumnTree` `columntree` of MergerTreeInterface, as returned by
[`read_tree`](@ref read_tree(::AbstractHalo, ::Any)). The property columns hold values in the units given by `units`
and `unitful`. The tree was read for the halo or subhalo `halo`, whose node is in the row `halorow`. The columns of
the second method can also be matrices with one column per node for vector properties.

`tree[i]` returns the node of the `i`th row, a [`SimulationMergerTreeNode`](@ref CosmoReaderBase.SimulationMergerTreeNode)
that wraps the `ColumnNode` of the row, and iterating over the tree gives the nodes of all rows, which are those of
[`nodes_in_tree`](@extref MergerTreeInterface.nodes_in_tree) of each node. The properties of the tree are its
columns, e.g., `tree.mvir`, and the properties of a node are its entries of the columns, e.g., `node.mvir`, which
are inferred as precisely as the columns for literal names. No column can be named like the fields of the tree or
`node`.

The column `snapshotid` holds the snapshot IDs of the nodes, with which
[`get_snapshot`](@ref get_snapshot(::AbstractSimulationMergerTreeNode)) returns the snapshot of a node. The
columns named by [`tree_subhalo_identifier_columns(sourcetree)`](@ref CosmoReaderBase.tree_subhalo_identifier_columns)
hold the values that identify the subhalos of the nodes in `sourcetree`, e.g., `subhaloid`. With these and the
snapshot IDs, [`get_subhalo`](@ref) returns the subhalo of a node, and [`get_tree_node`](@ref) the node of a
subhalo, which is searched for row by row in the columns. The node of `halo` is found without them.

[`read_prop`](@ref read_prop(::AbstractSimulationMergerTreeNode, prop)) returns the value of a property column in its
units, or converts it to other units with
[`convert_halonode_prop(val, prop, sourcetree, snapshotid)`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any)),
which requires the snapshot IDs. The values in simulation units are those of the column divided by the factor of
the conversion to the units of the column, so they can differ from the values in the simulation by rounding. For a
node, the conversion is called twice, for the factor and for the value; for several nodes,
[`read_prop(nodes, prop)`](@ref read_prop(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)) calls it once
per snapshot. The columns of the snapshot IDs and of the values that identify the subhalos are
no properties: they have no units and are not read by the reader as properties, so `read_prop` does not return
them; `node.snapshotid` and [`get_tree_subhalo_identifiers(node)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers)
do.

A `SimulationColumnTree` is an `AbstractMergerTree` of the simulation of `sourcetree`, so methods for
`AbstractMergerTree{<:MySimulation}` apply to it as well; readers therefore implement their methods for their
concrete tree types.

This type is not exported; it is accessible as `CosmoReaderBase.SimulationColumnTree`.
"""
struct SimulationColumnTree{S,T<:AbstractMergerTree{S},C<:ColumnTree,H<:AbstractHalo} <: AbstractMergerTree{S}
    sourcetree::T
    columntree::C
    units::Symbol
    unitful::Bool
    halo::H
    halorow::Int

    function SimulationColumnTree{S,T,C,H}(
        sourcetree,
        columntree,
        units,
        unitful,
        halo,
        halorow,
    ) where {S,T<:AbstractMergerTree{S},C,H}
        tree = new{S,T,C,H}(sourcetree, columntree, units, unitful, halo, halorow)
        for name in keys(getfield(getfield(tree, :columntree), :columns))
            name in _SIMULATION_COLUMN_TREE_FIELDS && throw(ArgumentError("a column cannot be named $name"))
        end
        getfield(tree, :units) in (:sim, :physical, :comoving) || throw(
            ArgumentError("units has to be :sim, :physical, or :comoving, not :$(getfield(tree, :units))"),
        )
        checkbounds(Bool, keys(getfield(tree, :columntree)), getfield(tree, :halorow)) || throw(
            ArgumentError(
                "the row $(getfield(tree, :halorow)) of the halo is not a row of the tree with " *
                "$(length(getfield(tree, :columntree))) rows",
            ),
        )
        return tree
    end
end

SimulationColumnTree(
    sourcetree::AbstractMergerTree{S},
    columntree::ColumnTree;
    units::Symbol=:physical,
    unitful::Bool=false,
    halo::AbstractHalo,
    halorow::Integer,
) where {S} = SimulationColumnTree{S,typeof(sourcetree),typeof(columntree),typeof(halo)}(
    sourcetree,
    columntree,
    units,
    unitful,
    halo,
    halorow,
)
SimulationColumnTree(
    sourcetree::AbstractMergerTree,
    columns::NamedTuple;
    units::Symbol=:physical,
    unitful::Bool=false,
    halo::AbstractHalo,
    halorow::Integer,
) = SimulationColumnTree(sourcetree, ColumnTree(_columns(columns)); units, unitful, halo, halorow)

@inline Base.getproperty(tree::SimulationColumnTree, name::Symbol) =
    name in fieldnames(SimulationColumnTree) ? getfield(tree, name) :
    getproperty(getfield(tree, :columntree), name)
Base.propertynames(tree::SimulationColumnTree) =
    (fieldnames(SimulationColumnTree)..., keys(getfield(getfield(tree, :columntree), :columns))...)

Base.length(tree::SimulationColumnTree) = length(tree.columntree)
Base.keys(tree::SimulationColumnTree) = keys(tree.columntree)
Base.firstindex(::SimulationColumnTree) = 1
Base.lastindex(tree::SimulationColumnTree) = length(tree)
Base.eltype(::Type{X}) where {S,T,C,X<:SimulationColumnTree{S,T,C}} =
    SimulationMergerTreeNode{X,MergerTreeInterface.ColumnNode{C}}
get_simulation(tree::SimulationColumnTree) = get_simulation(tree.sourcetree)
Base.getindex(tree::SimulationColumnTree, i::Integer) = SimulationMergerTreeNode(tree, tree.columntree[i])
Base.iterate(tree::SimulationColumnTree, i::Int=1) = i > length(tree) ? nothing : (tree[i], i + 1)

function Base.show(io::IO, tree::SimulationColumnTree)
    n = length(tree)
    print(io, "SimulationColumnTree with ", n, n == 1 ? " node" : " nodes")
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", tree::SimulationColumnTree)
    show(io, tree)
    print(io, " of ", get_name(get_simulation(tree)))
    print(io, "\n ")
    join(io, keys(tree.columntree.columns), " ")
    return nothing
end

# The column `name` of the snapshot IDs or of the values that identify the subhalos, which the tree has to have;
# the check is resolved from the type of the columns.
@inline function _id_column(tree::SimulationColumnTree, ::Val{name}) where {name}
    columns = getfield(getfield(tree, :columntree), :columns)
    hasfield(typeof(columns), name) || _throw_no_id_column(name)
    return getfield(columns, name)
end

# The columns `names`, as a named tuple, which is inferred if the names are.
@inline function _id_columns(tree::SimulationColumnTree, names::Tuple{Vararg{Symbol}})
    columns = getfield(getfield(tree, :columntree), :columns)
    for name in names
        hasfield(typeof(columns), name) || _throw_no_id_column(name)
    end
    return NamedTuple{names}(columns)
end

_throw_no_id_column(name) = throw(
    ArgumentError("the merger tree has no column $name; read it with `ids=true` or by requesting :$name"),
)

const SimulationColumnNode = SimulationMergerTreeNode{<:SimulationColumnTree}

# The node is shown by its row, and by its snapshot if the tree has the snapshot IDs.
function Base.show(io::IO, ::MIME"text/plain", h::SimulationColumnNode)
    print(io, "Merger tree node ", h.node.index, " of a SimulationColumnTree")
    if hasproperty(h.tree.columntree.columns, :snapshotid)
        _print_snapshot(io, get_snapshot(h))
    else
        print(io, " of ", get_name(get_simulation(h.tree)))
    end
    return nothing
end

get_snapshotid(h::SimulationColumnNode) = _id_column(h.tree, Val(:snapshotid))[h.node.index]

# The nodes in the tree are all its rows, which are those of the merger tree of the halo.
struct _TreeRows{X<:SimulationColumnTree,N} <: AbstractVector{N}
    tree::X
end
_TreeRows(tree::SimulationColumnTree) = _TreeRows{typeof(tree),eltype(typeof(tree))}(tree)
Base.size(rows::_TreeRows) = (length(rows.tree),)
Base.getindex(rows::_TreeRows, i::Int) = rows.tree[i]
nodes_in_tree(h::SimulationColumnNode) = _TreeRows(h.tree)

# The subhalos are identified as in the merger tree from which the columns were read.
tree_subhalo_identifier_columns(tree::SimulationColumnTree) = tree_subhalo_identifier_columns(tree.sourcetree)
get_tree_subhalo_identifiers(tree::SimulationColumnTree, subhalo::Subhalo) =
    get_tree_subhalo_identifiers(tree.sourcetree, subhalo)
get_subhalo(tree::SimulationColumnTree, snapshot::AbstractSnapshot, tree_subhalo_identifiers::NamedTuple) =
    get_subhalo(tree.sourcetree, snapshot, tree_subhalo_identifiers)

function get_tree_subhalo_identifiers(h::SimulationColumnNode)
    i = h.node.index
    return map(column -> column[i], _id_columns(h.tree, tree_subhalo_identifier_columns(h.tree)))
end

# Whether the halos are the same halo or the same subhalo, whatever properties they hold.
_same_halo(a::AbstractHalo, b::AbstractHalo) =
    (a isa Halo) == (b isa Halo) && get_id(a) == get_id(b) && get_snapshot(a) == get_snapshot(b)

# The row of the node of the subhalo, or `nothing`.
function _subhalo_row(tree::SimulationColumnTree, subhalo::Subhalo)
    _same_halo(subhalo, tree.halo) && return tree.halorow
    snapshotids = _id_column(tree, Val(:snapshotid))
    identifiers = get_tree_subhalo_identifiers(tree, subhalo)
    columns = _id_columns(tree, keys(identifiers))
    snapshotid = get_snapshotid(get_snapshot(subhalo))
    return _find_row(snapshotids, values(columns), values(identifiers), snapshotid)
end

function get_tree_node(tree::SimulationColumnTree, subhalo::Subhalo)
    row = _subhalo_row(tree, subhalo)
    isnothing(row) && throw(
        ArgumentError(
            "subhalo $(get_id(subhalo)) of snapshot $(get_snapshotid(get_snapshot(subhalo))) is not in the merger tree",
        ),
    )
    return tree[row]
end

has_tree_node(tree::SimulationColumnTree, subhalo::Subhalo) = !isnothing(_subhalo_row(tree, subhalo))
has_tree_node(tree::SimulationColumnTree, halo::Halo) =
    _same_halo(halo, tree.halo) || invoke(has_tree_node, Tuple{AbstractMergerTree,Halo}, tree, halo)

function get_tree_node(tree::SimulationColumnTree, halo::Halo)
    _same_halo(halo, tree.halo) && return tree[tree.halorow]
    return invoke(get_tree_node, Tuple{AbstractMergerTree,Halo}, tree, halo)
end

# The first row with the snapshot ID and the values in the columns, or `nothing`.
function _find_row(snapshotids, columns, values, snapshotid)
    for i in eachindex(snapshotids)
        snapshotids[i] == snapshotid &&
            all(map((column, value) -> column[i] == value, columns, values)) &&
            return i
    end
    return nothing
end

# The property columns, i.e., those that are neither relations nor snapshot IDs nor identifiers of the subhalos.
_is_property(tree::SimulationColumnTree, prop) =
    hasproperty(tree.columntree.columns, prop) &&
    !(prop in RELATION_COLUMNS) &&
    prop !== :snapshotid &&
    !(prop in tree_subhalo_identifier_columns(tree))

has_prop(h::SimulationColumnNode, prop) = _is_property(h.tree, prop)

function _property_column(tree::SimulationColumnTree, prop)
    _is_property(tree, prop) || throw(ArgumentError("the merger tree has no property $prop"))
    return getproperty(tree.columntree, prop)
end

# Whether the values in the units given by `units` and `unitful` are those of the columns of the tree; `unitful`
# is ignored for simulation units.
_in_column_units(tree::SimulationColumnTree, units, unitful) =
    units === tree.units && (units === :sim || unitful == tree.unitful)

function read_prop(h::SimulationColumnNode, prop; units::Symbol=:physical, unitful::Bool=false)
    tree = h.tree
    val = _property_column(tree, prop)[h.node.index]
    _in_column_units(tree, units, unitful) && return val
    return convert_halonode_prop(read_prop_simunits(h, prop), prop, tree, get_snapshotid(h); units, unitful)
end

# With the units of the column, the values of the nodes are those of the column, of its element type.
function read_prop(
    halonodes::AbstractVector{<:SimulationColumnNode},
    prop;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    _check_nodes(halonodes)
    tree = first(halonodes).tree
    vals = _column_values(_property_column(tree, prop), halonodes)
    _in_column_units(tree, units, unitful) && return vals
    return _convert_by_snapshot(vals, map(get_snapshotid, halonodes)) do groupvals, snapshotid
        simvals = _column_simunits(groupvals, tree, prop, snapshotid)
        units === :sim && return simvals
        return convert_halonode_prop(simvals, prop, tree, snapshotid; units, unitful)
    end
end

# The values of the column for the nodes, as a matrix with one column per node for vectors.
function _column_values(column, halonodes)
    vals = map(h -> column[h.node.index], halonodes)
    return eltype(vals) <: SVector ? reinterpret(reshape, eltype(eltype(vals)), vals) : vals
end

# The value in simulation units is the value of the column divided by the conversion of a value of 1 in
# simulation units to the units of the column, since the conversions multiply by a factor and add the unit.
function read_prop_simunits(h::SimulationColumnNode, prop)
    tree = h.tree
    val = _property_column(tree, prop)[h.node.index]
    tree.units === :sim && return val
    return _column_simunits(val, tree, prop, get_snapshotid(h))
end

# The values of the column at the snapshot in simulation units.
_column_simunits(vals, tree::SimulationColumnTree, prop, snapshotid) =
    tree.units === :sim ? vals :
    _to_simunits(vals, _simunits_factor(tree, prop, snapshotid, _numtype(eltype(vals))))

# The factor of the conversion from simulation units to the units of the columns at the snapshot, of the number type
# `T` of the columns, so that the values in simulation units keep the number type of the columns.
function _simunits_factor(tree::SimulationColumnTree, prop, snapshotid, T::Type)
    factor = convert_halonode_prop(one(T), prop, tree, snapshotid; units=tree.units, unitful=tree.unitful)
    factor isa Number || throw(
        ArgumentError(
            "the conversion of a value of 1 of the property $prop returned $(repr(factor)) instead of a number, " *
            "so its values cannot be converted back to simulation units",
        ),
    )
    return factor
end

_to_simunits(val, factor) = isone(factor) ? val : val ./ factor

# The properties are converted as those of the merger tree from which the columns were read.
convert_halonode_prop(val, prop, tree::SimulationColumnTree, snapshotid; units::Symbol, unitful::Bool) =
    convert_halonode_prop(val, prop, tree.sourcetree, snapshotid; units, unitful)
