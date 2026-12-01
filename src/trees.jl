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

By default returns `halonode.snapshot`.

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
get_snapshot(h::AbstractSimulationMergerTreeNode) = h.snapshot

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
    return convert_halonode_prop(val, prop, halonode; units, unitful)
end

"""
    read_prop(halonodes::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop; units=:physical, unitful=false)

Returns the property of each of the halo nodes, as a vector for scalar properties and as a matrix with one column
per node for vector properties such as positions. The last axis of the returned array is the axis of `halonodes`.

The values are those of `read_prop(halonode, prop; units, unitful)` for each node, but the values are converted with
one call of [`convert_halonode_prop`](@ref) per snapshot instead of one per node, and the returned array has a
concrete element type. With `units=:sim`, the values are those of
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
    vals = read_prop_simunits(halonodes, prop)
    axes(vals, ndims(vals)) == axes(halonodes, 1) || throw(
        DimensionMismatch(
            "read_prop_simunits returned values with axes $(axes(vals)) for nodes with axes $(axes(halonodes))",
        ),
    )
    # values in simulation units are not converted, as by convert_halonode_prop
    (units === :sim || isempty(halonodes)) && return vals
    return _convert_halonode_props(vals, prop, halonodes, map(get_snapshotid, halonodes); units, unitful)
end

# Converts the values of the nodes with one call of `convert_halonode_prop` for the nodes of each snapshot, which
# share their conversion factor. The last dimension of `vals` runs over the nodes.
function _convert_halonode_props(vals, prop, halonodes, snapids; units, unitful)
    d = ndims(vals)
    inds = sort!(collect(eachindex(snapids)); by=i -> snapids[i])
    groups = Tuple{typeof(view(inds, 1:0)),Any}[]
    lo = firstindex(inds)
    while lo <= lastindex(inds)
        hi = lo
        while hi < lastindex(inds) && snapids[inds[hi + 1]] == snapids[inds[lo]]
            hi += 1
        end
        group = view(inds, lo:hi)
        groupvals = copy(selectdim(vals, d, group))
        push!(groups, (group, convert_halonode_prop(groupvals, prop, halonodes[inds[lo]]; units, unitful)))
        lo = hi + 1
    end
    out = similar(vals, mapreduce(g -> eltype(g[2]), promote_type, groups))
    for (group, converted) in groups
        selectdim(out, d, group) .= converted
    end
    return out
end

# The functions of the relations that `read_tree_columns` can read, by the names of their columns.
const _RELATION_FUNCTIONS =
    (; first_progenitor, descendant, next_progenitor_sibling, first_halo_in_fof, next_halo_in_fof)

# The relations that every merger tree has.
const _DEFAULT_RELATIONS = (:first_progenitor, :descendant, :next_progenitor_sibling)

"""
    read_tree_columns(halonode::AbstractSimulationMergerTreeNode, props; relations, units=:physical, unitful=false)
    read_tree_columns(halo::AbstractHalo, props; relations, units=:physical, unitful=false, kwargs...)
    read_tree_columns(tree::AbstractMergerTree, halo::AbstractHalo, props; relations, units=:physical, unitful=false)

Returns a `ColumnTree` of MergerTreeInterface of the nodes in the merger tree of the halo, i.e., of
`nodes_in_tree`, in that order, with the columns of the
relations `relations` and of the properties `props` of the nodes.

The relation columns hold the indices of the related nodes in the returned tree, or 0 if there is none.
`relations` is a tuple of the names of the relation functions `:first_progenitor`, `:descendant`,
`:next_progenitor_sibling`, `:first_halo_in_fof`, and `:next_halo_in_fof`; the default are the first three,
which every merger tree has.

The property columns hold the values of [`read_prop`](@ref read_prop(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop))
for the nodes, in the units given by `units` and `unitful`: a vector for scalar properties, and a vector of
`SVector`s, one per node, for vector properties such as positions, which reinterprets the matrix of `read_prop`
without copying it. The properties of the nodes of the returned tree, e.g., `node.mvir` or `node.pos`, are thus
inferred as precisely as the columns.

For a halo, the merger tree is [`get_tree(halo; kwargs...)`](@ref get_tree(::AbstractHalo)) with the further
keyword arguments, or `tree`, and the nodes are those in the tree of the node of the halo, i.e., of
[`get_tree_node(tree, halo)`](@ref get_tree_node(::AbstractMergerTree, ::Subhalo)). Readers can implement the
method for their tree type to read the columns without constructing nodes, e.g., only the requested data of the
tree from the files.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> tree = read_tree_columns(Subhalo(get_snapshot(sim, 3), 1), [:msub])
ColumnTree with 6 nodes
 first_progenitor descendant next_progenitor_sibling msub

julia> [node.msub for node in first_progenitors_and_self(tree[1])]
3-element Vector{Float64}:
 4.0
 4.0
 4.0
```
"""
function read_tree_columns(
    halonode::AbstractSimulationMergerTreeNode,
    props;
    relations=_DEFAULT_RELATIONS,
    units::Symbol=:physical,
    unitful::Bool=false,
)
    for name in relations
        haskey(_RELATION_FUNCTIONS, name) || throw(
            ArgumentError(
                "$name is not a relation; the relations are $(join(keys(_RELATION_FUNCTIONS), ", "))",
            ),
        )
    end
    for prop in props
        prop in relations && throw(ArgumentError("the property $prop has the name of a relation column"))
    end
    # the rows of the tree are one-based, whatever the axes of the collection of nodes
    nodes = nodes_in_tree(halonode)
    treenodes = copyto!(Vector{eltype(nodes)}(undef, length(nodes)), nodes)
    rows = Dict(node => i for (i, node) in pairs(treenodes))
    relationcolumns = map(name -> _relation_rows(_RELATION_FUNCTIONS[name], treenodes, rows), relations)
    propcolumns = map(prop -> _column(read_prop(treenodes, prop; units, unitful)), props)
    return ColumnTree(
        merge(NamedTuple{Tuple(relations)}(relationcolumns), NamedTuple{Tuple(props)}(Tuple(propcolumns))),
    )
end

read_tree_columns(
    h::AbstractHalo,
    props;
    relations=_DEFAULT_RELATIONS,
    units::Symbol=:physical,
    unitful::Bool=false,
    kwargs...,
) = read_tree_columns(get_tree(h; kwargs...), h, props; relations, units, unitful)

read_tree_columns(
    tree::AbstractMergerTree,
    h::AbstractHalo,
    props;
    relations=_DEFAULT_RELATIONS,
    units::Symbol=:physical,
    unitful::Bool=false,
) = read_tree_columns(get_tree_node(tree, h), props; relations, units, unitful)

# The rows of the nodes related to each node by `f` among `rows`, or 0 for none.
function _relation_rows(f, treenodes, rows)
    return map(treenodes) do node
        related = f(node)
        isnothing(related) && return 0
        return get(rows, related) do
            throw(
                ErrorException(
                    "inconsistent merger tree at $(repr(node)): $(nameof(f)) is not among the nodes in the tree",
                ),
            )
        end
    end
end

# A column of a ColumnTree: the vector of a scalar property, or the matrix of a vector property reinterpreted as a
# vector of `SVector`s, one per column, without copying.
_column(vals::AbstractVector) = vals
_column(vals::AbstractMatrix) = reinterpret(reshape, SVector{size(vals, 1),eltype(vals)}, vals)

"""
    CosmoReaderBase.read_prop_simunits(halonode::AbstractSimulationMergerTreeNode, prop::Symbol)

Returns the halo property in simulation units.

Contrary to [`read_prop`](@ref), this function always reads in the value from the simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> CosmoReaderBase.read_prop_simunits(node, :msub)
2.0
```
"""
read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Symbol)

"""
    CosmoReaderBase.read_prop_simunits(halonodes::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)

Returns the property of each of the halo nodes in simulation units, as a vector for scalar properties and as a
matrix with one column per node for vector properties. The last axis of the returned array is the axis of
`halonodes`.

By default calls [`read_prop_simunits`](@ref read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Symbol))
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
    vals = map(halonode -> read_prop_simunits(halonode, prop), halonodes)
    return !isempty(vals) && eltype(vals) <: AbstractVector ? stack(vals) : vals
end

function convert_halonode_prop end

"""
    CosmoReaderBase.convert_halonode_prop(val, prop::Symbol, halonode::AbstractSimulationMergerTreeNode; units::Symbol, unitful::Bool)

Returns the halo node's property or properties converted from simulation units to the specified units.

For the allowed values of `units` and `unitful`, see [`read_prop`](@ref).
The passed value can be a scalar value (`Number`) or an array of values (`AbstractArray`).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> node = get_tree_node(Subhalo(snapshot, 1));

julia> CosmoReaderBase.convert_halonode_prop(2.0, :msub, node; units=:physical, unitful=true)
4.0 M⊙
```
"""
convert_halonode_prop(_, ::Symbol, ::AbstractSimulationMergerTreeNode)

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

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> get_subhalo(node)
Subhalo 1 at z = 1.0 in Box
```
"""
get_subhalo(::AbstractSimulationMergerTreeNode)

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
    get_snapshotid(halonode::AbstractSimulationMergerTreeNode)

Returns the ID of the snapshot of the merger tree halo node.

By default returns the ID of [`get_snapshot(halonode)`](@ref get_snapshot(::AbstractSimulationMergerTreeNode)).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> node = get_tree_node(Subhalo(get_snapshot(sim, 2), 1));

julia> get_snapshotid(node)
2
```
"""
get_snapshotid(h::AbstractSimulationMergerTreeNode) = get_snapshotid(get_snapshot(h))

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

`nodes_in_tree` returns the nodes of `nodes_in_tree(node)`, wrapped with the same `tree`. If those are a vector,
the returned vector has its axes and wraps each node when it is accessed, without traversing the tree.

The properties of `node` are also properties of the node itself, e.g., `halonode.snapnum` for `halonode.node.snapnum`,
except for properties named `tree` or `node`, which are the fields of the node. With a literal name, the access is
inferred as precisely as for `node`.

The snapshot of the node is computed from `node` when it is requested, with
[`get_snapshotid(tree, node)`](@ref get_snapshotid(::AbstractMergerTree, ::Any)), which the reader implements
for its tree type. The traversal functions that find nodes at a snapshot ID, such as [`first_progenitor_at`](@ref),
use only the snapshot IDs and construct no snapshots.

This type is not exported; it is accessible as `CosmoReaderBase.SimulationMergerTreeNode`. The methods that a
reader implements for it are listed in [Implementing a Reader](@ref).
"""
struct SimulationMergerTreeNode{T<:AbstractMergerTree,N<:MergerTreeInterface.AbstractMergerTreeNode} <:
       AbstractSimulationMergerTreeNode
    tree::T
    node::N
end

"""
    CosmoReaderBase.get_snapshotid(tree::AbstractMergerTree, node)

Returns the ID of the snapshot of the halo of `node`, the node wrapped by a
[`SimulationMergerTreeNode`](@ref CosmoReaderBase.SimulationMergerTreeNode) of the merger tree `tree`.

Readers whose merger tree nodes are `SimulationMergerTreeNode`s implement this method for their tree type.
"""
get_snapshotid(::AbstractMergerTree, node)

get_snapshotid(h::SimulationMergerTreeNode) = get_snapshotid(h.tree, h.node)
get_snapshot(h::SimulationMergerTreeNode) = get_snapshot(get_simulation(h.tree), get_snapshotid(h))

@inline Base.getproperty(h::SimulationMergerTreeNode, prop::Symbol) =
    prop === :tree ? getfield(h, :tree) :
    prop === :node ? getfield(h, :node) : getproperty(getfield(h, :node), prop)
Base.propertynames(h::SimulationMergerTreeNode) = (:tree, :node, propertynames(getfield(h, :node))...)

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

Base.size(nodes::WrappedNodes) = size(nodes.nodes)
Base.axes(nodes::WrappedNodes) = axes(nodes.nodes)
Base.getindex(nodes::WrappedNodes{T,N}, i::Int) where {T,N} =
    SimulationMergerTreeNode{T,N}(nodes.tree, nodes.nodes[i])

nodes_in_tree(h::SimulationMergerTreeNode) = _wrap_nodes(h, nodes_in_tree(h.node))
_wrap_nodes(h::SimulationMergerTreeNode{T,N}, nodes::AbstractVector{N}) where {T,N} =
    WrappedNodes{T,N,typeof(nodes)}(h.tree, nodes)
_wrap_nodes(h::SimulationMergerTreeNode{T,N}, nodes) where {T,N} =
    SimulationMergerTreeNode{T,N}[SimulationMergerTreeNode{T,N}(h.tree, node) for node in nodes]

Base.:(==)(a::SimulationMergerTreeNode, b::SimulationMergerTreeNode) = a.tree === b.tree && a.node == b.node
Base.hash(h::SimulationMergerTreeNode, u::UInt) =
    hash(h.node, hash(objectid(h.tree), hash(SimulationMergerTreeNode, u)))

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

# Returns the node in `nodes` at the snapshot with the given id, or `nothing`. `get_snapshot` throws for IDs of
# snapshots that the simulation does not have. The nodes are compared by their snapshot IDs, which
# `SimulationMergerTreeNode`s return without constructing their snapshots.
function _node_at(halonode::AbstractSimulationMergerTreeNode, nodes, snapid)
    id = get_snapshotid(get_snapshot(get_simulation(get_tree(halonode)), snapid))
    for node in nodes
        get_snapshotid(node) == id && return node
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
    first_progenitor_at(halo::AbstractHalo; snapid, kwargs...)
    first_progenitor_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...)
    first_progenitor_at(halonode::AbstractSimulationMergerTreeNode; snapid)
    first_progenitor_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot)

Returns the first progenitor at the snapshot `snapshot` or of the snapshot ID `snapid`, which can be the passed halo itself, or `nothing`
if there is no progenitor at the snapshot.

The keyword arguments are passed on to [`get_tree`](@ref).
See [`first_progenitors`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> first_progenitor_at(subhalo; snapid=1)
Subhalo 1 at z = 2.0 in Box
```
"""
first_progenitor_at(halonode::AbstractSimulationMergerTreeNode; snapid) =
    _node_at(halonode, first_progenitors_and_self(halonode), snapid)
first_progenitor_at(halo::AbstractHalo; snapid, kwargs...) =
    _halo_of_node(halo, first_progenitor_at(get_tree_node(halo; kwargs...); snapid))
first_progenitor_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot) =
    first_progenitor_at(halonode; snapid=get_snapshotid(snapshot))
first_progenitor_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...) =
    first_progenitor_at(halo; snapid=get_snapshotid(snapshot), kwargs...)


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
    descendant_at(halo::AbstractHalo; snapid, kwargs...)
    descendant_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...)
    descendant_at(halonode::AbstractSimulationMergerTreeNode; snapid)
    descendant_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot)

Returns the descendant at the snapshot `snapshot` or of the snapshot ID `snapid`, which can be the passed halo itself, or `nothing` if
there is no descendant at the snapshot.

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
descendant_at(halonode::AbstractSimulationMergerTreeNode; snapid) =
    _node_at(halonode, descendants_and_self(halonode), snapid)
descendant_at(halo::AbstractHalo; snapid, kwargs...) =
    _halo_of_node(halo, descendant_at(get_tree_node(halo; kwargs...); snapid))
descendant_at(halonode::AbstractSimulationMergerTreeNode, snapshot::AbstractSnapshot) =
    descendant_at(halonode; snapid=get_snapshotid(snapshot))
descendant_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...) =
    descendant_at(halo; snapid=get_snapshotid(snapshot), kwargs...)
