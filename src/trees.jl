"""
    abstract type AbstractMergerTree{S} end

Abstract type representing the merger tree of a simulation `S<:AbstractCosmoSimulation`.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractMergerTree`.

Subtypes have to implement the following methods:
- [`get_simulation(::AbstractMergerTree)`](@ref): if `simulation` is not a field
"""
abstract type AbstractMergerTree{S} end

Base.broadcastable(tree::AbstractMergerTree) = Ref(tree)

"""
    abstract type AbstractMergerTreeNode end

Abstract type representing a halo in the merger tree of a simulation.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractMergerTreeNode`.

Subtypes have to implement the following methods:
- [`has_prop(::AbstractMergerTreeNode)`](@ref)
- [`read_prop_simunits(::AbstractMergerTreeNode, ::Symbol)`](@ref)
- [`convert_halonode_prop`](@ref)
- [`get_halo(::AbstractMergerTreeNode)`](@ref)
- [`get_subhalo(::AbstractMergerTreeNode)`](@ref)
- [`get_tree_node(::AbstractMergerTree, ::Subhalo)`](@ref)
- [`get_tree_node(::AbstractMergerTree, ::Halo)`](@ref): if the tree represents `Halo`s
- [`first_progenitor`](@ref)
- [`first_progenitor_at`](@ref): optional for performance
- [`descendant`](@ref)
- [`next_progenitor_sibling`](@ref)
- [`prev_progenitor_sibling`](@ref): optional for performance
- [`first_progenitor_sibling`](@ref): optional for performance
- [`first_progenitors`](@ref): optional for performance
- [`first_progenitors_and_self`](@ref): optional for performance
- [`descendants`](@ref): optional for performance
- [`descendant_at`](@ref): optional for performance
- [`descendants_and_self`](@ref): optional for performance
- [`direct_progenitors`](@ref): optional for performance
- [`progenitor_siblings`](@ref): optional for performance
- [`get_tree(::AbstractMergerTreeNode)`](@ref): if `tree` is not a field
- [`get_snapshot(::AbstractMergerTreeNode)`](@ref): if `snapshot` is not a field
- [`Base.:(==)`](@extref): for some of the default traversal methods to work
"""
abstract type AbstractMergerTreeNode end

Base.broadcastable(node::AbstractMergerTreeNode) = Ref(node)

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
    get_tree(halonode::AbstractMergerTreeNode)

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
get_tree(h::AbstractMergerTreeNode) = h.tree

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
    get_snapshot(halonode::AbstractMergerTreeNode)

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
get_snapshot(h::AbstractMergerTreeNode) = h.snapshot

function has_prop end

"""
    has_prop(halonode::AbstractMergerTreeNode, prop) -> Bool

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
has_prop(::AbstractMergerTreeNode, prop)

"""
    read_prop(halonode::AbstractMergerTreeNode, prop; units=:physical, unitful=false)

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
function read_prop(halonode::AbstractMergerTreeNode, prop; units::Symbol=:physical, unitful::Bool=false)
    val = read_prop_simunits(halonode, prop)
    return convert_halonode_prop(val, prop, halonode; units, unitful)
end

"""
    CosmoReaderBase.read_prop_simunits(halonode::AbstractMergerTreeNode, prop::Symbol)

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
read_prop_simunits(::AbstractMergerTreeNode, ::Symbol)

function convert_halonode_prop end

"""
    CosmoReaderBase.convert_halonode_prop(val, prop::Symbol, halonode::AbstractMergerTreeNode; units::Symbol, unitful::Bool)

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
convert_halonode_prop(_, ::Symbol, ::AbstractMergerTreeNode)

"""
    get_halo(halonode::AbstractMergerTreeNode) -> Halo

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
get_halo(h::AbstractMergerTreeNode) = get_halo(get_subhalo(h))

function get_subhalo end

"""
    get_subhalo(::AbstractMergerTreeNode) -> Subhalo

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
get_subhalo(::AbstractMergerTreeNode)

"""
    get_tree_node(halo::AbstractHalo; kwargs...) -> AbstractMergerTreeNode

Returns the merger tree node corresponding to the halo object.

The keyword arguments are passed on to [`get_tree`](@ref).
Throws an `ArgumentError` if the simulation has no merger tree.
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
function get_tree_node(h::AbstractHalo; kwargs...)
    tree = get_tree(h; kwargs...)
    isnothing(tree) && throw(ArgumentError("the simulation of the halo has no merger tree"))
    return get_tree_node(tree, h)
end

"""
    get_tree_node(tree::AbstractMergerTree, subhalo::Subhalo) -> AbstractMergerTreeNode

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
    get_tree_node(tree::AbstractMergerTree, halo::Halo) -> AbstractMergerTreeNode

Returns the node of the merger tree that corresponds to the main subhalo of the halo.

Throws an `ArgumentError` if the halo has no subhalos. Merger trees of halos instead of subhalos can implement
this method.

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

function first_progenitor end

"""
    first_progenitor(halo::AbstractHalo) -> AbstractHalo
    first_progenitor(halonode::AbstractMergerTreeNode) -> AbstractMergerTreeNode

Returns the first or main progenitor of the halo, or `nothing` if it does not exist.

The progenitor is not necessarily from the immediate previous snapshot of the passed halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> first_progenitor(Subhalo(snapshot, 1))
Subhalo 1 at z = 2.0 in Box
```
"""
first_progenitor(::AbstractMergerTreeNode)

function descendant end

"""
    descendant(halo::AbstractHalo) -> AbstractHalo
    descendant(halonode::AbstractMergerTreeNode) -> AbstractMergerTreeNode

Returns the descendant of the halo, or `nothing` if it does not exist.

The descendant is not necessarily from the immediate next snapshot of the passed halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> descendant(Subhalo(snapshot, 2))
Subhalo 1 at z = 0.0 in Box
```
"""
descendant(::AbstractMergerTreeNode)

function next_progenitor_sibling end

"""
    next_progenitor_sibling(halo::AbstractHalo) -> AbstractHalo
    next_progenitor_sibling(halonode::AbstractMergerTreeNode) -> AbstractMergerTreeNode

Returns the next progenitor sibling of the halo, or `nothing` if it does not exist.

Next progenitor sibling means the next halo that has the same descendant as the passed halo.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> next_progenitor_sibling(Subhalo(snapshot, 1))
Subhalo 2 at z = 1.0 in Box
```
"""
next_progenitor_sibling(::AbstractMergerTreeNode)

"""
    prev_progenitor_sibling(halo::AbstractHalo) -> AbstractHalo
    prev_progenitor_sibling(halonode::AbstractMergerTreeNode) -> AbstractMergerTreeNode

Returns the previous progenitor sibling of the halo, or `nothing` if it does not exist.

Previous progenitor sibling means the halo before the passed halo among the halos with the same descendant.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> prev_progenitor_sibling(Subhalo(snapshot, 2))
Subhalo 1 at z = 1.0 in Box
```
"""
function prev_progenitor_sibling(node::AbstractMergerTreeNode)
    sibling_node = first_progenitor_sibling(node)
    isnothing(sibling_node) && return nothing # node has no descendant
    sibling_node == node && return nothing # node is the first sibling
    while true
        next_sibling_node = next_progenitor_sibling(sibling_node)
        isnothing(next_sibling_node) && error("Tree corrupt: descendant is not progenitor of the given node")
        next_sibling_node == node && return sibling_node
        sibling_node = next_sibling_node
    end
end

"""
    first_progenitor_sibling(halo::AbstractHalo) -> AbstractHalo
    first_progenitor_sibling(halonode::AbstractMergerTreeNode) -> AbstractMergerTreeNode

Returns the first or main progenitor sibling of the halo, or `nothing` if it does not exist.

First progenitor sibling means the main halo that has the same descendant as the passed halo, i.e., the
halo that the passed halo merged into.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> first_progenitor_sibling(Subhalo(snapshot, 2))
Subhalo 1 at z = 1.0 in Box
```
"""
function first_progenitor_sibling(node::AbstractMergerTreeNode)
    desc = descendant(node)
    return isnothing(desc) ? nothing : first_progenitor(desc)
end


struct FirstProgenitors{N,T}
    node::T
end

Base.eltype(::Type{FirstProgenitors{N,T}}) where {N,T} = N
Base.IteratorSize(::Type{<:FirstProgenitors}) = Base.SizeUnknown()

"""
    first_progenitors(halo::AbstractHalo)
    first_progenitors(halonode::AbstractMergerTreeNode)

Returns an iterator over the respective first progenitors of the passed halo back through the snapshots.

Note it is possible that snapshots are skipped from one halo to its progenitor due to halos not always
being identified in all snapshots.

Also see [`first_progenitors_and_self`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> [redshift(prog) for prog in first_progenitors(subhalo)]
2-element Vector{Float64}:
 1.0
 2.0
```
"""
function first_progenitors(node::N) where {N<:AbstractMergerTreeNode}
    prognode = first_progenitor(node)
    FirstProgenitors{N,typeof(prognode)}(prognode)
end

"""
    first_progenitors_and_self(halo::AbstractHalo)
    first_progenitors_and_self(halonode::AbstractMergerTreeNode)

Returns an iterator over the halo and its respective first progenitors of the passed halo back through
the snapshots.

Note it is possible that snapshots are skipped from one halo to its progenitor due to halos not always
being identified in all snapshots.

Also see [`first_progenitors`](@ref).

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
function first_progenitors_and_self(node::N) where {N<:AbstractMergerTreeNode}
    FirstProgenitors{N,typeof(node)}(node)
end

Base.iterate(S::FirstProgenitors, node=S.node) = isnothing(node) ? nothing : (node, first_progenitor(node))


struct Descendants{N,T}
    node::T
end

Base.eltype(::Type{Descendants{N,T}}) where {N,T} = N
Base.IteratorSize(::Type{<:Descendants}) = Base.SizeUnknown()


"""
    descendants(halo::AbstractHalo)
    descendants(halonode::AbstractMergerTreeNode)

Returns an iterator over the respective descendants of the passed halo forward through the snapshots.

Note it is possible that snapshots are skipped from one halo to its descendant due to halos not always
being identified in all snapshots.

Also see [`descendants_and_self`](@ref).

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
function descendants(node::N) where {N<:AbstractMergerTreeNode}
    descnode = descendant(node)
    Descendants{N,typeof(descnode)}(descnode)
end

"""
    descendants_and_self(halo::AbstractHalo)
    descendants_and_self(halonode::AbstractMergerTreeNode)

Returns an iterator over the halo and its respective descendants forward through
the snapshots.

Note it is possible that snapshots are skipped from one halo to its descendant due to halos not always
being identified in all snapshots.

Also see [`descendants`](@ref).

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
function descendants_and_self(node::N) where {N<:AbstractMergerTreeNode}
    Descendants{N,typeof(node)}(node)
end

Base.iterate(S::Descendants, node=S.node) = isnothing(node) ? nothing : (node, descendant(node))


struct DirectProgenitors{N,T}
    node::T
end

Base.eltype(::Type{DirectProgenitors{N,T}}) where {N,T} = N
Base.IteratorSize(::Type{<:DirectProgenitors}) = Base.SizeUnknown()

"""
    direct_progenitors(halo::AbstractHalo)
    direct_progenitors(halonode::AbstractMergerTreeNode)

Returns an iterator over all direct progenitors of the passed halo starting with the largest.

Note it is possible that not all direct progenitors are from the same snapshot due to halos not always
being identified in all snapshots.
It is also possible that the halos following the first are not ordered by size or mass.

Also see [`progenitor_siblings`](@ref).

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
function direct_progenitors(node::N) where {N<:AbstractMergerTreeNode}
    prognode = first_progenitor(node)
    DirectProgenitors{N,typeof(prognode)}(prognode)
end

"""
    progenitor_siblings(halo::AbstractHalo)
    progenitor_siblings(halonode::AbstractMergerTreeNode)

Returns an iterator over the progenitor siblings that follow the passed halo node, i.e., the halos reached by
repeatedly calling [`next_progenitor_sibling`](@ref).

For the first progenitor of a descendant, these are all smaller halos that merge into the same descendant. For any
other progenitor, the siblings that come before it are not included, and neither is the halo itself.

Note it is possible that not all progenitor siblings are from the same snapshot as the passed halo due to halos
not always being identified in all snapshots.
Depending on the merger tree, these will not necessarily be ordered by size or mass.

Also see [`direct_progenitors`](@ref).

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
function progenitor_siblings(node::N) where {N<:AbstractMergerTreeNode}
    sibnode = next_progenitor_sibling(node)
    DirectProgenitors{N,typeof(sibnode)}(sibnode)
end

Base.iterate(S::DirectProgenitors, node=S.node) =
    isnothing(node) ? nothing : (node, next_progenitor_sibling(node))


for func in [
    :first_progenitor,
    :descendant,
    :next_progenitor_sibling,
    :prev_progenitor_sibling,
    :first_progenitor_sibling,
]
    quote
        function $func(h::Halo; kwargs...)
            node = $func(get_tree_node(h; kwargs...))
            return isnothing(node) ? nothing : get_halo(node)
        end
        function $func(h::Subhalo; kwargs...)
            node = $func(get_tree_node(h; kwargs...))
            return isnothing(node) ? nothing : get_subhalo(node)
        end
    end |> eval
end

for func in [
    :first_progenitors,
    :first_progenitors_and_self,
    :descendants,
    :descendants_and_self,
    :direct_progenitors,
    :progenitor_siblings,
]
    quote
        function $func(h::Halo; kwargs...)
            f = node -> get_halo(node)
            Iterators.map(f, $func(get_tree_node(h; kwargs...)))
        end

        function $func(h::Subhalo; kwargs...)
            f = node -> get_subhalo(node)
            Iterators.map(f, $func(get_tree_node(h; kwargs...)))
        end
    end |> eval
end


# Returns the element of `nodes` or `start` with the scale factor closest to that at redshift `z`. The iteration
# stops after the first element beyond `z`, as determined by `isbeyond(z_node, z)`.
function _closest_to_redshift(start, nodes, z::Real, isbeyond)
    current = prev = start
    current_z = prev_z = redshift(get_snapshot(start))

    for node in nodes
        node_z = redshift(get_snapshot(node))
        prev, current = current, node
        prev_z, current_z = current_z, node_z
        isbeyond(node_z, z) && break
    end

    a = 1 / (1 + z)
    current_a = 1 / (1 + current_z)
    prev_a = 1 / (1 + prev_z)

    return abs(current_a - a) < abs(prev_a - a) ? current : prev
end

# Returns the node in `nodes` at the snapshot with the given id, or `nothing`.
function _node_at(halonode::AbstractMergerTreeNode, nodes, id)
    snapshot = get_snapshot(get_simulation(get_snapshot(halonode)), id)
    for node in nodes
        snapshot == get_snapshot(node) && return node
    end
    return nothing
end

_halo_of_node(::Halo, node) = isnothing(node) ? nothing : get_halo(node)
_halo_of_node(::Subhalo, node) = isnothing(node) ? nothing : get_subhalo(node)

"""
    first_progenitor_at(halo::AbstractHalo, z::Real; kwargs...)
    first_progenitor_at(halonode::AbstractMergerTreeNode, z::Real)

Returns the first progenitor whose scale factor is closest to the one at redshift `z`, which can be the passed
halo itself.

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
first_progenitor_at(halonode::AbstractMergerTreeNode, z::Real) =
    _closest_to_redshift(halonode, first_progenitors(halonode), z, >)
first_progenitor_at(halo::AbstractHalo, z::Real; kwargs...) =
    _halo_of_node(halo, first_progenitor_at(get_tree_node(halo; kwargs...), z))

"""
    first_progenitor_at(halo::AbstractHalo; id, kwargs...)
    first_progenitor_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...)
    first_progenitor_at(halonode::AbstractMergerTreeNode; id)
    first_progenitor_at(halonode::AbstractMergerTreeNode, snapshot::AbstractSnapshot)

Returns the first progenitor at the snapshot (of the given ID) or `nothing` if there is no progenitor at the snapshot.

The keyword arguments are passed on to [`get_tree`](@ref).
See [`first_progenitors`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> subhalo = Subhalo(get_last_snapshot(sim), 1);

julia> first_progenitor_at(subhalo; id=1)
Subhalo 1 at z = 2.0 in Box
```
"""
first_progenitor_at(halonode::AbstractMergerTreeNode; id) =
    _node_at(halonode, first_progenitors(halonode), id)
first_progenitor_at(halo::AbstractHalo; id, kwargs...) =
    _halo_of_node(halo, first_progenitor_at(get_tree_node(halo; kwargs...); id))
first_progenitor_at(halonode::AbstractMergerTreeNode, snapshot::AbstractSnapshot) =
    first_progenitor_at(halonode; id=get_snapshotid(snapshot))
first_progenitor_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...) =
    first_progenitor_at(halo; id=get_snapshotid(snapshot), kwargs...)


"""
    descendant_at(halo::AbstractHalo, z::Real; kwargs...)
    descendant_at(halonode::AbstractMergerTreeNode, z::Real)

Returns the descendant whose scale factor is closest to the one at redshift `z`, which can be the passed halo
itself.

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
descendant_at(halonode::AbstractMergerTreeNode, z::Real) =
    _closest_to_redshift(halonode, descendants(halonode), z, <)
descendant_at(halo::AbstractHalo, z::Real; kwargs...) =
    _halo_of_node(halo, descendant_at(get_tree_node(halo; kwargs...), z))

"""
    descendant_at(halo::AbstractHalo; id, kwargs...)
    descendant_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...)
    descendant_at(halonode::AbstractMergerTreeNode; id)
    descendant_at(halonode::AbstractMergerTreeNode, snapshot::AbstractSnapshot)

Returns the descendant at the snapshot (of the given ID) or `nothing` if there is no descendant at the snapshot.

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
descendant_at(halonode::AbstractMergerTreeNode; id) = _node_at(halonode, descendants(halonode), id)
descendant_at(halo::AbstractHalo; id, kwargs...) =
    _halo_of_node(halo, descendant_at(get_tree_node(halo; kwargs...); id))
descendant_at(halonode::AbstractMergerTreeNode, snapshot::AbstractSnapshot) =
    descendant_at(halonode; id=get_snapshotid(snapshot))
descendant_at(halo::AbstractHalo, snapshot::AbstractSnapshot; kwargs...) =
    descendant_at(halo; id=get_snapshotid(snapshot), kwargs...)
