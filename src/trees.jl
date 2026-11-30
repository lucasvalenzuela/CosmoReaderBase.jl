"""
    abstract type AbstractMergerTree{S} end

Abstract type representing the merger tree of a simulation `S<:AbstractCosmoSimulation`.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractMergerTree`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref).
"""
abstract type AbstractMergerTree{S} end

Base.broadcastable(tree::AbstractMergerTree) = Ref(tree)

"""
    abstract type AbstractSimulationMergerTreeNode end

Abstract type representing a halo in the merger tree of a simulation.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractSimulationMergerTreeNode`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref).
"""
abstract type AbstractSimulationMergerTreeNode end

Base.broadcastable(node::AbstractSimulationMergerTreeNode) = Ref(node)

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

function first_progenitor end

"""
    first_progenitor(halo::AbstractHalo) -> Union{AbstractHalo,Nothing}
    first_progenitor(halonode::AbstractSimulationMergerTreeNode) -> Union{AbstractSimulationMergerTreeNode,Nothing}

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
first_progenitor(::AbstractSimulationMergerTreeNode)

function descendant end

"""
    descendant(halo::AbstractHalo) -> Union{AbstractHalo,Nothing}
    descendant(halonode::AbstractSimulationMergerTreeNode) -> Union{AbstractSimulationMergerTreeNode,Nothing}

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
descendant(::AbstractSimulationMergerTreeNode)

function next_progenitor_sibling end

"""
    next_progenitor_sibling(halo::AbstractHalo) -> Union{AbstractHalo,Nothing}
    next_progenitor_sibling(halonode::AbstractSimulationMergerTreeNode) -> Union{AbstractSimulationMergerTreeNode,Nothing}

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
next_progenitor_sibling(::AbstractSimulationMergerTreeNode)

# Throws for a node that is not among the progenitors of its descendant.
_throw_inconsistent_tree() = throw(
    ArgumentError("the merger tree is inconsistent: the node is not among the progenitors of its descendant"),
)

"""
    prev_progenitor_sibling(halo::AbstractHalo) -> Union{AbstractHalo,Nothing}
    prev_progenitor_sibling(halonode::AbstractSimulationMergerTreeNode) -> Union{AbstractSimulationMergerTreeNode,Nothing}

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
function prev_progenitor_sibling(node::AbstractSimulationMergerTreeNode)
    sibling_node = first_progenitor_sibling(node)
    isnothing(sibling_node) && return nothing # node has no descendant
    sibling_node == node && return nothing # node is the first sibling
    while true
        next_sibling_node = next_progenitor_sibling(sibling_node)
        isnothing(next_sibling_node) && _throw_inconsistent_tree()
        next_sibling_node == node && return sibling_node
        sibling_node = next_sibling_node
    end
end

"""
    first_progenitor_sibling(halo::AbstractHalo) -> Union{AbstractHalo,Nothing}
    first_progenitor_sibling(halonode::AbstractSimulationMergerTreeNode) -> Union{AbstractSimulationMergerTreeNode,Nothing}

Returns the first or main progenitor sibling of the halo, or `nothing` if it does not exist.

First progenitor sibling means the first progenitor of the descendant of the passed halo, i.e., the halo that the
passed halo merged into, or the passed halo itself if it is the first progenitor.
The sibling progenitor is not necessarily from the same snapshot as the passed halo.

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
function first_progenitor_sibling(node::AbstractSimulationMergerTreeNode)
    desc = descendant(node)
    isnothing(desc) && return nothing
    first = first_progenitor(desc)
    isnothing(first) && _throw_inconsistent_tree()
    return first
end


# The iterators over the relations of a merger tree node hold that node, and are shown as the calls that create them.
struct FirstProgenitors{N<:AbstractSimulationMergerTreeNode}
    node::N
    self::Bool
end

struct Descendants{N<:AbstractSimulationMergerTreeNode}
    node::N
    self::Bool
end

struct DirectProgenitors{N<:AbstractSimulationMergerTreeNode}
    node::N
end

struct ProgenitorSiblings{N<:AbstractSimulationMergerTreeNode}
    node::N
end

const NodeIterator{N} = Union{FirstProgenitors{N},Descendants{N},DirectProgenitors{N},ProgenitorSiblings{N}}

Base.eltype(::Type{<:NodeIterator{N}}) where {N} = N
Base.IteratorSize(::Type{<:NodeIterator}) = Base.SizeUnknown()

# The first node of the iterator, and the node that follows `node`.
_first_node(S::FirstProgenitors) = S.self ? S.node : first_progenitor(S.node)
_first_node(S::Descendants) = S.self ? S.node : descendant(S.node)
_first_node(S::DirectProgenitors) = first_progenitor(S.node)
_first_node(S::ProgenitorSiblings) = next_progenitor_sibling(S.node)
_next_node(::FirstProgenitors, node) = first_progenitor(node)
_next_node(::Descendants, node) = descendant(node)
_next_node(::Union{DirectProgenitors,ProgenitorSiblings}, node) = next_progenitor_sibling(node)

Base.iterate(S::NodeIterator, node=_first_node(S)) = isnothing(node) ? nothing : (node, _next_node(S, node))

_function_name(S::FirstProgenitors) = S.self ? "first_progenitors_and_self" : "first_progenitors"
_function_name(S::Descendants) = S.self ? "descendants_and_self" : "descendants"
_function_name(::DirectProgenitors) = "direct_progenitors"
_function_name(::ProgenitorSiblings) = "progenitor_siblings"

function Base.show(io::IO, S::NodeIterator)
    print(io, _function_name(S), "(")
    show(io, S.node)
    print(io, ")")
    return nothing
end

# Iterator over the halos or subhalos of the nodes of `nodes`, which iterates over relations of `halo`.
struct HaloRelations{H<:Union{Halo,Subhalo},I<:NodeIterator}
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
    print(io, _function_name(S.nodes), "(")
    show(io, S.halo)
    _print_snapshot(io, get_snapshot(S.halo))
    print(io, ")")
    return nothing
end

"""
    first_progenitors(halo::AbstractHalo)
    first_progenitors(halonode::AbstractSimulationMergerTreeNode)

Returns an iterator over the respective first progenitors of the passed halo back through the snapshots.

Note it is possible that snapshots are skipped from one halo to its progenitor due to halos not always
being identified in all snapshots.

Also see [`first_progenitors_and_self`](@ref).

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
first_progenitors(node::AbstractSimulationMergerTreeNode) = FirstProgenitors(node, false)

"""
    first_progenitors_and_self(halo::AbstractHalo)
    first_progenitors_and_self(halonode::AbstractSimulationMergerTreeNode)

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
first_progenitors_and_self(node::AbstractSimulationMergerTreeNode) = FirstProgenitors(node, true)


"""
    descendants(halo::AbstractHalo)
    descendants(halonode::AbstractSimulationMergerTreeNode)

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
descendants(node::AbstractSimulationMergerTreeNode) = Descendants(node, false)

"""
    descendants_and_self(halo::AbstractHalo)
    descendants_and_self(halonode::AbstractSimulationMergerTreeNode)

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
descendants_and_self(node::AbstractSimulationMergerTreeNode) = Descendants(node, true)

"""
    direct_progenitors(halo::AbstractHalo)
    direct_progenitors(halonode::AbstractSimulationMergerTreeNode)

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
direct_progenitors(node::AbstractSimulationMergerTreeNode) = DirectProgenitors(node)

"""
    progenitor_siblings(halo::AbstractHalo)
    progenitor_siblings(halonode::AbstractSimulationMergerTreeNode)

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
progenitor_siblings(node::AbstractSimulationMergerTreeNode) = ProgenitorSiblings(node)

"""
    main_branch(halo::AbstractHalo) -> Vector
    main_branch(halonode::AbstractSimulationMergerTreeNode) -> Vector

Returns a vector of the first progenitors of the passed halo, the halo, and its descendants, from the earliest to the
latest in time. Unlike [`first_progenitors`](@ref) and [`descendants`](@ref), which return lazy iterators,
`main_branch` traverses the whole branch of the merger tree when it is called.

If the halo merges into a halo that it is not the first progenitor of, the descendants are those of that halo.

Also see [`first_progenitors`](@ref) and [`descendants`](@ref).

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
main_branch(node::AbstractSimulationMergerTreeNode) =
    [reverse!(collect(first_progenitors(node))); node; collect(descendants(node))]
function main_branch(h::Union{Halo,Subhalo}; kwargs...)
    node = get_tree_node(h; kwargs...)::AbstractSimulationMergerTreeNode
    progenitors = collect(HaloRelations(h, first_progenitors(node)))
    return [reverse!(progenitors); h; collect(HaloRelations(h, descendants(node)))]
end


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
    @eval $func(h::Union{Halo,Subhalo}; kwargs...) =
        HaloRelations(h, $func(get_tree_node(h; kwargs...)::AbstractSimulationMergerTreeNode))
end


# Returns the element of `nodes` or `start` with the scale factor closest to that at redshift `z`. The iteration
# stops after the first element beyond `z`, as determined by `isbeyond(z_node, z)`.
# Returns the node of `start` and `nodes` whose scale factor is closest to the one at `z`, or `nothing` if `start` is
# already beyond `z`, i.e. `z` lies in the other direction of the tree.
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

# Returns the node in `nodes` at the snapshot with the given id, or `nothing`.
function _node_at(halonode::AbstractSimulationMergerTreeNode, nodes, snapid)
    snapshot = get_snapshot(get_simulation(get_snapshot(halonode)), snapid)
    for node in nodes
        snapshot == get_snapshot(node) && return node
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
