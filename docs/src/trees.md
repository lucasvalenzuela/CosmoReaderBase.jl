```@meta
CurrentModule = CosmoReaderBase
```

# Merger Trees

## Halo & Merger Tree Node Types

The merger tree nodes implement the interface of
[MergerTreeInterface](https://github.com/lucasvalenzuela/MergerTreeInterface.jl), whose functions to traverse the
merger tree, such as [`first_progenitor`](@extref MergerTreeInterface.first_progenitor) and
[`first_progenitors`](@extref MergerTreeInterface.first_progenitors), CosmoReaderBase reexports. The functions for
friends-of-friends groups, such as [`halos_in_fof`](@extref MergerTreeInterface.halos_in_fof), are available for
nodes of merger trees with friends-of-friends groups.

```@docs
AbstractMergerTree
get_simulation(::AbstractMergerTree)
AbstractSimulationMergerTreeNode
get_tree(::AbstractHalo)
get_tree(::AbstractSimulationMergerTreeNode)
get_snapshot(::AbstractSimulationMergerTreeNode)
get_snapshotid(::AbstractSimulationMergerTreeNode)
has_prop(::AbstractSimulationMergerTreeNode, prop)
read_prop(::AbstractSimulationMergerTreeNode, prop)
read_prop(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)
get_halo(::AbstractSimulationMergerTreeNode)
get_subhalo(::AbstractSimulationMergerTreeNode)
get_tree_node
has_tree_node
```

## Traversing

The functions take subhalos, halos, or merger tree nodes; the methods for nodes are documented in
[MergerTreeInterface](https://lucasvalenzuela.github.io/MergerTreeInterface.jl/stable/). In the default
implementation, the merger tree is a tree of subhalos: a halo stands for the node of its main subhalo, and the nodes
found from it are returned as the halos of their subhalos. Since several subhalos can belong to the same halo, the
progenitor siblings and direct progenitors of a halo can include the halo itself or the same halo more than once.
Readers whose merger trees have nodes for halos can implement [`get_halo(::AbstractSimulationMergerTreeNode)`](@ref)
and [`get_tree_node(::AbstractMergerTree, ::Halo)`](@ref) to change this (see the developer documentation below).

```@docs
first_progenitor(::Union{Halo,Subhalo})
first_progenitor_at
descendant(::Union{Halo,Subhalo})
descendant_at
next_progenitor_sibling(::Union{Halo,Subhalo})
prev_progenitor_sibling(::Union{Halo,Subhalo})
first_progenitor_sibling(::Union{Halo,Subhalo})
```

## Traverse Iteration

```@docs
first_progenitors(::Union{Halo,Subhalo})
first_progenitors_and_self(::Union{Halo,Subhalo})
descendants(::Union{Halo,Subhalo})
descendants_and_self(::Union{Halo,Subhalo})
direct_progenitors(::Union{Halo,Subhalo})
progenitor_siblings(::Union{Halo,Subhalo})
main_branch(::Union{Halo,Subhalo})
```

## Merger Trees in Columns

A merger tree can be read with [`read_tree`](@ref read_tree(::AbstractHalo, ::Any)) into a
[`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree), which holds only the requested relations,
properties, and IDs of its nodes, in the requested units, as vectors. Traversing it and getting the properties of
its nodes is type stable.

```@docs
read_tree(::AbstractHalo, ::Any)
CosmoReaderBase.SimulationColumnTree
```

## Developer documentation

In the default implementation, only subhalos are assumed to have equivalent halo nodes in a merger tree.
If this is not the case, [`get_halo(::AbstractSimulationMergerTreeNode)`](@ref) and
[`get_tree_node(::AbstractMergerTree, ::Halo)`](@ref) have to be implemented.

```@docs
read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Any)
read_prop_simunits(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)
convert_halonode_prop
```

Readers whose merger trees are read by a package that implements MergerTreeInterface, such as
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl), can wrap its nodes in a
[`SimulationMergerTreeNode`](@ref CosmoReaderBase.SimulationMergerTreeNode) (see [Implementing a Reader](@ref)).

```@docs
CosmoReaderBase.SimulationMergerTreeNode
```

The values that identify the subhalos in a merger tree, which `read_tree` reads with `ids=true`, are defined by the
reader of the tree:

```@docs
CosmoReaderBase.tree_subhalo_identifier_columns
CosmoReaderBase.get_tree_subhalo_identifiers
get_subhalo(::AbstractMergerTree, ::AbstractSnapshot, ::NamedTuple)
```

Readers can implement the method of `read_tree` that reads the columns for their merger trees, e.g., to read only the
requested data from the files, and convert the columns with `convert_halonode_props`:

```@docs
read_tree(::AbstractMergerTree, ::AbstractHalo, ::Tuple, ::Tuple, ::Tuple)
CosmoReaderBase.convert_halonode_props
```
