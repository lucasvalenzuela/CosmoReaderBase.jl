```@meta
CurrentModule = CosmoReaderBase
```

# Merger Trees

## Halo & Merger Tree Node Types

```@docs
AbstractMergerTree
get_simulation(::AbstractMergerTree)
AbstractSimulationMergerTreeNode
get_tree(::AbstractHalo)
get_tree(::AbstractSimulationMergerTreeNode)
get_snapshot(::AbstractSimulationMergerTreeNode)
has_prop(::AbstractSimulationMergerTreeNode, prop)
read_prop(::AbstractSimulationMergerTreeNode, prop)
get_halo(::AbstractSimulationMergerTreeNode)
get_subhalo(::AbstractSimulationMergerTreeNode)
get_tree_node
```

## Traversing

The functions take subhalos, halos, or merger tree nodes. In the default implementation, the merger tree is a tree
of subhalos: a halo stands for the node of its main subhalo, and the nodes found from it are returned as the halos of
their subhalos. Since several subhalos can belong to the same halo, the progenitor siblings and direct progenitors of
a halo can include the halo itself or the same halo more than once. Readers whose merger trees have nodes for halos
can implement [`get_halo(::AbstractSimulationMergerTreeNode)`](@ref) and
[`get_tree_node(::AbstractMergerTree, ::Halo)`](@ref) to change this (see the developer documentation below).

```@docs
first_progenitor
first_progenitor_at
descendant
descendant_at
next_progenitor_sibling
prev_progenitor_sibling
first_progenitor_sibling
```

## Traverse Iteration

```@docs
first_progenitors
first_progenitors_and_self
descendants
descendants_and_self
direct_progenitors
progenitor_siblings
main_branch
```

## Developer documentation

In the default implementation, only subhalos are assumed to have equivalent halo nodes in a merger tree.
If this is not the case, [`get_halo(::AbstractSimulationMergerTreeNode)`](@ref) and [`get_tree_node(::AbstractMergerTree, ::Halo)`](@ref) have to
be implemented.

```@docs
read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Symbol)
convert_halonode_prop
```
