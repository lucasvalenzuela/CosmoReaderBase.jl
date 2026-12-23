```@meta
CurrentModule = CosmoReaderBase
```

# Implementing a Reader

A reader is a package that implements the interface of CosmoReaderBase for a simulation format. It subtypes the
abstract types of CosmoReaderBase and implements the methods listed on this page. All other functions of
CosmoReaderBase, such as [`read_particles!`](@ref), [`simulation_time`](@ref), and the traversal of merger trees,
are defined in terms of these methods.

Users of a reader work with the types and functions of both CosmoReaderBase and
[CosmoParticles](https://github.com/lucasvalenzuela/CosmoParticles.jl), e.g., `redshift` and the geometries such as
`CosmoSphere`. A reader should therefore re-export both packages, e.g., with
[Reexport.jl](https://github.com/JuliaLang/Reexport.jl):

```julia
module MyReader

using Reexport
@reexport using CosmoReaderBase
@reexport using CosmoParticles

end
```

## Types

A reader defines subtypes of the following types:
- [`AbstractCosmoReaderConfig`](@ref) for the configuration of the simulation, which is then a
  [`CosmoSimulation`](@ref) with that configuration, or alternatively [`AbstractCosmoSimulation`](@ref) for the
  simulation
- [`AbstractSnapshot`](@ref) for the snapshots
- [`AbstractMergerTree`](@ref) and [`AbstractSimulationMergerTreeNode`](@ref) for the merger tree and its nodes,
  if the simulation has a merger tree; alternatively, the nodes can be
  [`SimulationMergerTreeNode`](@ref CosmoReaderBase.SimulationMergerTreeNode)s (see
  [Methods for merger trees](@ref))

Particles are read into a [`SimulationParticleCollection`](@ref), and halos and subhalos are represented by
[`Halo`](@ref) and [`Subhalo`](@ref) with the snapshot type of the reader as their first type parameter.

## Methods

Functions with keyword arguments in the tables have to accept them with the given defaults. The keywords `units`
and `unitful` select the units of the returned values, see [`read_particles(::AbstractSnapshot)`](@ref). Where
the tables list them without defaults, their defaults are `units::Symbol=:physical` and `unitful::Bool=false`,
unless the notes say that they have none. Methods can accept further keyword arguments, such as
`verbose::Bool=false`.

Properties with unknown units can be returned as they are stored: [`convert_sim_to`](@ref) does not convert a
property without an entry in `simunits` from simulation units and adds no unit to it, also with `unitful=true`.

### Methods for simulations

The methods that return snapshots can take reader-specific keyword arguments, e.g., to select which files of the
simulation output to read. The default methods of `get_nearest_snapshot` pass their keyword arguments on to
`snapshots`.

| Method                                                    | Keyword arguments                         | Notes                               |
|:----------------------------------------------------------|:------------------------------------------|:------------------------------------|
| [`get_name(sim)`](@ref get_name)                          |                                           |                                     |
| [`is_cosmological(sim)`](@ref is_cosmological)            |                                           |                                     |
| [`isperiodic(sim)`](@ref isperiodic)                      |                                           |                                     |
| [`cosmology(sim)`](@ref cosmology(::AbstractCosmoSimulation)) |                                       | for cosmological simulations        |
| [`boxcorners(sim)`](@ref boxcorners(::AbstractCosmoSimulation)) | `units=:comoving`, `unitful=false`  | `units=:physical` only if not cosmological |
| [`get_snapshot(sim, snapshotid)`](@ref get_snapshot(::AbstractCosmoSimulation, snapshotid)) | reader-specific |                         |
| [`get_nearest_snapshot(sim, z)`](@ref get_nearest_snapshot(::AbstractCosmoSimulation, ::Real)) | reader-specific | optional for performance |
| [`get_nearest_snapshot(sim; time)`](@ref get_nearest_snapshot(::AbstractCosmoSimulation)) | `units`, reader-specific | optional for performance |
| [`get_first_snapshot(sim)`](@ref get_first_snapshot)      | reader-specific                           |                                     |
| [`get_last_snapshot(sim)`](@ref get_last_snapshot)        | reader-specific                           |                                     |
| [`snapshots(sim)`](@ref snapshots)                        | `rev=false`, reader-specific              | in chronological order              |
| [`nsnapshots(sim)`](@ref nsnapshots)                      | reader-specific                           | optional for performance            |
| [`has_tree(sim)`](@ref has_tree)                          |                                           | defaults to `false`                 |
| [`get_tree(sim)`](@ref get_tree(::AbstractCosmoSimulation)) | reader-specific                         | if the simulation has a merger tree |
| [`particle_types(config)`](@ref particle_types)           |                                           | for [`CosmoSimulation`](@ref)s      |
| [`particle_properties(config)`](@ref particle_properties) |                                           | for [`CosmoSimulation`](@ref)s      |
| [`halo_properties(config)`](@ref halo_properties)         |                                           | for [`CosmoSimulation`](@ref)s      |
| [`subhalo_properties(config)`](@ref subhalo_properties)   |                                           | for [`CosmoSimulation`](@ref)s      |
| [`get_config(sim)`](@ref get_config), [`get_dir(sim)`](@ref get_dir) |                                | defaults only for [`CosmoSimulation`](@ref)s |

### Methods for snapshots

Snapshot types that define [`==`](@extref Base.:(==)) also have to define a matching [`hash`](@extref Base.hash),
since the equality and hashing of particle collections, halos, and halo lists use those of their snapshots.

| Method                                                      | Keyword arguments                   | Notes                                |
|:------------------------------------------------------------|:------------------------------------|:-------------------------------------|
| [`prev_snapshot(snapshot)`](@ref prev_snapshot)             | reader-specific                     | `nothing` for the first snapshot     |
| [`next_snapshot(snapshot)`](@ref next_snapshot)             | reader-specific                     | `nothing` for the last snapshot      |
| [`has_snapdata(snapshot)`](@ref has_snapdata), [`has_subdata(snapshot)`](@ref has_subdata) |      | optional; if snapshots can be without particles or halos |
| [`redshift(snapshot)`](@ref CosmoParticles.redshift)        |                                     | for cosmological simulations         |
| [`simulation_time_isolated(snapshot)`](@ref simulation_time_isolated) | `units`, `unitful`        | for non-cosmological simulations     |
| [`position_property(snapshot, T)`](@ref CosmoReaderBase.position_property) |                      | defaults to `:pos`                   |
| [`id_property(snapshot, T)`](@ref CosmoReaderBase.id_property)  |                                     | defaults to `:id`                    |
| [`velocity_property(snapshot, T)`](@ref CosmoReaderBase.velocity_property) |                      | defaults to `:vel`                   |
| [`property_identifiers(snapshot, prop, T)`](@ref CosmoReaderBase.property_identifiers) |          | defaults to `[prop]`; for positions and IDs with several identifiers |
| [`get_simulation(snapshot)`](@ref get_simulation), [`get_snapshotid(snapshot)`](@ref get_snapshotid) | | if `sim` and `id` are not fields; the snapshot IDs have to increase with time |

### Methods for particles

The collections returned by these methods record their units with
[`record_units!`](@ref CosmoReaderBase.record_units!). With `typeprops`, they hold exactly the requested particle
types and at least the requested properties. Readers may return further properties, such as the ID or position
property used to select the particles by their IDs or within a cuboid, but no further particle types.

| Method                                                                        | Keyword arguments                              |
|:------------------------------------------------------------------------------|:-----------------------------------------------|
| [`read_particles(snapshot)`](@ref read_particles(::AbstractSnapshot))         | `units`, `unitful`                             |
| `read_particles(snapshot, type::Symbol)`                                      | `units`, `unitful`                             |
| `read_particles(snapshot, typeprops)`                                         | `units`, `unitful`                             |
| [`read_particles(snapshot, typeprops, ids)`](@ref read_particles(::AbstractSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractVector)) | `units`, `unitful`; the particles can be in any order |
| [`read_particles_in_cuboid(snapshot, typeprops, lowerleft, upperright)`](@ref read_particles_in_cuboid) | `units`, `unitful`, `shift_to_center=false` |

If the particles of a halo can be read without searching the snapshot for their IDs, e.g., since they are consecutive
in the files, readers can also implement the following methods, which [`read_particles!`](@ref) then uses:

| Method                                                                        | Keyword arguments    | Notes          |
|:------------------------------------------------------------------------------|:---------------------|:---------------|
| [`reads_halo_particles(snapshot)`](@ref CosmoReaderBase.reads_halo_particles) |                      | returns `true` |
| [`read_halo_particles(halo, typeprops)`](@ref CosmoReaderBase.read_halo_particles) | `units`, `unitful` | for `Halo`s and `Subhalo`s, without defaults |

### Methods for halos and subhalos

The [`Halos`](@ref) and [`Subhalos`](@ref) returned by `read_halos` and `read_subhalos` hold the ID property (see
[`id_property`](@ref CosmoReaderBase.id_property)) also if it is not requested, since indexing them requires it.

| Method                                                                         | Keyword arguments  | Notes                                    |
|:-------------------------------------------------------------------------------|:-------------------|:-----------------------------------------|
| [`read_halos(snapshot, props[, ids])`](@ref read_halos)                        | `units`, `unitful` | with `ids`, in the order of `ids`        |
| [`read_subhalos(snapshot, props[, ids])`](@ref read_subhalos)                  | `units`, `unitful` | with `ids`, in the order of `ids`        |
| [`read_particle_ids(halo)`](@ref read_particle_ids)                            |                    | for `Halo`s and `Subhalo`s; returns a new array on each call |
| [`has_prop(halo, prop)`](@ref has_prop(::AbstractHalo, ::Symbol))              |                    | for `Halo`s and `Subhalo`s               |
| [`read_prop_simunits(halo, prop)`](@ref read_prop_simunits(::AbstractHalo, ::Symbol)) | reader-specific | for `Halo`s and `Subhalo`s; receives the further keyword arguments of `read_prop` |
| [`convert_halo_prop(val, prop, halo)`](@ref convert_halo_prop)                 | `units`, `unitful` | for `Halo`s and `Subhalo`s, without defaults |
| [`get_subhalos(halo)`](@ref get_subhalos)                                      |                    |                                          |
| [`get_main_subhalo(halo)`](@ref get_main_subhalo)                              |                    |                                          |
| [`get_halo(subhalo)`](@ref get_halo(::Subhalo))                                |                    |                                          |
| [`get_parent_subhalo(subhalo)`](@ref get_parent_subhalo)                       |                    | returns `nothing` for formats without parent subhalos |

### Methods for merger trees

Merger tree nodes implement the interface of
[MergerTreeInterface](https://github.com/lucasvalenzuela/MergerTreeInterface.jl) (see
[`MergerTreeInterface.AbstractMergerTreeNode`](@extref)), whose functions CosmoReaderBase reexports, and the methods
of CosmoReaderBase for nodes.

Each reader implements these methods, for its concrete merger tree and node types rather than for
`AbstractMergerTree{<:MySimulation}`, which also includes the
[`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree)s of the simulation:

| Method | Keyword arguments | Notes |
|:-------|:------------------|:------|
| [`get_tree_node(tree, subhalo)`](@ref get_tree_node(::AbstractMergerTree, ::Subhalo)) | | |
| [`get_snapshotid(node)`](@ref get_snapshotid(::AbstractSimulationMergerTreeNode)) | | |
| [`get_tree_subhalo_identifiers(node)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers) | | e.g., `(; subhaloid=node.subhaloid)`; [`get_subhalo(node)`](@ref get_subhalo) is derived from it |
| [`first_progenitor(node)`](@extref MergerTreeInterface.first_progenitor), [`descendant(node)`](@extref MergerTreeInterface.descendant), [`next_progenitor_sibling(node)`](@extref MergerTreeInterface.next_progenitor_sibling) | | inferred as `Union{Nothing,typeof(node)}` |
| [`has_prop(node, prop)`](@ref has_prop(::AbstractSimulationMergerTreeNode, prop)) | | |
| [`read_prop_simunits(node, prop)`](@ref read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Any)) | | |
| [`convert_halonode_prop(val, prop, tree, snapshotid)`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any)) | `units`, `unitful` | without defaults; for the value of a node and for the values of several nodes at the snapshot; multiplies by a number that depends on the snapshot |
| [`==`](@extref Base.:(==)), [`hash`](@extref Base.hash) | | if `===` does not identify the nodes of the same halo |
| [`get_simulation(tree)`](@ref get_simulation(::AbstractMergerTree)) | | if `simulation` is not a field |
| [`get_tree(node)`](@ref get_tree(::AbstractSimulationMergerTreeNode)) | | if `tree` is not a field |

Some merger trees need further methods:

| Method | Notes |
|:-------|:------|
| [`first_halo_in_fof(node)`](@extref MergerTreeInterface.first_halo_in_fof), [`next_halo_in_fof(node)`](@extref MergerTreeInterface.next_halo_in_fof) | if the tree has friends-of-friends groups |
| [`nodes_in_tree(node)`](@extref MergerTreeInterface.nodes_in_tree) | if a tree holds halos that are not connected through descendants and progenitors, e.g., several roots in a friends-of-friends group |
| [`has_tree_node(tree, subhalo)`](@ref has_tree_node) | whether the tree has a node of the subhalo; needed for `has_tree_node(halo)` |
| [`get_tree_node(tree, halo)`](@ref get_tree_node(::AbstractMergerTree, ::Halo)), [`get_halo(node)`](@ref get_halo(::AbstractSimulationMergerTreeNode)) | if the tree represents `Halo`s |
| [`tree_subhalo_identifier_columns(tree)`](@ref CosmoReaderBase.tree_subhalo_identifier_columns), [`get_tree_subhalo_identifiers(tree, subhalo)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers), [`get_subhalo(tree, snapshot, tree_subhalo_identifiers)`](@ref get_subhalo(::AbstractMergerTree, ::AbstractSnapshot, ::NamedTuple)) | if the tree identifies subhalos by values other than their IDs |

The methods that identify subhalos have to agree with each other: the names of the values of
`get_tree_subhalo_identifiers` are those of `tree_subhalo_identifier_columns(tree)`, the values for a node are those
for its subhalo, and `get_subhalo(tree, snapshot, tree_subhalo_identifiers)` returns the subhalo of the values.
[`test_interface`](@ref CosmoReaderBase.test_interface) checks this for a node, since the trees of
[`read_tree`](@ref read_tree(::AbstractHalo, ::Any)) do not check it for each node.

Readers can implement further methods for performance:

| Method | Keyword arguments | Notes |
|:-------|:------------------|:------|
| [`get_snapshot(node)`](@ref get_snapshot(::AbstractSimulationMergerTreeNode)) | | e.g., if the node holds its snapshot |
| [`get_subhalo(node)`](@ref get_subhalo) | | e.g., if the node holds its subhalo |
| [`read_prop_simunits(nodes, prop)`](@ref read_prop_simunits(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)) | | to read the values of several nodes with a type-stable loop |
| [`read_tree(tree, halo, relations, propnames, idnames)`](@ref read_tree(::AbstractMergerTree, ::AbstractHalo, ::Tuple, ::Tuple, ::Tuple)) | `units`, `unitful` | without defaults; to read only the requested data from the files, e.g., with [`convert_halonode_props`](@ref CosmoReaderBase.convert_halonode_props); returns a [`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree) |

A merger tree that a package reads which implements MergerTreeInterface itself, e.g.,
[LHaloTreeReader](https://github.com/lucasvalenzuela/LHaloTreeReader.jl), can use
[`SimulationMergerTreeNode`](@ref CosmoReaderBase.SimulationMergerTreeNode) for its nodes, which holds the merger
tree of the reader and a node of the package. Its relations, `==`, `hash`, and `get_tree` are defined; the
relations, the iterators over related nodes, `main_branch`, and `nodes_in_tree` are those of the wrapped node, so
the package's specialized methods for its nodes apply. The reader implements, for its tree type `T` and its nodes `SimulationMergerTreeNode{<:T}`:

| Method | Keyword arguments | Notes |
|:-------|:------------------|:------|
| [`get_tree_node(tree, subhalo)`](@ref get_tree_node(::AbstractMergerTree, ::Subhalo)) | | |
| [`get_snapshotid(node)`](@ref get_snapshotid(::AbstractSimulationMergerTreeNode)) | | e.g., from the property of the wrapped node, `node.snapnum` |
| [`get_tree_subhalo_identifiers(node)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers) | | e.g., from the properties of the wrapped node |
| [`has_prop(node, prop)`](@ref has_prop(::AbstractSimulationMergerTreeNode, prop)) | | |
| [`read_prop_simunits(node, prop)`](@ref read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Any)) | | |
| [`convert_halonode_prop(val, prop, tree, snapshotid)`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any)) | `units`, `unitful` | without defaults |
| [`get_simulation(tree)`](@ref get_simulation(::AbstractMergerTree)) | | if `simulation` is not a field |

The snapshot of a `SimulationMergerTreeNode` is constructed from its snapshot ID when it is requested. The methods
for friends-of-friends groups, halos, and the identification of subhalos above apply to these nodes as well.

The functions that MergerTreeInterface defines in terms of these, such as
[`prev_progenitor_sibling`](@extref MergerTreeInterface.prev_progenitor_sibling) and
[`main_branch`](@extref MergerTreeInterface.main_branch), can be specialized for performance, as can
[`first_progenitor_at`](@ref) and [`descendant_at`](@ref).

## Testing a reader

[`test_interface`](@ref CosmoReaderBase.test_interface) tests the methods of a reader for one of its simulations,
e.g., in the test suite of the reader:

```julia
using MyReader
using Test

@testset "MyReader" begin
    sim = MySimulation("path/to/simulation")
    CosmoReaderBase.test_interface(sim; snapshotid=10, typeprops=[:dm => [:mass]], haloid=1, subhaloid=1)
end
```

For a merger tree with friends-of-friends groups, `fof=true` also tests
[`first_halo_in_fof`](@extref MergerTreeInterface.first_halo_in_fof) and
[`next_halo_in_fof`](@extref MergerTreeInterface.next_halo_in_fof).

```@docs
CosmoReaderBase.test_interface
```

## Updating a reader from version 0.5

A reader for a non-cosmological simulation has to accept `units=:physical` in
[`boxcorners(sim)`](@ref boxcorners(::AbstractCosmoSimulation)), where it gives the same values as
`units=:comoving`. [`test_interface`](@ref CosmoReaderBase.test_interface) tests this. Readers of cosmological
simulations need no change.

## Updating a reader from version 0.4

A reader written for version 0.4 of CosmoReaderBase needs the following changes for version 0.5.

- Implement [`get_snapshotid(node)`](@ref get_snapshotid(::AbstractSimulationMergerTreeNode)) for the merger tree
  nodes. The snapshot IDs have to increase with time, which the functions that find nodes at a snapshot ID rely
  on. [`get_snapshot(node)`](@ref get_snapshot(::AbstractSimulationMergerTreeNode)) is derived from it and no
  longer returns `node.snapshot` by default; nodes that hold their snapshots can implement it to return them.
- Implement [`get_tree_subhalo_identifiers(node)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers) for the
  merger tree nodes, e.g., `(; subhaloid=node.subhaloid)`. [`get_subhalo(node)`](@ref get_subhalo) is derived from
  it, and nodes that hold their subhalos can implement it to return them.
- Implement [`convert_halonode_prop(val, prop, tree, snapshotid; units, unitful)`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any))
  for the merger tree instead of `convert_halonode_prop(val, prop, node; units, unitful)`, which no longer exists.
  It converts the values of a node or of several nodes at the snapshot, given as a vector for a scalar property and
  as a matrix with one column per node for a vector property, by multiplying them by a number. It is also called
  with the value `1` for any property, to find this number. The values of several nodes, e.g., of
  [`read_prop(nodes, prop)`](@ref read_prop(::AbstractVector{<:AbstractSimulationMergerTreeNode}, prop)) and
  [`read_tree`](@ref read_tree(::AbstractHalo, ::Any)), are read with
  [`read_prop_simunits`](@ref read_prop_simunits(::AbstractSimulationMergerTreeNode, ::Any)) and converted with this
  method, not with methods of `read_prop` that a reader implements for its nodes.
- Pass the snapshot ID to [`test_interface`](@ref CosmoReaderBase.test_interface),
  [`first_progenitor_at`](@ref), and [`descendant_at`](@ref) as the keyword argument `snapshotid` instead of
  `snapid`. `test_interface` also tests the snapshot IDs and the identification of the subhalos of the nodes, the
  conversion by merger tree and snapshot ID, and the merger trees of
  [`read_tree`](@ref read_tree(::AbstractHalo, ::Any)).
- Implement the methods of a reader for its concrete merger tree types: methods for
  `AbstractMergerTree{<:MySimulation}` also apply to the [`SimulationColumnTree`](@ref CosmoReaderBase.SimulationColumnTree)s
  of the simulation.
- `read_tree`, `nodes_in_tree`, and `ColumnTree` of MergerTreeInterface are exported, which conflicts with other
  exported functions of these names, e.g., `read_tree` of earlier versions of LHaloTreeReader.
- For merger trees that identify subhalos by values other than their IDs, implement
  [`tree_subhalo_identifier_columns`](@ref CosmoReaderBase.tree_subhalo_identifier_columns),
  [`get_tree_subhalo_identifiers(tree, subhalo)`](@ref CosmoReaderBase.get_tree_subhalo_identifiers), and
  [`get_subhalo(tree, snapshot, tree_subhalo_identifiers)`](@ref get_subhalo(::AbstractMergerTree, ::AbstractSnapshot, ::NamedTuple)).
- Readers whose merger trees are read by another package that implements MergerTreeInterface can wrap its nodes in
  [`SimulationMergerTreeNode`](@ref CosmoReaderBase.SimulationMergerTreeNode).

## Updating a reader from version 0.3

A reader written for version 0.3 of CosmoReaderBase needs the following changes for version 0.4, which implements
the merger trees with [MergerTreeInterface](https://github.com/lucasvalenzuela/MergerTreeInterface.jl).

- Subtype [`AbstractSimulationMergerTreeNode`](@ref) for the merger tree nodes, the former
  `CosmoReaderBase.AbstractMergerTreeNode`. `CosmoReaderBase.AbstractMergerTreeNode` no longer exists.
- Return nodes of the same type as the passed node from
  [`first_progenitor`](@extref MergerTreeInterface.first_progenitor),
  [`descendant`](@extref MergerTreeInterface.descendant), and
  [`next_progenitor_sibling`](@extref MergerTreeInterface.next_progenitor_sibling), with return types that are
  inferred as `Union{Nothing,typeof(node)}`. CosmoReaderBase reexports these functions from MergerTreeInterface, so
  methods defined for `CosmoReaderBase.first_progenitor` and the others need no change.
- Implement [`==`](@extref Base.:(==)) and [`hash`](@extref Base.hash) for the nodes if `===` does not identify the
  nodes of the same halo.
- Implement [`first_halo_in_fof`](@extref MergerTreeInterface.first_halo_in_fof) and
  [`next_halo_in_fof`](@extref MergerTreeInterface.next_halo_in_fof) for merger trees with friends-of-friends
  groups, and test them with `fof=true` in [`test_interface`](@ref CosmoReaderBase.test_interface).
- Expect an `ErrorException` instead of an `ArgumentError` from the traversal functions for inconsistent merger
  trees, e.g., in the tests of the reader.
- Pass a `subhaloid` to [`test_interface`](@ref CosmoReaderBase.test_interface) whose subhalo is not the first
  progenitor of its descendant, so that the progenitor siblings are tested. `test_interface` now tests the merger
  tree with [`MergerTreeInterface.test_interface`](@extref), which also checks the inferred return types and `==`.

## Updating a reader from version 0.2

A reader written for version 0.2 of CosmoReaderBase needs the following changes for version 0.3. The other methods
are described in the tables above.

- Implement [`get_parent_subhalo`](@ref), returning `nothing` for formats without parent subhalos. It no longer has
  a default method.
- Implement [`particle_types(config)`](@ref particle_types) for [`CosmoSimulation`](@ref)s, like
  [`particle_properties`](@ref).
- Implement [`has_prop(halo, prop)`](@ref has_prop(::AbstractHalo, ::Symbol)) for `Halo`s and `Subhalo`s.
- Implement [`get_tree(sim)`](@ref get_tree(::AbstractCosmoSimulation)) for simulations with a merger tree; it has
  no default method that returns `nothing`. Simulations without a merger tree keep the default `has_tree(sim) = false`.
- Record the units of the particle collections returned by the methods for particles with
  [`record_units!`](@ref CosmoReaderBase.record_units!).
- Return exactly the requested particle types. Further properties may be returned and are kept.
- Return the halos and subhalos read by their IDs in the order of the IDs, holding the ID property.
- Return a new array from [`read_particle_ids`](@ref) on each call.
- Accept `units` and `unitful` as keyword arguments without defaults in
  [`convert_halo_prop`](@ref) and [`convert_halonode_prop`](@ref).
- Index a [`PropertyConfig`](@ref CosmoReaderBase.ConfigManager.PropertyConfig) only with `Symbol` identifiers. For the
  names in the simulation output, use [`hasname`](@ref CosmoReaderBase.ConfigManager.hasname) and
  [`propertyidentifier`](@ref CosmoReaderBase.ConfigManager.propertyidentifier).
- Implement [`position_property`](@ref CosmoReaderBase.position_property),
  [`id_property`](@ref CosmoReaderBase.id_property), [`velocity_property`](@ref CosmoReaderBase.velocity_property), and
  [`property_identifiers`](@ref CosmoReaderBase.property_identifiers) if the positions, IDs, or velocities are not
  called `:pos`, `:id`, and `:vel`, or have several identifiers.
- Run [`test_interface`](@ref CosmoReaderBase.test_interface) in the test suite of the reader, which checks most of
  these points.
