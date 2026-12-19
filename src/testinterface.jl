"""
    CosmoReaderBase.test_interface(sim::AbstractCosmoSimulation; snapshotid, typeprops, haloid=nothing, subhaloid=nothing, haloprops=Symbol[], subhaloprops=Symbol[], nodeprops=Symbol[], fof=false, cuboid_kwargs=(;))

Tests that the simulation implements the interface of CosmoReaderBase, for use in the test suites of readers.

The method is defined when the standard library Test is loaded, e.g., with `using Test`.

The tests run in a `@testset` and use the snapshot `get_snapshot(sim, snapshotid)`. Particles are read for the
particle types and properties in `typeprops` (in the format of [`read_particles`](@ref)), to which the
ID and position properties (see [`id_property`](@ref CosmoReaderBase.id_property) and
[`position_property`](@ref CosmoReaderBase.position_property)) are added. The halo and subhalo methods are tested
for the halo with id `haloid` and the subhalo with id `subhaloid` if these are given, with `haloprops` and
`subhaloprops` as the properties read with [`read_halos`](@ref) and [`read_subhalos`](@ref), to which the position
properties of the halos and subhalos are added. If the simulation has a merger tree, it is tested for the
subhalo, which then has to be in the merger tree, and the properties `nodeprops` of its merger tree node are read.
Merger tree nodes can name their properties differently from the subhalos and hold further ones. For the node of
the subhalo, the tests also check its snapshot ID and the values that identify its subhalo in the merger tree (see
[`get_tree_subhalo_identifiers`](@ref CosmoReaderBase.get_tree_subhalo_identifiers)), the conversion of its
properties by merger tree and snapshot ID (see
[`convert_halonode_prop`](@ref convert_halonode_prop(::Any, ::Any, ::AbstractMergerTree, ::Any))), and the
merger tree of [`read_tree`](@ref read_tree(::AbstractHalo, ::Any)) with the properties `nodeprops`, whose node of
the subhalo and properties in several units have to agree with those of the merger tree, as do the properties of
several nodes read at once, and the relations of all its nodes have to be those of the merger tree. The nodes of
the main branch within five steps of the subhalo and up to five direct progenitors of each, in the merger tree and
in the tree of `read_tree`, are tested with [`MergerTreeInterface.test_interface`](@extref), with `fof=true` for
merger trees whose nodes implement the functions for friends-of-friends groups, such as
[`first_halo_in_fof`](@extref MergerTreeInterface.first_halo_in_fof). The number of these nodes is independent of
the size of the merger tree, so the tests are fast also for large trees. The progenitor siblings are only reached
through [`next_progenitor_sibling`](@extref MergerTreeInterface.next_progenitor_sibling), so a subhalo that is
not the first progenitor of its descendant also tests that its descendant has it among its progenitors. Reading
particles in a cuboid is tested with each identifier of the position property (see
[`property_identifiers`](@ref CosmoReaderBase.property_identifiers)), with the keyword arguments
`cuboid_kwargs` of the reader passed to each [`read_particles_in_cuboid`](@ref).

For a [`CosmoSimulation`](@ref), [`particle_types`](@ref) and [`particle_properties`](@ref) have to include the
particle types and properties of `typeprops`; for other simulations, this part is recorded as skipped.

Besides the types and the presence of the returned values, including that particles are returned for exactly the
requested particle types, the tests check values that depend on a correct implementation: particle positions,
velocities, and halo and subhalo positions in the requested units (physical, comoving, unitful), with unitless IDs,
cuboids in the requested units, the box of a non-cosmological simulation in physical units equal to that in comoving
units, with unitful corners, and wrapped across the border of periodic boxes, the halo center
within the extent of the halo particles, new arrays from [`read_particle_ids`](@ref) and [`read_prop`](@ref), the
values of the halos and subhalos in [`read_halos`](@ref) and [`read_subhalos`](@ref) equal to their properties and in
the order of the requested IDs, and particles read by their IDs equal to those in the snapshot. The properties of
merger tree nodes are read but not compared with those of the subhalos, since a merger tree can store different
values.

The particles of the halo are read from the snapshot, so a halo with few particles keeps the tests fast.

The tests assume arguments for which they make sense: the first particle type of `typeprops` has particles in the
snapshot with unique IDs, and the halo has particles of each type in `typeprops`, with its center within the extent
of these particles. The tests cannot detect every error of a reader.

Each part of the interface is tested in its own `@testset`, so an error stops only the tests of that part. Parts that
are not tested, the halo without `haloid`, the subhalo without `subhaloid`, and the merger tree without `subhaloid` or
without a merger tree, are recorded as skipped tests, which the test summary counts as broken.

# Examples
```jldoctest; filter = r"(Test Summary:[\\s\\S]*)?"
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> using Test

julia> CosmoReaderBase.test_interface(sim; snapshotid=2, typeprops=[:dm => [:mass]], haloid=1, subhaloid=1);
Test Summary:
```
"""
function test_interface end
