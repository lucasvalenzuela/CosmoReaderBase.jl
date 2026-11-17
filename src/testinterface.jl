"""
    CosmoReaderBase.test_interface(sim::AbstractCosmoSimulation; snapid, typeprops, haloid=nothing, subhaloid=nothing, haloprops=[:pos], subhaloprops=[:pos])

Tests that the simulation implements the interface of CosmoReaderBase, for use in the test suites of readers.

The method is defined when the standard library Test is loaded, e.g., with `using Test`.

The tests run in a `@testset` and use the snapshot `get_snapshot(sim, snapid)`. Particles are read for the
particle types and properties in `typeprops` (in the format of [`read_particles`](@ref)), to which the
properties `:id` and `:pos` are added. The halo and subhalo methods are tested for the halo with id `haloid` and
the subhalo with id `subhaloid` if these are given, with `haloprops` and `subhaloprops` as the properties read
with [`read_halos`](@ref) and [`read_subhalos`](@ref). If the simulation has a merger tree, it is tested for the
subhalo, which then has to be in the merger tree.

The particles of the halo are read from the snapshot, so a halo with few particles keeps the tests fast.

# Examples
```jldoctest; filter = r"Test Summary:[\\s\\S]*"
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> using Test

julia> CosmoReaderBase.test_interface(sim; snapid=2, typeprops=[:dm => [:mass]], haloid=1, subhaloid=1);
Test Summary:
```
"""
function test_interface end
