```@meta
CurrentModule = CosmoReaderBase
```

# Simulation

A simulation of type [`CosmoSimulation`](@ref) will generally consist of the path it is
located at and of a configuration struct of type [`AbstractCosmoReaderConfig`](@ref), which typically contains the
information on the snapshot naming system, on the available particle types, and on the property names and units.
Different backends for concrete simulation types implement this API individually.

## General Simulations

```@docs
AbstractCosmoSimulation
CosmoReaderBase.get_name
has_tree
get_tree(::AbstractCosmoSimulation)
get_snapshot(::AbstractCosmoSimulation, snapshotid)
get_nearest_snapshot(::AbstractCosmoSimulation, ::Real)
get_nearest_snapshot(::AbstractCosmoSimulation)
get_first_snapshot
get_last_snapshot
snapshots
nsnapshots
cosmology(::AbstractCosmoSimulation)
isperiodic
is_cosmological
boxcorners(::AbstractCosmoSimulation)
boxlengths(::AbstractCosmoSimulation)
```

## Simulations with Configs

```@docs
CosmoSimulation
particle_types
particle_properties
halo_properties
subhalo_properties
```

## Snapshots

```@docs
AbstractSnapshot
get_simulation
get_snapshotid
prev_snapshot
next_snapshot
has_snapdata
has_subdata
CosmoParticles.redshift
scale_factor(::AbstractSnapshot)
lookback_time
simulation_time
cosmology(::AbstractSnapshot)
boxcorners(s::AbstractSnapshot)
boxlengths(::AbstractSnapshot)
```

## Developer documentation

Packages for specific simulation formats subtype [`AbstractCosmoSimulation`](@ref) or
[`AbstractCosmoReaderConfig`](@ref), and [`AbstractSnapshot`](@ref), and implement the methods listed in their
docstrings.

```@docs
AbstractCosmoReaderConfig
CosmoReaderBase.get_config
CosmoReaderBase.get_dir
CosmoReaderBase.simulation_time_isolated
```
