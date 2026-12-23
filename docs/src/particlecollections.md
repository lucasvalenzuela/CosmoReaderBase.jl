```@meta
CurrentModule = CosmoReaderBase
```

# Particle Collections

```@docs
AbstractSimulationParticleCollection
get_snapshot(pc::AbstractSimulationParticleCollection)
SimulationParticleCollection
SimulationParticleCollection(::Type{AP}, ::AS, ::AbstractDict=Dict{Symbol,Any}()) where {AP<:AbstractParticles,AS<:AbstractSnapshot}
SimulationParticleCollection(::AS, ::AbstractDict, ::Pair{Symbol,AP}, ::Pair{Symbol,AP}...,) where {AP<:AbstractParticles,AS<:AbstractSnapshot}
SimulationParticleCollection(::AS, ::AbstractDict, ::Particles, ::Particles...) where {AS<:AbstractSnapshot}
```

## Transformations

```@docs
CosmoParticles.translate_periodic
CosmoParticles.translate_periodic!
CosmoParticles.translate_periodic_to_center
CosmoParticles.translate_periodic_to_center!
Base.filter(::AbstractSimulationParticleCollection, ::CosmoParticles.AbstractCosmoGeometry)
```

## Halos and Subhalos

### Particle data

Any [`AbstractHalo`](@ref) contains the particles belonging to a halo and the corresponding snapshot.
A `Halo` can be created if its ID is known or from reading [`AbstractHalos`](@ref) from the simulation.
The particles of a [`Halo`](@ref) or [`Subhalo`](@ref) can be read in from a simulation with
[`read_particles!`](@ref).

```@docs
AbstractHalo
CosmoReaderBase.get_id
CosmoReaderBase.get_center
Halo
Halo(::Type{AP}, ::AS, ::T, props=Dict{Symbol,Any}()) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
Halo(::AS, ::T, ::Dict, ::Pair{Symbol,AP}, ::Pair{Symbol,AP}...) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
Halo(snapshot::AbstractSnapshot, id, props::Dict, p::Particles, ps::Particles...)
Subhalo
Subhalo(::Type{AP}, ::AS, ::T, props=Dict{Symbol,Any}()) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
Subhalo(::AS, ::T, ::Dict, ::Pair{Symbol,AP}, ::Pair{Symbol,AP}...) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
Subhalo(snapshot::AbstractSnapshot, id, props::Dict, p::Particles, ps::Particles...)
get_subhalos
get_halo(::Subhalo)
get_parent_subhalo
get_main_subhalo
is_main_subhalo
```

### Halo and subhalo properties

[`AbstractHalos`](@ref) are an
[`AbstractParticles`](@extref CosmoParticles.AbstractParticles) subtype to provide a
simple interface for reading and working with halo properties.
[`Halos`](@ref) and [`Subhalos`](@ref) can be obtained through [`read_halos`](@ref) and [`read_subhalos`](@ref).
While the particles of an individual halo
(e.g. DM or gas particles) cannot be saved in this type, a [`Halo`](@ref) or [`Subhalo`](@ref) is created when
indexing into an `AbstractHalos`, provided the property `id` is available:

```julia
halos::Halos
halo = halos[1]   # first Halo, into which particles can be read with read_particles!
halo isa Halo     # true
halos[begin] == halos[1] && halos[end] == halos[length(halos)]  # true
```

Additionally, iterating over `AbstractHalos` returns individual `AbstractHalo` objects, i.e., [`Halo`](@ref) or [`Subhalo`](@ref):

```julia
halos::Halos
for halo in halos
    halo isa Halo  # true
end
```

As for particles, `keys(halos)` and `eachindex(halos)` return the property names, not the indices of the halos.

```@docs
AbstractHalos
Halos
Halos(::AbstractSnapshot)
Subhalos
Subhalos(::AbstractSnapshot)
get_snapshot(::AbstractHalos)
CosmoParticles.redshift(::AbstractHalos)
```

## Developer documentation

The units the particles of a collection were read in with are recorded in the collection. Readers record them
with [`record_units!`](@ref CosmoReaderBase.record_units!) for the collections they return.

```@docs
CosmoReaderBase.get_units
CosmoReaderBase.record_units!
```
