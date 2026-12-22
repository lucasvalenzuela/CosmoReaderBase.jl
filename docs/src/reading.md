```@meta
CurrentModule = CosmoReaderBase
```

# Reading

## Reading Particles

```@docs
read_particles
read_particles!
read_particle_ids
```

## Reading Halos

```@docs
read_prop(::AbstractHalo, ::Symbol)
has_prop(::AbstractHalo, ::Symbol)
read_halos
read_subhalos
```

## Developer documentation

The methods that readers implement are listed in [Implementing a Reader](@ref). Further predefined methods can also
be implemented to improve performance.

```@docs
CosmoReaderBase.read_particles_in_cuboid
CosmoReaderBase.reads_halo_particles
CosmoReaderBase.read_halo_particles
CosmoReaderBase.position_property
CosmoReaderBase.id_property
CosmoReaderBase.velocity_property
CosmoReaderBase.property_identifiers
read_prop_simunits(::AbstractHalo, ::Symbol)
convert_halo_prop
convert_particle_prop!
```
