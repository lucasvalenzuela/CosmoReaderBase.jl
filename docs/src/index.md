```@meta
CurrentModule = CosmoReaderBase
```

# CosmoReaderBase

[`CosmoReaderBase`](https://github.com/lucasvalenzuela/CosmoReaderBase.jl) provides an API for reading in
simulations, cosmological or not, and uses the [`CosmoParticles.jl`](https://github.com/lucasvalenzuela/CosmoParticles.jl)
package for working with particle data.

## Implementing Packages

Currently, only [`GadgetReader.jl`](https://github.com/lucasvalenzuela/GadgetReader.jl) implements the API for
simulations written in the Gadget 2 format.

## Installation

This package is available through the public registry
[CosmoAnalysisRegistry](https://github.com/lucasvalenzuela/CosmoAnalysisRegistry). Add the registry
once per Julia installation, together with the General registry, which provides the dependencies:
```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(url="https://github.com/lucasvalenzuela/CosmoAnalysisRegistry")
```

The package requires Julia 1.12 or newer and can then be installed with:
```julia
Pkg.add("CosmoReaderBase")
```

## Usage

CosmoReaderBase defines the interface; a package for a specific simulation format, such as GadgetReader,
provides the simulation object. With a simulation `sim` loaded by such a package:
```julia
using CosmoReaderBase
using CosmoParticles: redshift

snapshot = get_nearest_snapshot(sim, 0.5)   # the snapshot closest to redshift 0.5
redshift(snapshot)

# dark matter and gas particles in comoving units
pc = read_particles(snapshot, [:dm => [:id, :pos, :mass], :gas => [:id, :mass]]; units=:comoving)
pc.dm.mass

# halo properties, and the particles within the virial radius of the first halo, centered on the halo
halos = read_halos(snapshot, [:mvir, :rvir])
halo = halos[1]                             # a Halo
read_prop(halo, :mvir; unitful=true)
read_particles!(halo, [:dm => [:pos, :mass]], :rvir; shift_to_center=true)
halo.dm.pos

# the main subhalo of the halo and its first progenitor at redshift 1, via the merger tree
subhalo = get_main_subhalo(halo)
first_progenitor_at(subhalo, 1.0)

# the merger tree of the subhalo in columns of the requested properties in physical units, traversed type-stably
tree = read_tree(subhalo, [:mvir]; ids=true)
node = get_tree_node(tree, subhalo)
[n.mvir for n in first_progenitors_and_self(node)]
```
