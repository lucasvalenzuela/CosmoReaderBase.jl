```@meta
CurrentModule = CosmoReaderBase
```

# CosmoReaderBase

[`CosmoReaderBase`](https://github.com/lucasvalenzuela/CosmoReaderBase.jl) provides an API for reading in
cosmological simulations and uses the [`CosmoParticles.jl`](https://github.com/lucasvalenzuela/CosmoParticles.jl)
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
