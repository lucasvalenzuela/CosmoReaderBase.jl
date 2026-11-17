using CosmoReaderBase
using Documenter
using DocumenterInterLinks

# The doctests use the mock simulation of the test suite, which implements the interface for a small periodic
# box with particles, halos, subhalos and a merger tree.
DocMeta.setdocmeta!(
    CosmoReaderBase,
    :DocTestSetup,
    quote
        using CosmoReaderBase, CosmoParticles, Unitful, UnitfulAstro
        Base.include(@__MODULE__, joinpath(pkgdir(CosmoReaderBase), "test", "mocksims.jl"))
        using .MockSims: mocksim
        sim = mocksim()
    end;
    recursive=true,
)

links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "CosmoParticles" => "https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/",
    "NamedRowArrays" => "https://lucasvalenzuela.github.io/NamedRowArrays.jl/stable/",
)

makedocs(;
    plugins=[links],
    modules=[CosmoReaderBase],
    authors="Lucas Valenzuela",
    sitename="CosmoReaderBase.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://lucasvalenzuela.github.io/CosmoReaderBase.jl",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Quick Start" => "quickstart.md",
        "Simulation" => "simulation.md",
        "Particle Collections" => "particlecollections.md",
        "Reading" => "reading.md",
        "Merger Trees" => "trees.md",
        "Implementing a Reader" => "implementing.md",
        "Utils" => "configutils.md",
    ],
)

deploydocs(; repo="github.com/lucasvalenzuela/CosmoReaderBase.jl", devbranch="main")
