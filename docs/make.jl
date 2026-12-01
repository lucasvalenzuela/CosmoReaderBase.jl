using CosmoReaderBase
using Documenter
using DocumenterInterLinks

include("doctestsetup.jl")

links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "CosmoParticles" => "https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/",
    "MergerTreeInterface" => "https://lucasvalenzuela.github.io/MergerTreeInterface.jl/stable/",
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
