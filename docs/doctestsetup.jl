# Setup of the doctests, included by docs/make.jl and by the doctests in CI, so that both run with the same setup.
# The doctests use the mock simulation of the test suite, which implements the interface for a small periodic
# box with particles, halos, subhalos and a merger tree.
using Documenter: DocMeta
using CosmoReaderBase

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
