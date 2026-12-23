"""
Minimal implementation of the CosmoReaderBase interface for the tests.

`mocksim()` is a periodic cosmological box with three snapshots at the redshifts `REDSHIFTS`, halos,
subhalos, and a merger tree; `mocksim(; cosmological=false)` is a non-cosmological simulation with the same data. The
keyword arguments `posprop`, `idprop`, `halo_posprop`, and `halo_idprop` of `mocksim` rename the positions and IDs of
the particles and of the halos and subhalos, and `velprop` names the velocity property, which can also be named
`:Velocities`; renamed particle positions are mirrored at the box center. With `keepselection=true`, reading particles
by their IDs or within a cuboid also returns the IDs or positions used for the selection if they are not requested,
and `extraprop=true` makes reading particles by their IDs or within a cuboid also return the property `:flag` for each
particle type, which readers are allowed to do as well. With `halo_particles=true`, the particles of halos are read with
`read_halo_particles`, whose calls are counted in `HALO_PARTICLE_READS`. With `float32box=true`, the box corners are `Float32` arrays.
The particle positions and IDs can also be read as `:Coordinates` and `:ParticleIDs`, and the halo and subhalo IDs as
`:HaloID`. Simulation units are `kpc/h` for lengths, `M⊙/h` for masses, and `km/s` for velocities, as in GADGET;
comoving lengths are in `kpc`.

The keyword argument `defect` of `mocksim` breaks one part of the implementation, for the tests of `test_interface`:
- `:units`: `read_particles` returns the values in simulation units, whatever units are requested.
- `:nowrap`: `read_particles_in_cuboid` does not wrap the positions in periodic boxes.
- `:cuboid_units`: `read_particles_in_cuboid` reads the positions in physical units, whatever units are requested.
- `:halo_center`: the halo and subhalo positions are in comoving units, whatever units are requested.
- `:cached_halo_prop`: `convert_halo_prop` returns the passed array for `units=:sim`.
- `:halo_ids`: `read_particle_ids` of halos throws an error.
- `:notree`: the simulation has no merger tree, and `get_tree` throws an `ArgumentError`.
- `:ids_ignored`: `read_particles` with IDs returns all particles if the ID property is not requested.
- `:halo_order`: `read_halos` and `read_subhalos` return the halos with the given IDs in ascending order of the IDs.
- `:halos_misaligned`: `read_halos` and `read_subhalos` return the values in reverse order of the IDs.
- `:tree_siblings`: `next_progenitor_sibling` returns `nothing`, which makes the merger tree inconsistent.
- `:no_first_progenitor`: `first_progenitor` returns `nothing`, which makes the merger tree inconsistent.
- `:tree_cycle`: the first progenitor of subhalo 1 at the first snapshot is subhalo 1 at the last snapshot, so that
  the chain of first progenitors does not end.
- `:node_props`: `convert_halonode_prop` throws an error.
- `:velocity_property`: `velocity_property` returns a property that the particle data does not hold.
- `:extratype`: `read_particles` with IDs and `read_particles_in_cuboid` also return the particle type `:extra`.
- `:box_physical`: `boxcorners` of a non-cosmological simulation throws an error for `units=:physical`.
- `:halo_particles`: `read_halo_particles` returns all particles of the snapshot.
- `:property_tables`: `particle_types` and `particle_properties` lack the dark matter and its mass.

With `wrapped=true`, the nodes of the merger tree are `SimulationMergerTreeNode`s that wrap the nodes of a separate
implementation of MergerTreeInterface, whose friends-of-friends groups are the subhalos of the same halo. The tree
identifies the subhalos by `filenr`, which is 0, and `subhalo_index`, the subhalo ID minus 1, as merger trees of
L-HaloTree do. The defects of the merger tree do not apply to them.
"""
module MockSims

using CosmoReaderBase
using CosmoReaderBase: AbstractHalo, AbstractMergerTree, AbstractSimulationMergerTreeNode, SnapParams
using CosmoReaderBase.ConfigManager: ConfigManager, PropertyConfig, add_property!
using CosmoParticles
using MergerTreeInterface: MergerTreeInterface
using Cosmology: Cosmology
using Unitful
using UnitfulAstro

const CRB = CosmoReaderBase

export mocksim,
    MockSnapshot,
    MockTree,
    MockNode,
    WrappedMockTree,
    InnerNode,
    H0,
    REDSHIFTS,
    BOX,
    baresim,
    BareSnapshot,
    BareNode,
    BareTree

const H0 = 0.5
const BOX = 100.0
const REDSHIFTS = [2.0, 1.0, 0.0]
const TIMES = [1.0, 2.0, 3.0]

const SIMUNITS = Dict{Symbol,Tuple}(
    :pos => (p -> 1 / p.h0, u"kpc"),
    :vel => (nothing, u"km/s"),
    :mass => (p -> 1 / p.h0, u"Msun"),
    :mvir => (p -> 1 / p.h0, u"Msun"),
    :msub => (p -> 1 / p.h0, u"Msun"),
    :rvir => (p -> 1 / p.h0, u"kpc"),
)
const PROPEXP = Dict(:pos => 1, :vel => 1, :rvir => 1)

# particle data in simulation units; the particles are not sorted by their IDs
const PARTICLES = Dict(
    :dm => Dict(
        :id => [2, 6, 1, 5, 3, 4],
        :pos => [
            99.0 80.0 2.0 50.0 3.0 50.0
            50.0 20.0 50.0 52.0 50.0 50.0
            50.0 20.0 50.0 50.0 50.0 50.0
        ],
        :mass => [1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        :vel => [
            1.0 2.0 3.0 4.0 5.0 6.0
            -1.0 -2.0 -3.0 -4.0 -5.0 -6.0
            0.5 0.0 -0.5 1.5 -1.5 2.5
        ],
    ),
    :gas => Dict(
        :id => [9, 7, 8],
        :pos => [
            98.0 0.5 50.0
            50.0 51.0 51.0
            50.0 50.0 50.0
        ],
        :mass => [0.5, 0.5, 0.5],
        :vel => [
            7.0 8.0 9.0
            0.0 1.0 -1.0
            -7.0 -8.0 -9.0
        ],
    ),
)

# halo data in simulation units; halo 1 lies across the box border at x = 0, halo 3 has no subhalos
const HALOS = Dict(
    :pos => [1.0 50.0 80.0; 50.0 51.0 20.0; 50.0 50.0 20.0],
    :rvir => [5.0, 4.0, 2.0],
    :mvir => [2.5, 1.5, 1.0],
)
const HALO_PARTICLE_IDS = [[1, 2, 7], [5, 8], [6]]
const HALO_SUBHALOS = [[1, 2], [3], Int[]]
const HALO_MAIN_SUBHALO = [1, 3, nothing]
const SUBHALOS = Dict(:pos => [1.0 99.0 50.0; 50.0 50.0 51.0; 50.0 50.0 50.0], :msub => [2.0, 0.5, 1.5])
const SUBHALO_HALO = [1, 1, 2]

struct MockConfig <: CRB.AbstractCosmoReaderConfig
    cosmological::Bool
    periodic::Bool
    posprop::Symbol
    idprop::Symbol
    halo_posprop::Symbol
    halo_idprop::Symbol
    velprop::Symbol
    keepselection::Bool
    extraprop::Bool
    float32box::Bool
    wrapped::Bool
    halo_particles::Bool
    defect::Symbol
end

const MockSimulation = CosmoSimulation{MockConfig}

struct MockSnapshot{S<:MockSimulation} <: AbstractSnapshot{S}
    sim::S
    id::Int
end

mocksim(;
    cosmological::Bool=true,
    periodic::Bool=true,
    posprop::Symbol=:pos,
    idprop::Symbol=:id,
    halo_posprop::Symbol=:pos,
    halo_idprop::Symbol=:id,
    velprop::Symbol=:vel,
    keepselection::Bool=false,
    extraprop::Bool=false,
    float32box::Bool=false,
    wrapped::Bool=false,
    halo_particles::Bool=false,
    defect::Symbol=:none,
) = CosmoSimulation(
    MockConfig(
        cosmological,
        periodic,
        posprop,
        idprop,
        halo_posprop,
        halo_idprop,
        velprop,
        keepselection,
        extraprop,
        float32box,
        wrapped,
        halo_particles,
        defect,
    ),
    "path/to/simulation",
)

config(s::MockSnapshot) = s.sim.config
hasdefect(s::MockSnapshot, defect::Symbol) = config(s).defect === defect

# Name of `prop` in the data, where `posprop` and `idprop` are the names of `:pos` and `:id`. Returns `nothing` for
# `:pos` and `:id` if they are renamed.
function dataname(prop::Symbol, posprop::Symbol, idprop::Symbol)
    prop === posprop && return :pos
    prop === idprop && return :id
    return prop in (:pos, :id) ? nothing : prop
end
function dataname(s::MockSnapshot, prop::Symbol)
    prop === :Coordinates && return :pos
    prop === :ParticleIDs && return :id
    prop in (config(s).velprop, :Velocities) && return :vel
    prop === :vel && return nothing
    return dataname(prop, config(s).posprop, config(s).idprop)
end
halodataname(s::MockSnapshot, prop::Symbol) =
    prop === :HaloID ? :id : dataname(prop, config(s).halo_posprop, config(s).halo_idprop)
dataname(h::Union{AbstractHalo,CRB.AbstractHalos}, prop::Symbol) = halodataname(get_snapshot(h), prop)
propname(s::MockSnapshot, name::Symbol) =
    name === :pos ? config(s).posprop :
    name === :id ? config(s).idprop : name === :vel ? config(s).velprop : name

params(s::MockSnapshot) = SnapParams(H0, is_cosmological(get_simulation(s)) ? redshift(s) : 0.0)

convert_prop(val, prop, s::MockSnapshot; units=:physical, unitful=false) =
    CRB.convert_sim_to(val, prop, SIMUNITS, params(s); units, unitful, propexp=PROPEXP)

# Property tables: the names in the data, their identifiers, and whether the data holds them.
function propertyconfig(names)
    c = PropertyConfig()
    for (name, identifiers) in names
        units = get(SIMUNITS, Symbol(name), (nothing, nothing))
        add_property!(c, name, units, get(PROPEXP, Symbol(name), 0), nothing, identifiers...)
    end
    return c
end
CRB.particle_types(c::MockConfig) = c.defect === :property_tables ? [:gas] : sort!(collect(keys(PARTICLES)))
CRB.particle_properties(c::MockConfig) = ConfigManager.properties(
    propertyconfig([
        "id" => (c.idprop, :ParticleIDs),
        "pos" => (c.posprop, :Coordinates),
        "vel" => (c.velprop, :Velocities),
        (c.defect === :property_tables ? () : ("mass" => (:mass,),))...,
    ]),
    ["id", "pos", "mass"],
)
CRB.halo_properties(c::MockConfig) = ConfigManager.properties(
    propertyconfig([
        "id" => (c.halo_idprop, :HaloID),
        "pos" => (c.halo_posprop,),
        "rvir" => (:rvir,),
        "mvir" => (:mvir,),
    ]),
    ["id", "pos", "rvir", "mvir"],
)
CRB.subhalo_properties(c::MockConfig) = ConfigManager.properties(
    propertyconfig(["id" => (c.halo_idprop, :HaloID), "pos" => (c.halo_posprop,), "msub" => (:msub,)]),
    ["id", "pos", "msub"],
)

# simulation
CRB.get_name(::MockSimulation) = "Box"
CRB.is_cosmological(sim::MockSimulation) = sim.config.cosmological
CRB.isperiodic(sim::MockSimulation) = sim.config.periodic
CRB.cosmology(::MockSimulation) = Cosmology.cosmology(; h=H0, OmegaM=0.3)
CRB.has_tree(sim::MockSimulation) = sim.config.defect !== :notree
function CRB.get_tree(sim::MockSimulation; verbose::Bool=false)
    has_tree(sim) || throw(ArgumentError("the simulation has no merger tree"))
    return sim.config.wrapped ? WrappedMockTree(sim) : MockTree(sim)
end

function CRB.get_snapshot(sim::MockSimulation, id)
    id in eachindex(REDSHIFTS) || throw(ArgumentError("snapshot $id does not exist"))
    return MockSnapshot(sim, id)
end
CRB.get_first_snapshot(sim::MockSimulation) = MockSnapshot(sim, firstindex(REDSHIFTS))
CRB.get_last_snapshot(sim::MockSimulation) = MockSnapshot(sim, lastindex(REDSHIFTS))
CRB.snapshots(sim::MockSimulation; rev::Bool=false) =
    (MockSnapshot(sim, id) for id in (rev ? reverse(eachindex(REDSHIFTS)) : eachindex(REDSHIFTS)))

function CRB.boxcorners(sim::MockSimulation; units::Symbol=:comoving, unitful::Bool=false)
    physical_ok = !is_cosmological(sim) && sim.config.defect !== :box_physical
    units in (:sim, :comoving) ||
        (units === :physical && physical_ok) ||
        throw(ArgumentError("units must be :sim or :comoving"))
    units === :physical && (units = :comoving)
    p = SnapParams(H0, 0.0)
    conv(a) = CRB.convert_sim_to(a, :pos, SIMUNITS, p; units, unitful, propexp=PROPEXP)
    T = sim.config.float32box ? Float32 : Float64
    return conv(zeros(T, 3)), conv(fill(T(BOX), 3))
end

# snapshot
function CRB.redshift(s::MockSnapshot)
    is_cosmological(get_simulation(s)) ||
        throw(ArgumentError("a non-cosmological simulation has no redshift"))
    return REDSHIFTS[s.id]
end
CRB.prev_snapshot(s::MockSnapshot) = s.id == firstindex(REDSHIFTS) ? nothing : MockSnapshot(s.sim, s.id - 1)
CRB.next_snapshot(s::MockSnapshot) = s.id == lastindex(REDSHIFTS) ? nothing : MockSnapshot(s.sim, s.id + 1)
CRB.has_snapdata(::MockSnapshot) = true
CRB.has_subdata(::MockSnapshot) = true
CRB.simulation_time_isolated(s::MockSnapshot; units::Symbol=:physical, unitful::Bool=false) =
    unitful && units !== :sim ? TIMES[s.id] * u"Myr" : TIMES[s.id]

# particles
function CRB.read_particles(
    s::MockSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    units::Symbol=:physical,
    unitful::Bool=false,
)
    pc = SimulationParticleCollection(s)
    for (type, props) in typeprops
        data = PARTICLES[type]
        p = Particles(type)
        for prop in props
            name = dataname(s, prop)
            val = name === :pos && config(s).posprop !== :pos ? BOX .- data[:pos] : data[name]
            p[prop] = hasdefect(s, :units) ? val : convert_prop(val, name, s; units, unitful)
        end
        setproperty!(pc, type, p)
    end
    return CRB.record_units!(pc, units, unitful)
end
CRB.read_particles(s::MockSnapshot; kwargs...) = read_particles(
    s,
    [type => [propname(s, name) for name in keys(data)] for (type, data) in PARTICLES];
    kwargs...,
)
CRB.read_particles(s::MockSnapshot, type::Symbol; kwargs...) =
    read_particles(s, [type => [propname(s, name) for name in keys(PARTICLES[type])]]; kwargs...)

with_props(typeprops, props...) = [type => union(tprops, props) for (type, tprops) in typeprops]

function CRB.read_particles(
    s::MockSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    ids::AbstractVector;
    kwargs...,
)
    idprop = config(s).idprop
    hasdefect(s, :ids_ignored) &&
        !any(((_, props),) -> idprop in props, typeprops) &&
        return read_particles(s, typeprops; kwargs...)
    pc = filter(read_particles(s, with_props(typeprops, idprop); kwargs...); ids, idprop)
    config(s).extraprop && foreach(p -> p[:flag] = fill(true, CosmoParticles.particle_number(p)), values(pc))
    hasdefect(s, :extratype) && setproperty!(pc, :extra, Particles(:extra, :mass => [1.0]))
    config(s).keepselection && return pc
    for (type, props) in typeprops
        idprop in props || delete!(pc[type], idprop)
    end
    return pc
end

function CRB.read_particles_in_cuboid(
    s::MockSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    lowerleft::AbstractArray,
    upperright::AbstractArray;
    units::Symbol=:physical,
    unitful::Bool=false,
    shift_to_center::Bool=false,
)
    posprop = CRB.position_property(s)
    readunits = hasdefect(s, :cuboid_units) ? :physical : units
    pc = CRB.record_units!(
        read_particles(s, with_props(typeprops, posprop); units=readunits, unitful),
        units,
        unitful,
    )
    center = (lowerleft .+ upperright) ./ 2
    lengths = boxlengths(s; units, unitful)
    # the positions under each requested identifier are wrapped in periodic boxes and shifted
    positions() =
        [(p, prop) for p in values(pc) for prop in CRB.property_identifiers(s, posprop) if haskey(p, prop)]
    isperiodic(get_simulation(s)) &&
        !hasdefect(s, :nowrap) &&
        foreach(((p, prop),) -> translate_periodic!(p, center, lengths, prop), positions())
    filter!(pc, CosmoCuboid(lowerleft, upperright), posprop)
    shift_to_center && foreach(((p, prop),) -> translate!(p, -center, prop), positions())
    config(s).extraprop && foreach(p -> p[:flag] = fill(true, CosmoParticles.particle_number(p)), values(pc))
    hasdefect(s, :extratype) && setproperty!(pc, :extra, Particles(:extra, :mass => [1.0]))
    config(s).keepselection && return pc
    for (type, props) in typeprops
        posprop in props || delete!(pc[type], posprop)
    end
    return pc
end

CRB.position_property(s::MockSnapshot, ::Type{<:AbstractParticles}) = config(s).posprop
CRB.position_property(s::MockSnapshot, ::Type{<:AbstractHalo}) = config(s).halo_posprop
CRB.id_property(s::MockSnapshot, ::Type{<:AbstractParticles}) = config(s).idprop
CRB.id_property(s::MockSnapshot, ::Type{<:AbstractHalo}) = config(s).halo_idprop
CRB.velocity_property(s::MockSnapshot, ::Type{<:AbstractParticles}) =
    hasdefect(s, :velocity_property) ? :velocity : config(s).velprop

function CRB.property_identifiers(s::MockSnapshot, prop::Symbol, ::Type{<:AbstractParticles})
    c = config(s)
    prop in (c.posprop, :Coordinates) && return sort!([c.posprop, :Coordinates])
    prop in (c.idprop, :ParticleIDs) && return sort!([c.idprop, :ParticleIDs])
    prop in (c.velprop, :Velocities) && return sort!([c.velprop, :Velocities])
    return [prop]
end
CRB.property_identifiers(s::MockSnapshot, prop::Symbol, ::Type{<:AbstractHalo}) =
    prop in (config(s).halo_idprop, :HaloID) ? sort!([config(s).halo_idprop, :HaloID]) : [prop]

# halos and subhalos
function CRB.read_particle_ids(h::Halo{<:MockSnapshot})
    hasdefect(h.snapshot, :halo_ids) && error("the particle IDs of the halo cannot be read")
    return copy(HALO_PARTICLE_IDS[h.id])
end
CRB.read_particle_ids(h::Subhalo{<:MockSnapshot}) =
    h.id == 2 ? [2] : copy(HALO_PARTICLE_IDS[SUBHALO_HALO[h.id]])

CRB.reads_halo_particles(s::MockSnapshot) = config(s).halo_particles
const HALO_PARTICLE_READS = Ref(0)
function CRB.read_halo_particles(
    h::AbstractHalo{<:MockSnapshot},
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    units::Symbol,
    unitful::Bool,
)
    HALO_PARTICLE_READS[] += 1
    s = get_snapshot(h)
    hasdefect(s, :halo_particles) && return read_particles(s, typeprops; units, unitful)
    return read_particles(s, typeprops, read_particle_ids(h); units, unitful)
end

halodata(::Halo) = HALOS
halodata(::Subhalo) = SUBHALOS
function CRB.read_prop_simunits(h::AbstractHalo{<:MockSnapshot}, prop::Symbol)
    val = halodata(h)[dataname(h, prop)]
    return val isa AbstractMatrix ? val[:, h.id] : val[h.id]
end
CRB.has_prop(h::AbstractHalo{<:MockSnapshot}, prop::Symbol) = haskey(halodata(h), dataname(h, prop))
function CRB.convert_halo_prop(
    val,
    prop::Symbol,
    h::AbstractHalo{<:MockSnapshot};
    units::Symbol=:physical,
    unitful::Bool=false,
)
    s = get_snapshot(h)
    hasdefect(s, :cached_halo_prop) && units === :sim && return val
    name = dataname(h, prop)
    hasdefect(s, :halo_center) && name === :pos && (units = :comoving)
    return convert_prop(val, name, s; units, unitful)
end

CRB.get_subhalos(h::Halo{<:MockSnapshot}) = [Subhalo(h.snapshot, id) for id in HALO_SUBHALOS[h.id]]
CRB.get_halo(s::Subhalo{<:MockSnapshot}) = Halo(s.snapshot, SUBHALO_HALO[s.id])
CRB.get_parent_subhalo(::Subhalo{<:MockSnapshot}) = nothing
function CRB.get_main_subhalo(h::Halo{<:MockSnapshot})
    id = HALO_MAIN_SUBHALO[h.id]
    return isnothing(id) ? nothing : Subhalo(h.snapshot, id)
end

columns(a::AbstractMatrix, ids) = a[:, ids]
columns(a::AbstractVector, ids) = a[ids]

function readhalos(H, data, s::MockSnapshot, props, ids; kwargs...)
    names = Dict(prop => halodataname(s, prop) for prop in props)
    ids = hasdefect(s, :halo_order) ? sort(ids) : ids
    valueids = hasdefect(s, :halos_misaligned) ? reverse(ids) : ids
    converted = (
        prop => convert_prop(columns(data[names[prop]], valueids), names[prop], s; kwargs...) for
        prop in props if names[prop] !== :id
    )
    # the IDs are held under the requested identifiers
    idprops = [prop for prop in props if names[prop] === :id]
    isempty(idprops) && push!(idprops, config(s).halo_idprop)
    return H(s, (prop => collect(ids) for prop in idprops)..., converted...)
end
CRB.read_halos(
    s::MockSnapshot,
    props::AbstractVector{Symbol},
    ids::AbstractVector=eachindex(HALOS[:mvir]);
    kwargs...,
) = readhalos(Halos, HALOS, s, props, ids; kwargs...)
CRB.read_subhalos(
    s::MockSnapshot,
    props::AbstractVector{Symbol},
    ids::AbstractVector=eachindex(SUBHALOS[:msub]);
    kwargs...,
) = readhalos(Subhalos, SUBHALOS, s, props, ids; kwargs...)

# merger tree: (snapshot id, subhalo id) => (first progenitor, next progenitor sibling, descendant)
const TREE = Dict(
    (1, 1) => (nothing, (1, 2), (2, 1)),
    (1, 2) => (nothing, (1, 3), (2, 1)),
    (1, 3) => (nothing, nothing, (2, 1)),
    (2, 1) => ((1, 1), (2, 2), (3, 1)),
    (2, 2) => (nothing, nothing, (3, 1)),
    (3, 1) => ((2, 1), nothing, nothing),
)

struct MockTree{S<:MockSimulation} <: AbstractMergerTree{S}
    simulation::S
end

struct MockNode{T<:MockTree,AS<:MockSnapshot} <: AbstractSimulationMergerTreeNode
    tree::T
    snapshot::AS
    subid::Int
end

node(tree::MockTree, key::Nothing) = nothing
node(tree::MockTree, (snapshotid, subid)) = MockNode(tree, MockSnapshot(tree.simulation, snapshotid), subid)
key(n::MockNode) = (n.snapshot.id, n.subid)
CRB.get_snapshotid(n::MockNode) = n.snapshot.id

function CRB.get_tree_node(tree::MockTree, s::Subhalo)
    k = (s.snapshot.id, s.id)
    haskey(TREE, k) || throw(ArgumentError("subhalo $(s.id) is not in the merger tree"))
    return node(tree, k)
end
CRB.get_tree_subhalo_identifiers(n::MockNode) = (; subhaloid=n.subid)
function CRB.first_progenitor(n::MockNode)
    hasdefect(n.snapshot, :no_first_progenitor) && return nothing
    hasdefect(n.snapshot, :tree_cycle) && key(n) == (1, 1) && return node(n.tree, (3, 1))
    return node(n.tree, TREE[key(n)][1])
end
CRB.next_progenitor_sibling(n::MockNode) =
    hasdefect(n.snapshot, :tree_siblings) ? nothing : node(n.tree, TREE[key(n)][2])
CRB.descendant(n::MockNode) = node(n.tree, TREE[key(n)][3])

# nodes of a separate implementation of MergerTreeInterface, which `WrappedMockTree` wraps
struct InnerTree end
struct InnerNode <: MergerTreeInterface.AbstractMergerTreeNode
    snapshotid::Int
    subid::Int
end

inner(::Nothing) = nothing
inner((snapshotid, subid)) = InnerNode(snapshotid, subid)
MergerTreeInterface.first_progenitor(n::InnerNode) = inner(TREE[(n.snapshotid, n.subid)][1])
MergerTreeInterface.next_progenitor_sibling(n::InnerNode) = inner(TREE[(n.snapshotid, n.subid)][2])
MergerTreeInterface.descendant(n::InnerNode) = inner(TREE[(n.snapshotid, n.subid)][3])
MergerTreeInterface.get_tree(::InnerNode) = InnerTree()
# the friends-of-friends groups are the subhalos of the same halo, in ascending order of their IDs
fofgroup(n::InnerNode) = sort!([
    subid for (snapshotid, subid) in keys(TREE) if
    snapshotid == n.snapshotid && SUBHALO_HALO[subid] == SUBHALO_HALO[n.subid]
])
MergerTreeInterface.first_halo_in_fof(n::InnerNode) = InnerNode(n.snapshotid, first(fofgroup(n)))
function MergerTreeInterface.next_halo_in_fof(n::InnerNode)
    group = fofgroup(n)
    i = findfirst(==(n.subid), group)
    return i == lastindex(group) ? nothing : InnerNode(n.snapshotid, group[i + 1])
end

struct WrappedMockTree{S<:MockSimulation} <: AbstractMergerTree{S}
    simulation::S
end

const WrappedNode = CRB.SimulationMergerTreeNode{<:WrappedMockTree}

CRB.get_snapshotid(n::WrappedNode) = n.node.snapshotid
function CRB.get_tree_node(tree::WrappedMockTree, s::Subhalo)
    k = (s.snapshot.id, s.id)
    haskey(TREE, k) || throw(ArgumentError("subhalo $(s.id) is not in the merger tree"))
    return CRB.SimulationMergerTreeNode(tree, inner(k))
end
CRB.has_tree_node(::Union{MockTree,WrappedMockTree}, s::Subhalo) = haskey(TREE, (s.snapshot.id, s.id))
CRB.tree_subhalo_identifier_columns(::WrappedMockTree) = (:filenr, :subhalo_index)
CRB.get_tree_subhalo_identifiers(n::WrappedNode) = (; filenr=0, subhalo_index=n.node.subid - 1)
CRB.get_tree_subhalo_identifiers(::WrappedMockTree, s::Subhalo) = (; filenr=0, subhalo_index=s.id - 1)
CRB.get_subhalo(::WrappedMockTree, snapshot::MockSnapshot, identifiers::NamedTuple) =
    Subhalo(snapshot, identifiers.subhalo_index + 1)

# tree nodes hold the properties of their subhalos, and the subhalo mass also as :SubhaloMass, which subhalos lack
subhaloprop(prop::Symbol) = prop === :SubhaloMass ? :msub : prop
CRB.has_prop(n::Union{MockNode,WrappedNode}, prop) = CRB.has_prop(get_subhalo(n), subhaloprop(prop))
CRB.read_prop_simunits(n::Union{MockNode,WrappedNode}, prop) =
    CRB.read_prop_simunits(get_subhalo(n), subhaloprop(prop))
# both merger trees convert the properties of their nodes
function CRB.convert_halonode_prop(
    val,
    prop,
    tree::Union{MockTree,WrappedMockTree},
    snapshotid;
    units::Symbol,
    unitful::Bool,
)
    s = get_snapshot(tree.simulation, snapshotid)
    hasdefect(s, :node_props) && error("the property cannot be read")
    return convert_prop(val, halodataname(s, subhaloprop(prop)), s; units, unitful)
end

# types that implement none of the interface functions
struct BareConfig <: CRB.AbstractCosmoReaderConfig end
struct BareSnapshot{S} <: AbstractSnapshot{S}
    sim::S
    id::Int
end
struct BareNode <: AbstractSimulationMergerTreeNode end
struct BareTree <: AbstractMergerTree{CosmoSimulation{BareConfig,String}} end
# all bare nodes belong to the same bare tree
CRB.get_tree(::BareNode) = BareTree()
# values of several bare nodes with the axes of one node, for the tests of the axes of read_prop_simunits
CRB.read_prop_simunits(::AbstractVector{BareNode}, prop) = [1.0]

baresim() = CosmoSimulation(BareConfig(), "baredir")

end
