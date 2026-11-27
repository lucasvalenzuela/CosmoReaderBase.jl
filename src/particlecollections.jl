"""
    abstract type AbstractSimulationParticleCollection{AS,AP} <: AbstractParticleCollection{AP} end

Abstract type representing a particle collection belonging to a `snapshot::AS<:AbstractSnapshot` with
`particles::AP<:AbstractParticles`.

Subtypes have the fields `snapshot` and `props::Dict{Symbol,Any}`. The reading routines record in `props` the
units the particles were read in with (see [`get_units`](@ref CosmoReaderBase.get_units)) and the frame of the
positions:
- `props[:_origin]`: the position, in the units of the particles, that the positions are relative to,
  `nothing` if they are coordinates of the simulation box, or `:rotated` if the positions have been rotated, which
  makes their location in the simulation box unknown
- `props[:_wrapcenter]`: the position, in the units of the particles and in coordinates of the simulation box, that
  the positions are periodically wrapped around: each particle is at its periodic image closest to it. If it is
  not recorded, the positions of a halo are wrapped around its center before particles are selected from it, and
  other positions are taken to lie in the simulation box.
- `props[:_posprop]`: the position property that `props[:_origin]` and `props[:_wrapcenter]` refer to. If it is not recorded, the position
  property is the identifier of the positions of the reader that the collection holds (see
  [`property_identifiers`](@ref CosmoReaderBase.property_identifiers)).
- `props[:_idprop]`: the ID property. If it is not recorded, the ID property is the identifier of the IDs of the
  reader that the collection holds.

Translating the position property with [`translate`](@extref CosmoParticles.translate),
[`translate_periodic`](@ref CosmoParticles.translate_periodic),
[`translate_periodic_to_center`](@ref CosmoParticles.translate_periodic_to_center), or their in-place versions
updates the recorded frame. A period passed to the periodic translations has to be the box lengths in the units of
the particles. `translate` and `translate!` without a property translate the position property. Rotating the
position property with [`rotate`](@extref CosmoParticles.rotate) or
[`rotate!`](@extref CosmoParticles `LinearAlgebra.rotate!`) records the origin `:rotated`, after which reading halo
particles from the collection and periodic translations throw. `rotate` and `rotate!` without properties rotate
the position and velocity properties (see [`velocity_property`](@ref CosmoReaderBase.velocity_property)). Selecting particles by a geometry or by their IDs with
[`filter`](@ref Base.filter(::AbstractSimulationParticleCollection, ::CosmoParticles.AbstractCosmoGeometry)),
[`delete`](@extref CosmoParticles.delete), and their in-place versions uses the position and ID properties by default.
"""
abstract type AbstractSimulationParticleCollection{AS,AP} <: AbstractParticleCollection{AP} end

"""
    get_snapshot(pc::AbstractSimulationParticleCollection) -> AbstractSnapshot

Returns the simulation snapshot that the particle collection is from.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> pc = read_particles(snapshot, :dm);

julia> get_snapshot(pc) == snapshot
true
```
"""
get_snapshot(pc::AbstractSimulationParticleCollection) = pc.snapshot::AbstractSnapshot

CosmoParticles.redshift(pc::AbstractSimulationParticleCollection) = redshift(get_snapshot(pc))

"""
    CosmoReaderBase.get_units(pc::AbstractSimulationParticleCollection) -> Union{NamedTuple,Nothing}

Returns the units the particles of the collection were read in with as a `NamedTuple` `(; units, unitful)`, or
`nothing` if they are not recorded.

The units are recorded by [`record_units!`](@ref CosmoReaderBase.record_units!). `unitful` is `false` for
`units=:sim`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> CosmoReaderBase.get_units(read_particles(snapshot, :dm; units=:comoving))
(units = :comoving, unitful = false)

julia> isnothing(CosmoReaderBase.get_units(SimulationParticleCollection(snapshot)))
true
```
"""
function get_units(pc::AbstractSimulationParticleCollection)
    haskey(pc.props, :_units) || return nothing
    return (; units=pc.props[:_units]::Symbol, unitful=pc.props[:_unitful]::Bool)
end

"""
    CosmoReaderBase.record_units!(pc::AbstractSimulationParticleCollection, units::Symbol, unitful::Bool) -> pc

Records in `pc.props` that the particles of the collection were read in with `units` and `unitful`.

Readers call this for the collections returned by their methods of [`read_particles`](@ref) and
[`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid).
Functions that take a collection, such as [`read_particles!`](@ref) and
[`translate_periodic`](@ref CosmoParticles.translate_periodic), use these units.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> pc = SimulationParticleCollection(get_snapshot(sim, 2));

julia> CosmoReaderBase.record_units!(pc, :physical, true);

julia> CosmoReaderBase.get_units(pc)
(units = :physical, unitful = true)
```
"""
function record_units!(pc::AbstractSimulationParticleCollection, units::Symbol, unitful::Bool)
    assert_unit_type(units)
    pc.props[:_units] = units
    pc.props[:_unitful] = units !== :sim && unitful
    return pc
end

# Returns the units of `pc` as `(; units, unitful)`. If the units are recorded, keyword arguments that are not
# `nothing` have to match them; otherwise the keyword arguments are used, with `:physical` and `false` for
# `nothing`.
function _resolve_units(pc, units::Union{Symbol,Nothing}, unitful::Union{Bool,Nothing})
    recorded = _recorded_units(pc)
    if isnothing(recorded)
        units = something(units, :physical)
        assert_unit_type(units)
        return (; units, unitful=units !== :sim && something(unitful, false))
    end
    isnothing(units) ||
        units === recorded.units ||
        throw(
            ArgumentError(
                "the particles were read with units=:$(recorded.units), but units=:$units was passed",
            ),
        )
    isnothing(unitful) ||
        recorded.units === :sim ||
        unitful == recorded.unitful ||
        throw(
            ArgumentError(
                "the particles were read with unitful=$(recorded.unitful), but unitful=$unitful was passed",
            ),
        )
    return recorded
end
_recorded_units(pc::AbstractSimulationParticleCollection) = get_units(pc)
_recorded_units(::AbstractParticleCollection) = nothing

# Returns the position that the positions of `pc` are relative to, or `nothing` for coordinates of the box.
_origin(pc::AbstractSimulationParticleCollection) = get(pc.props, :_origin, nothing)
_origin(::AbstractParticleCollection) = nothing

# Returns the position property of `pc`: the recorded one, and otherwise the identifier of the positions of the
# snapshot that `pc` holds.
function _posprop(pc::AbstractSimulationParticleCollection)
    haskey(pc.props, :_posprop) && return pc.props[:_posprop]
    snapshot = get_snapshot(pc)
    return _present_identifier(pc, snapshot, position_property(snapshot), AbstractParticles, "positions")
end

# Returns the ID property of `pc`: the recorded one, and otherwise the identifier of the IDs of the snapshot that `pc`
# holds.
function _idprop(pc::AbstractSimulationParticleCollection)
    haskey(pc.props, :_idprop) && return pc.props[:_idprop]
    snapshot = get_snapshot(pc)
    return _present_identifier(pc, snapshot, id_property(snapshot), AbstractParticles, "IDs")
end

# Returns the identifier of the velocities of the snapshot that `pc` holds.
function _velprop(pc::AbstractSimulationParticleCollection)
    snapshot = get_snapshot(pc)
    return _present_identifier(pc, snapshot, velocity_property(snapshot), AbstractParticles, "velocities")
end

# Returns the identifier of the property `prop` of type `T` that `c` holds, or `prop` if it holds none of them.
# `kind` describes the property in error messages.
function _present_identifier(c, snapshot::AbstractSnapshot, prop::Symbol, T::Type, kind::String)
    present = filter(p -> _holds(c, p), property_identifiers(snapshot, prop, T))
    length(present) ≤ 1 || throw(
        ArgumentError(
            "the collection holds the $kind under several identifiers ($(join(repr.(present), ", "))), " *
            "so the one to use has to be given",
        ),
    )
    return isempty(present) ? prop : only(present)
end

_holds(pc::AbstractParticleCollection, prop::Symbol) = any(p -> haskey(p, prop), values(pc))
_holds(p::AbstractParticles, prop::Symbol) = haskey(p, prop)

# Records the frame of the positions of `pc` and its ID property. Without `wrapcenter`, the positions are not
# recorded as wrapped.
function _set_frame!(
    pc::AbstractSimulationParticleCollection,
    origin,
    posprop::Symbol,
    idprop::Symbol;
    wrapcenter=nothing,
)
    pc.props[:_origin] = origin
    pc.props[:_posprop] = posprop
    pc.props[:_idprop] = idprop
    if isnothing(wrapcenter)
        delete!(pc.props, :_wrapcenter)
    else
        pc.props[:_wrapcenter] = collect(wrapcenter)
    end
    return pc
end

# Whether the frame of the positions of `pc` is recorded.
_frame_recorded(pc::AbstractSimulationParticleCollection) =
    !isnothing(_origin(pc)) || haskey(pc.props, :_wrapcenter)
_frame_recorded(::AbstractParticleCollection) = false

# Throws if the positions of `pc` have been rotated, so that their location in the simulation box is unknown.
# `action` describes what requires the location.
function _assert_known_frame(pc::AbstractParticleCollection, action::String)
    _origin(pc) === :rotated && throw(
        ArgumentError(
            "the positions of the particle collection have been rotated, so their location in the simulation box " *
            "is unknown and $action",
        ),
    )
    return nothing
end

# Whether `props` contains the position property of `pc`.
function _has_posprop(pc::AbstractSimulationParticleCollection, props)
    haskey(pc.props, :_posprop) && return pc.props[:_posprop] in props
    snapshot = get_snapshot(pc)
    return any(in(property_identifiers(snapshot, position_property(snapshot))), props)
end

# Records that the properties `props` of `pc` have been rotated, which makes the frame of the positions unknown if
# `props` contains the position property.
function _rotate_frame!(pc::AbstractSimulationParticleCollection, props)
    _has_posprop(pc, props) && (pc.props[:_origin] = :rotated)
    return pc
end

# Whether `prop` is the position property of the frame of `pc`. If no position property is recorded and `prop` is an
# identifier of the positions, it is recorded.
function _frame_posprop!(pc::AbstractSimulationParticleCollection, prop::Symbol)
    haskey(pc.props, :_posprop) && return prop === pc.props[:_posprop]
    snapshot = get_snapshot(pc)
    prop in property_identifiers(snapshot, position_property(snapshot)) || return false
    pc.props[:_posprop] = prop
    return true
end

# Records that the property `prop` of `pc` has been wrapped periodically around `centerpos`, given in the frame of
# `pc`, if `prop` is the position property of the frame.
function _wrap_frame!(pc::AbstractSimulationParticleCollection, centerpos, prop::Symbol)
    _frame_posprop!(pc, prop) || return pc
    origin = _origin(pc)
    pc.props[:_wrapcenter] = isnothing(origin) ? collect(centerpos) : origin .+ centerpos
    return pc
end

# Records that the property `prop` of `pc` has been translated by `Δx`, which moves the origin of the frame if
# `prop` is the position property of the frame.
function _translate_origin!(pc::AbstractSimulationParticleCollection, Δx, prop::Symbol)
    all(iszero, Δx) && return pc
    _frame_posprop!(pc, prop) || return pc
    origin = _origin(pc)
    origin === :rotated && return pc
    pc.props[:_origin] = isnothing(origin) ? -Δx : origin .- Δx
    return pc
end

# Translations of the position property move the recorded origin.
function CosmoParticles.translate(pc::AbstractSimulationParticleCollection, Δx, prop::Symbol)
    pcnew = @invoke translate(pc::AbstractParticleCollection, Δx, prop::Symbol)
    return _translate_origin!(pcnew, Δx, prop)
end
# Without a property, the position property is translated if the collection holds it.
function CosmoParticles.translate(pc::AbstractSimulationParticleCollection, Δx)
    posprop = _posprop(pc)
    return _holds(pc, posprop) ? translate(pc, Δx, posprop) : copy(pc)
end

function CosmoParticles.translate!(pc::AbstractSimulationParticleCollection, Δx, prop::Symbol)
    @invoke translate!(pc::AbstractParticleCollection, Δx, prop::Symbol)
    return _translate_origin!(pc, Δx, prop)
end
function CosmoParticles.translate!(pc::AbstractSimulationParticleCollection, Δx)
    posprop = _posprop(pc)
    return _holds(pc, posprop) ? translate!(pc, Δx, posprop) : pc
end

# Rotations of the position property make the frame unknown. Without properties, the position and velocity
# properties are rotated.
function CosmoParticles.rotate(
    pc::AbstractSimulationParticleCollection,
    rotmat::AbstractMatrix{<:Real},
    props,
)
    pcnew = @invoke rotate(pc::AbstractParticleCollection, rotmat::AbstractMatrix{<:Real}, props)
    return _rotate_frame!(pcnew, props)
end
CosmoParticles.rotate(
    pc::AbstractSimulationParticleCollection,
    rotmat::AbstractMatrix{<:Real},
    prop::Symbol,
) = rotate(pc, rotmat, (prop,))
CosmoParticles.rotate(pc::AbstractSimulationParticleCollection, rotmat::AbstractMatrix{<:Real}) =
    rotate(pc, rotmat, _held_props(pc, (_posprop(pc), _velprop(pc))))

function CosmoParticles.rotate!(
    pc::AbstractSimulationParticleCollection,
    rotmat::AbstractMatrix{<:Real},
    props,
)
    @invoke rotate!(pc::AbstractParticleCollection, rotmat::AbstractMatrix{<:Real}, props)
    return _rotate_frame!(pc, props)
end
CosmoParticles.rotate!(
    pc::AbstractSimulationParticleCollection,
    rotmat::AbstractMatrix{<:Real},
    prop::Symbol,
) = rotate!(pc, rotmat, (prop,))
CosmoParticles.rotate!(pc::AbstractSimulationParticleCollection, rotmat::AbstractMatrix{<:Real}) =
    rotate!(pc, rotmat, _held_props(pc, (_posprop(pc), _velprop(pc))))

_held_props(pc::AbstractParticleCollection, props) = Tuple(prop for prop in props if _holds(pc, prop))

"""
    filter(pc::AbstractSimulationParticleCollection, geo::AbstractCosmoGeometry[, posprop::Symbol]; affect=nothing)
    filter(pc::AbstractSimulationParticleCollection; ids, idprop::Symbol, affect=nothing)

Selects the particles within the geometry `geo` or with the IDs `ids`, as for an
[`AbstractParticleCollection`](@extref CosmoParticles.AbstractParticleCollection) (see
[`filter`](@extref CosmoParticles `Base.filter`)).

The position property `posprop` and the ID property `idprop` default to the ones recorded in the collection (see
[`AbstractSimulationParticleCollection`](@ref)), and otherwise to the identifiers of the positions and IDs of the
reader that the collection holds (see [`property_identifiers`](@ref CosmoReaderBase.property_identifiers)). The same
defaults apply to [`filter!`](@extref CosmoParticles `Base.filter!`),
[`delete`](@extref CosmoParticles.delete), and [`delete!`](@extref CosmoParticles `Base.delete!`).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> CosmoReaderBase.property_identifiers(snapshot, :pos), CosmoReaderBase.property_identifiers(snapshot, :id)
([:Coordinates, :pos], [:ParticleIDs, :id])

julia> pc = read_particles(snapshot, [:dm => [:ParticleIDs, :Coordinates]], CosmoSphere([100.0, 100.0, 100.0], 10.0));

julia> pc.dm.ParticleIDs
2-element Vector{Int64}:
 5
 4

julia> filter(pc, CosmoSphere([100.0, 100.0, 100.0], 2.0)).dm.ParticleIDs
1-element Vector{Int64}:
 4

julia> filter(pc; ids=[5]).dm.Coordinates
3×1 Matrix{Float64}:
 100.0
 104.0
 100.0
```
"""
Base.filter(
    pc::AbstractSimulationParticleCollection,
    geo::CosmoParticles.AbstractCosmoGeometry;
    affect=nothing,
) = filter(pc, geo, _posprop(pc); affect)
Base.filter(pc::AbstractSimulationParticleCollection; ids, idprop::Symbol=_idprop(pc), affect=nothing) =
    @invoke filter(pc::AbstractParticleCollection; ids, idprop, affect)

Base.filter!(pc::AbstractSimulationParticleCollection, geo::CosmoParticles.AbstractCosmoGeometry) =
    filter!(pc, geo, _posprop(pc))
Base.filter!(pc::AbstractSimulationParticleCollection; ids, idprop::Symbol=_idprop(pc)) =
    @invoke filter!(pc::AbstractParticleCollection; ids, idprop)

CosmoParticles.delete(
    pc::AbstractSimulationParticleCollection,
    geo::CosmoParticles.AbstractCosmoGeometry;
    affect=nothing,
) = delete(pc, geo, _posprop(pc); affect)
CosmoParticles.delete(
    pc::AbstractSimulationParticleCollection;
    ids,
    idprop::Symbol=_idprop(pc),
    affect=nothing,
) = @invoke delete(pc::AbstractParticleCollection; ids, idprop, affect)

Base.delete!(pc::AbstractSimulationParticleCollection, geo::CosmoParticles.AbstractCosmoGeometry) =
    delete!(pc, geo, _posprop(pc))
Base.delete!(pc::AbstractSimulationParticleCollection; ids, idprop::Symbol=_idprop(pc)) =
    @invoke delete!(pc::AbstractParticleCollection; ids, idprop)

# Snapshot description for `show`: the redshift for cosmological simulations or the simulation time otherwise, and
# the simulation name.
function _print_snapshot(io::IO, snapshot::AbstractSnapshot)
    sim = get_simulation(snapshot)
    if is_cosmological(sim)
        print(io, " at z = ", round(redshift(snapshot); sigdigits=4))
    else
        t = simulation_time(snapshot; unitful=true)
        print(io, " at t = ", round(ustrip(t); sigdigits=4) * unit(t))
    end
    print(io, " in ", get_name(sim))
    return nothing
end

function _show_snapshot(io::IO, snapshot::AbstractSnapshot)
    _print_snapshot(io, snapshot)
    println(io)
    return nothing
end


"""
    struct SimulationParticleCollection{AS<:AbstractSnapshot,AP<:AbstractParticles} <: AbstractSimulationParticleCollection{AS,AP}
        snapshot::AS
        props::Dict{Symbol,Any}
        particles::OrderedDict{Symbol,AP}
    end

Particle collection belonging to a snapshot of a simulation.

The reading routines record the units and the frame of the positions in `props`, see
[`AbstractSimulationParticleCollection`](@ref).

Two `SimulationParticleCollection`s are equal ([`==`](@extref Base.:(==))) if they have the same snapshot and
particles; `props` is not compared.
"""
struct SimulationParticleCollection{AS<:AbstractSnapshot,AP<:AbstractParticles} <:
       AbstractSimulationParticleCollection{AS,AP}
    snapshot::AS
    props::Dict{Symbol,Any}
    particles::OrderedDict{Symbol,AP}
end


"""
    SimulationParticleCollection([::Type{AP}=Particles,] snapshot::AbstractSnapshot[, props]) where {AP<:AbstractParticles}

Create an empty particle collection of the passed type belonging to the passed `snapshot`.

By default, the particle collection is created for the
[`Particles`](@extref CosmoParticles.Particles) type.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> SimulationParticleCollection(snapshot)
SimulationParticleCollection at z = 1.0 in Box
```
"""
function SimulationParticleCollection(
    ::Type{AP},
    snapshot::AS,
    props::AbstractDict=Dict{Symbol,Any}(),
) where {AP<:AbstractParticles,AS<:AbstractSnapshot}
    return SimulationParticleCollection{AS,AP}(snapshot, Dict{Symbol,Any}(props), OrderedDict{Symbol,AP}())
end
function SimulationParticleCollection(s::AbstractSnapshot, props::AbstractDict=Dict{Symbol,Any}())
    return SimulationParticleCollection(Particles, s, props)
end

"""
    SimulationParticleCollection(snapshot::AbstractSnapshot, [props,] pairs::Pair{Symbol,AP}...) where {AP<:AbstractParticles}

Create a particle collection for the given `snapshot` from pairs of Symbols and particles.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> pc = SimulationParticleCollection(snapshot, :dm => Particles(:dm), :gas => Particles(:gas));

julia> haskey(pc, :dm), haskey(pc, :gas)
(true, true)
```
"""
function SimulationParticleCollection(
    snapshot::AS,
    props::AbstractDict,
    pair::Pair{Symbol,AP},
    pairs::Pair{Symbol,AP}...,
) where {AP<:AbstractParticles,AS<:AbstractSnapshot}
    SimulationParticleCollection{AS,AP}(
        snapshot,
        Dict{Symbol,Any}(props),
        _particles_dict(AP, (pair, pairs...)),
    )
end
function SimulationParticleCollection(
    snapshot::AbstractSnapshot,
    pair::Pair{Symbol,AP},
    pairs::Pair{Symbol,AP}...,
) where {AP<:AbstractParticles}
    SimulationParticleCollection(snapshot, Dict{Symbol,Any}(), pair, pairs...)
end

# Returns the particles as a dictionary keyed by particle type, which has to be unique.
function _particles_dict(::Type{AP}, pairs) where {AP<:AbstractParticles}
    particles = OrderedDict{Symbol,AP}()
    for (type, p) in pairs
        haskey(particles, type) && throw(ArgumentError("the particle type :$type is given more than once"))
        particles[type] = p
    end
    return particles
end

"""
    SimulationParticleCollection(snapshot::AbstractSnapshot, [props,] p::Particles...)

Create a particle collection for the given `snapshot` from multiple
[`Particles`](@extref CosmoParticles.Particles).

The dictionary keys are taken from the
[`Particles`](@extref CosmoParticles.Particles) type.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> pc = SimulationParticleCollection(snapshot, Particles(:dm), Particles(:gas));

julia> haskey(pc, :dm), haskey(pc, :gas)
(true, true)
```
"""
function SimulationParticleCollection(
    snapshot::AS,
    props::AbstractDict,
    p::Particles,
    ps::Particles...,
) where {AS<:AbstractSnapshot}
    particles = _particles_dict(Particles, (q.type => q for q in (p, ps...)))
    return SimulationParticleCollection{AS,Particles}(snapshot, Dict{Symbol,Any}(props), particles)
end
function SimulationParticleCollection(snapshot::AbstractSnapshot, p::Particles, ps::Particles...)
    return SimulationParticleCollection(snapshot, Dict{Symbol,Any}(), p, ps...)
end


# `empty` keeps the properties, which describe the collection and its frame, so that filtered collections keep them.
Base.copy(pc::SimulationParticleCollection) =
    SimulationParticleCollection(pc.snapshot, copy(pc.props), copy(pc.particles))
Base.empty(pc::SimulationParticleCollection) =
    SimulationParticleCollection(pc.snapshot, copy(pc.props), empty(pc.particles))
function Base.:(==)(pc1::SimulationParticleCollection, pc2::SimulationParticleCollection)
    return pc1.snapshot == pc2.snapshot && pc1.particles == pc2.particles
end
Base.hash(pc::SimulationParticleCollection, h::UInt) =
    hash(pc.particles, hash(pc.snapshot, hash(:SimulationParticleCollection, h)))

function Base.propertynames(pc::SimulationParticleCollection, private::Bool=false)
    if private
        return [fieldnames(SimulationParticleCollection) |> collect; :all; keys(pc) |> collect]
    else
        return [:snapshot; :props; :all; keys(pc) |> collect]
    end
end

function Base.show(io::IO, mime::MIME"text/plain", pc::SimulationParticleCollection)
    printstyled(io, "SimulationParticleCollection"; bold=true)
    _show_snapshot(io, get_snapshot(pc))
    CosmoParticles.show_properties(io, mime, pc)
end



"""
    abstract type AbstractHalo{AS,AP,T} <: AbstractSimulationParticleCollection{AS,AP} end

Abstract type representing a halo's particle collection belonging to a `snapshot::AS<:AbstractSnapshot` with
`particles::AP<:AbstractParticles`.

The halo has an id of type `T`.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractHalo`.
"""
abstract type AbstractHalo{AS,AP,T} <: AbstractSimulationParticleCollection{AS,AP} end

"""
    CosmoReaderBase.get_id(halo::AbstractHalo)

Returns the halo's id.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> CosmoReaderBase.get_id(Halo(snapshot, 2))
2
```
"""
get_id(halo::AbstractHalo) = halo.id

"""
    struct Halo{AS<:AbstractSnapshot,AP<:AbstractParticles,T} <: AbstractHalo{AS,AP,T}
        snapshot::AS
        id::T
        props::Dict{Symbol,Any}
        particles::OrderedDict{Symbol,AP}
    end

A halo's particle collection belonging to a snapshot of a simulation.

Individual properties of the halo can be saved in `props`. The reading routines
will use `props` to save properties in simulation units. To get the values converted to units,
[`read_prop`](@ref) should be used. The units and the frame of the particle positions are recorded in `props`
under keys beginning with an underscore, see [`AbstractSimulationParticleCollection`](@ref).

Two `Halo`s are equal ([`==`](@extref Base.:(==))) if they have the same snapshot, id and particles; `props` is not compared.

The methods that readers implement for their halos are listed in [Implementing a Reader](@ref).
"""
struct Halo{AS<:AbstractSnapshot,AP<:AbstractParticles,T} <: AbstractHalo{AS,AP,T}
    snapshot::AS
    id::T
    props::Dict{Symbol,Any}
    particles::OrderedDict{Symbol,AP}
end

"""
    struct Subhalo{AS<:AbstractSnapshot,AP<:AbstractParticles,T} <: AbstractHalo{AS,AP,T}
        snapshot::AS
        id::T
        props::Dict{Symbol,Any}
        particles::OrderedDict{Symbol,AP}
    end

A subhalo's particle collection belonging to a snapshot of a simulation.

Individual properties of the subhalo can be saved in `props`. The reading routines
will use `props` to save properties in simulation units. To get the values converted to units,
[`read_prop`](@ref) should be used. The units and the frame of the particle positions are recorded in `props`
under keys beginning with an underscore, see [`AbstractSimulationParticleCollection`](@ref).

Two `Subhalo`s are equal ([`==`](@extref Base.:(==))) if they have the same snapshot, id and particles; `props` is not compared.

The methods that readers implement for their subhalos are listed in [Implementing a Reader](@ref).
"""
struct Subhalo{AS<:AbstractSnapshot,AP<:AbstractParticles,T} <: AbstractHalo{AS,AP,T}
    snapshot::AS
    id::T
    props::Dict{Symbol,Any}
    particles::OrderedDict{Symbol,AP}
end

# The ID follows the snapshot in the constructors, so particles in its place are a missing ID.
_assert_halo_id(id, H::Type) =
    id isa Union{AbstractParticles,Pair} && throw(
        ArgumentError(
            "the ID of a $(nameof(H)) cannot be a $(nameof(typeof(id))); the ID follows the snapshot, " *
            "e.g., $(nameof(H))(snapshot, id, particles...)",
        ),
    )

# the properties of a new halo or subhalo
_props_dict(::Nothing) = Dict{Symbol,Any}()
_props_dict(props) = Dict{Symbol,Any}(props)

for H in [:Halo, :Subhalo]
    quote
        """
            $($(String(H)))([::Type{AP}=Particles,] snapshot::AbstractSnapshot, id[, props]) where {AP<:AbstractParticles}

        Create an empty $($(lowercase(String(H)))) particle collection of the passed type belonging to the passed `snapshot`.

        By default, the particle collection is created for the
        [`Particles`](@extref CosmoParticles.Particles) type.

        # Examples
        ```jldoctest
        julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
        true

        julia> snapshot = get_snapshot(sim, 2);

        julia> $($(String(H)))(snapshot, 1)
        $($(String(H))) 1 at z = 1.0 in Box
        ```
        """
        function $H(
            ::Type{AP},
            snapshot::AS,
            id::T,
            props=nothing,
        ) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
            _assert_halo_id(id, $H)
            return $H{AS,AP,T}(snapshot, id, _props_dict(props), OrderedDict{Symbol,AP}())
        end
        function $H(s::AS, id, props=nothing) where {AS<:AbstractSnapshot}
            return $H(Particles, s, id, props)
        end

        """
            $($(String(H)))(snapshot::AbstractSnapshot, id, [props,] pairs::Pair{Symbol,AP}...) where {AP<:AbstractParticles}

        Create a $($(lowercase(String(H)))) particle collection for the given `snapshot` from pairs of Symbols and particles.

        # Examples
        ```jldoctest
        julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
        true

        julia> snapshot = get_snapshot(sim, 2);

        julia> id = 1;

        julia> halo = $($(String(H)))(snapshot, id, :dm => Particles(:dm), :gas => Particles(:gas));

        julia> haskey(halo, :dm), haskey(halo, :gas)
        (true, true)
        ```
        """
        function $H(
            snapshot::AS,
            id::T,
            props::AbstractDict,
            pair::Pair{Symbol,AP},
            pairs::Pair{Symbol,AP}...,
        ) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
            _assert_halo_id(id, $H)
            $H{AS,AP,T}(snapshot, id, Dict{Symbol,Any}(props), _particles_dict(AP, (pair, pairs...)))
        end
        function $H(
            snapshot::AS,
            id::T,
            pair::Pair{Symbol,AP},
            pairs::Pair{Symbol,AP}...,
        ) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
            $H(snapshot, id, Dict{Symbol,Any}(), pair, pairs...)
        end

        """
            $($(String(H)))(snapshot::AbstractSnapshot, id, [props,] p::Particles...)

        Create a $($(lowercase(String(H)))) particle collection for the given `snapshot` from multiple
        [`Particles`](@extref CosmoParticles.Particles).

        The dictionary keys are taken from the
        [`Particles`](@extref CosmoParticles.Particles)
        type.

        # Examples
        ```jldoctest
        julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
        true

        julia> snapshot = get_snapshot(sim, 2);

        julia> id = 1;

        julia> halo = $($(String(H)))(snapshot, id, Particles(:dm), Particles(:gas));

        julia> haskey(halo, :dm), haskey(halo, :gas)
        (true, true)
        ```
        """
        function $H(snapshot::AbstractSnapshot, id, props::AbstractDict, p::Particles, ps::Particles...)
            _assert_halo_id(id, $H)
            particles = _particles_dict(Particles, (q.type => q for q in (p, ps...)))
            return $H(snapshot, id, Dict{Symbol,Any}(props), particles)
        end
        function $H(snapshot::AbstractSnapshot, id, p::Particles, ps::Particles...)
            return $H(snapshot, id, Dict{Symbol,Any}(), p, ps...)
        end


        Base.copy(halo::$H) = $H(halo.snapshot, halo.id, copy(halo.props), copy(halo.particles))
        # `empty` keeps the properties of the halo, so that filtered halos keep them.
        Base.empty(halo::$H) = $H(halo.snapshot, halo.id, copy(halo.props), empty(halo.particles))
        function Base.:(==)(halo1::$H, halo2::$H)
            return halo1.snapshot == halo2.snapshot &&
                   halo1.id == halo2.id &&
                   halo1.particles == halo2.particles
        end
        Base.hash(halo::$H, h::UInt) =
            hash(halo.particles, hash(halo.id, hash(halo.snapshot, hash($(QuoteNode(H)), h))))

        function Base.propertynames(halo::$H, private::Bool=false)
            if private
                return [fieldnames($H) |> collect; :all; keys(halo) |> collect]
            else
                return [:snapshot; :id; :props; :all; keys(halo) |> collect]
            end
        end

        function Base.show(io::IO, halo::$H)
            print(io, $(String(H)), " ", halo.id)
        end

        function Base.show(io::IO, mime::MIME"text/plain", halo::$H)
            printstyled(io, $(String(H)); bold=true)
            print(io, " ", halo.id)
            _show_snapshot(io, get_snapshot(halo))
            CosmoParticles.show_properties(io, mime, halo)
        end
    end |> eval
end


"""
    CosmoParticles.translate_periodic(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}[, posprop::Symbol])

Translates the particles periodically along the simulation box borders to minimize the distances to `centerpos`.

The particle positions are not shifted if the simulation box is not periodic. In both cases, the returned
collection holds new arrays of the positions and shares the other properties with `pc`.

`centerpos` is given in the units of the particles. These are the units recorded in the collection (see
[`get_units`](@ref CosmoReaderBase.get_units)), and otherwise the units given by the keyword arguments.

The position property `posprop` defaults to the one recorded in the collection (see
[`AbstractSimulationParticleCollection`](@ref)), and otherwise to the identifier of the positions of the reader that
the collection holds (see [`property_identifiers`](@ref CosmoReaderBase.property_identifiers)).

# Keyword arguments
- `units::Symbol`: the units the particles were read in with, `:sim`, `:physical`, or `:comoving`. If the units
  of the collection are recorded, `units` has to be the recorded value. Defaults to the recorded units, or to
  `:physical` if no units are recorded.
- `unitful::Bool`: whether the particles were read in with unitful units. Defaults to the recorded value, or to
  `false` if no units are recorded.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 0.0)

julia> boxlengths(snapshot)
3-element Vector{Float64}:
 200.0
 200.0
 200.0

julia> pc = read_particles(snapshot, :dm, :pos);

julia> pc.dm.pos
3×6 Matrix{Float64}:
 198.0  160.0    4.0  100.0    6.0  100.0
 100.0   40.0  100.0  104.0  100.0  100.0
 100.0   40.0  100.0  100.0  100.0  100.0

julia> translate_periodic(pc, [10.0, 100.0, 100.0]).dm.pos
3×6 Matrix{Float64}:
  -2.0  -40.0    4.0  100.0    6.0  100.0
 100.0   40.0  100.0  104.0  100.0  100.0
 100.0   40.0  100.0  100.0  100.0  100.0
```
"""
function CosmoParticles.translate_periodic(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=_posprop(pc);
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
)
    _assert_known_frame(pc, "it cannot be translated periodically")
    resolved = _resolve_units(pc, units, unitful)
    snapshot = get_snapshot(pc)
    isperiodic(get_simulation(snapshot)) || return _copy_prop(pc, posprop)

    lengths = boxlengths(snapshot; resolved...)
    return _translate_periodic(pc, centerpos, lengths, posprop)
end


"""
    CosmoParticles.translate_periodic!(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}[, posprop::Symbol])

In-place version of [`translate_periodic`](@ref).

For the default of `posprop` and the possible keyword arguments, see [`translate_periodic`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 0.0)

julia> boxlengths(snapshot)
3-element Vector{Float64}:
 200.0
 200.0
 200.0

julia> pc = read_particles(snapshot, :dm, :pos);

julia> translate_periodic!(pc, [10.0, 100.0, 100.0]);

julia> pc.dm.pos
3×6 Matrix{Float64}:
  -2.0  -40.0    4.0  100.0    6.0  100.0
 100.0   40.0  100.0  104.0  100.0  100.0
 100.0   40.0  100.0  100.0  100.0  100.0
```
"""
function CosmoParticles.translate_periodic!(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=_posprop(pc);
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
)
    _assert_known_frame(pc, "it cannot be translated periodically")
    resolved = _resolve_units(pc, units, unitful)
    snapshot = get_snapshot(pc)
    isperiodic(get_simulation(snapshot)) || return pc

    lengths = boxlengths(snapshot; resolved...)
    return _translate_periodic!(pc, centerpos, lengths, posprop)
end


"""
    CosmoParticles.translate_periodic_to_center(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}[, posprop::Symbol])

Translates the specified property of the particles or collection to place `centerpos` at the origin.

The particles are translated periodically to place them closest to `centerpos`.
The particle positions are not shifted periodically if the simulation box is not periodic.
The recorded frame of the positions (see [`AbstractSimulationParticleCollection`](@ref)) is updated, so its
origin is at `centerpos`.

For the default of `posprop` and the possible keyword arguments, see [`translate_periodic`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 0.0)

julia> boxlengths(snapshot)
3-element Vector{Float64}:
 200.0
 200.0
 200.0

julia> pc = read_particles(snapshot, :dm, :pos);

julia> pc.dm.pos
3×6 Matrix{Float64}:
 198.0  160.0    4.0  100.0    6.0  100.0
 100.0   40.0  100.0  104.0  100.0  100.0
 100.0   40.0  100.0  100.0  100.0  100.0

julia> translate_periodic_to_center(pc, [10.0, 100.0, 100.0]).dm.pos
3×6 Matrix{Float64}:
 -12.0  -50.0  -6.0  90.0  -4.0  90.0
   0.0  -60.0   0.0   4.0   0.0   0.0
   0.0  -60.0   0.0   0.0   0.0   0.0
```
"""
function CosmoParticles.translate_periodic_to_center(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=_posprop(pc);
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
)
    _assert_known_frame(pc, "it cannot be translated periodically")
    resolved = _resolve_units(pc, units, unitful)
    snapshot = get_snapshot(pc)
    isperiodic(get_simulation(snapshot)) || return translate(pc, -centerpos, posprop)
    lengths = boxlengths(snapshot; resolved...)
    return _translate_periodic_to_center(pc, centerpos, lengths, posprop)
end


"""
    CosmoParticles.translate_periodic_to_center!(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}[, posprop::Symbol])

In-place version of [`translate_periodic_to_center`](@ref).

For the default of `posprop` and the possible keyword arguments, see [`translate_periodic`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 0.0)

julia> boxlengths(snapshot)
3-element Vector{Float64}:
 200.0
 200.0
 200.0

julia> pc = read_particles(snapshot, :dm, :pos);

julia> translate_periodic_to_center!(pc, [10.0, 100.0, 100.0]);

julia> pc.dm.pos
3×6 Matrix{Float64}:
 -12.0  -50.0  -6.0  90.0  -4.0  90.0
   0.0  -60.0   0.0   4.0   0.0   0.0
   0.0  -60.0   0.0   0.0   0.0   0.0
```
"""
function CosmoParticles.translate_periodic_to_center!(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=_posprop(pc);
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
)
    _assert_known_frame(pc, "it cannot be translated periodically")
    resolved = _resolve_units(pc, units, unitful)
    snapshot = get_snapshot(pc)
    isperiodic(get_simulation(snapshot)) || return translate!(pc, -centerpos, posprop)
    lengths = boxlengths(snapshot; resolved...)
    return _translate_periodic_to_center!(pc, centerpos, lengths, posprop)
end

# The forms with a period record the frame like the forms without one. The period has to be the box lengths in the
# units of the particles.
function CosmoParticles.translate_periodic(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
    prop::Symbol,
)
    _assert_box_period(pc, period)
    return _translate_periodic(pc, centerpos, period, prop)
end
function CosmoParticles.translate_periodic(pc::AbstractSimulationParticleCollection, centerpos, period)
    posprop = _posprop(pc)
    return _holds(pc, posprop) ? translate_periodic(pc, centerpos, period, posprop) : copy(pc)
end

function CosmoParticles.translate_periodic!(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
    prop::Symbol,
)
    _assert_box_period(pc, period)
    return _translate_periodic!(pc, centerpos, period, prop)
end
function CosmoParticles.translate_periodic!(pc::AbstractSimulationParticleCollection, centerpos, period)
    posprop = _posprop(pc)
    return _holds(pc, posprop) ? translate_periodic!(pc, centerpos, period, posprop) : pc
end

# Copy of `pc` with new arrays of the property `prop`, sharing the other properties.
function _copy_prop(pc::AbstractSimulationParticleCollection, prop::Symbol)
    pcnew = copy(pc)
    for (type, p) in pairs(pcnew)
        haskey(p, prop) || continue
        pnew = copy(p)
        pnew[prop] = copy(p[prop])
        pcnew[type] = pnew
    end
    return pcnew
end

function _translate_periodic(pc::AbstractSimulationParticleCollection, centerpos, period, prop::Symbol)
    pcnew = @invoke translate_periodic(pc::AbstractParticleCollection, centerpos, period, prop::Symbol)
    return _wrap_frame!(pcnew, centerpos, prop)
end
function _translate_periodic!(pc::AbstractSimulationParticleCollection, centerpos, period, prop::Symbol)
    @invoke translate_periodic!(pc::AbstractParticleCollection, centerpos, period, prop::Symbol)
    return _wrap_frame!(pc, centerpos, prop)
end

function CosmoParticles.translate_periodic_to_center(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
    prop::Symbol,
)
    _assert_box_period(pc, period)
    return _translate_periodic_to_center(pc, centerpos, period, prop)
end
function CosmoParticles.translate_periodic_to_center(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
)
    posprop = _posprop(pc)
    return _holds(pc, posprop) ? translate_periodic_to_center(pc, centerpos, period, posprop) : copy(pc)
end

function CosmoParticles.translate_periodic_to_center!(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
    prop::Symbol,
)
    _assert_box_period(pc, period)
    return _translate_periodic_to_center!(pc, centerpos, period, prop)
end
function CosmoParticles.translate_periodic_to_center!(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
)
    posprop = _posprop(pc)
    return _holds(pc, posprop) ? translate_periodic_to_center!(pc, centerpos, period, posprop) : pc
end

function _translate_periodic_to_center(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
    prop::Symbol,
)
    pcnew =
        @invoke translate_periodic_to_center(pc::AbstractParticleCollection, centerpos, period, prop::Symbol)
    _wrap_frame!(pcnew, centerpos, prop)
    return _translate_origin!(pcnew, -centerpos, prop)
end
function _translate_periodic_to_center!(
    pc::AbstractSimulationParticleCollection,
    centerpos,
    period,
    prop::Symbol,
)
    @invoke translate_periodic_to_center!(pc::AbstractParticleCollection, centerpos, period, prop::Symbol)
    _wrap_frame!(pc, centerpos, prop)
    return _translate_origin!(pc, -centerpos, prop)
end

# Throws if `pc` cannot be translated periodically with `period`: its positions have to be located in a periodic
# simulation box, and `period` has to be the box lengths in the recorded units of the particles.
function _assert_box_period(pc::AbstractSimulationParticleCollection, period)
    _assert_known_frame(pc, "it cannot be translated periodically")
    snapshot = get_snapshot(pc)
    isperiodic(get_simulation(snapshot)) || throw(
        ArgumentError(
            "the simulation box is not periodic, so the particles cannot be translated periodically",
        ),
    )
    recorded = _recorded_units(pc)
    isnothing(recorded) && return nothing
    lengths = boxlengths(snapshot; recorded...)
    all(period .≈ lengths) || throw(
        ArgumentError("the period $period is not the box lengths $lengths in the units of the particles"),
    )
    return nothing
end
