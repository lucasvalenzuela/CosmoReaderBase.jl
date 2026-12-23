function read_particles end

"""
    read_particles(snapshot::AbstractSnapshot[, type::Symbol[, props]]) -> SimulationParticleCollection
    read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}) -> SimulationParticleCollection

Returns particles in a snapshot with all or the specified properties.

If the particle type is given, only the particles of that type are read, and if one or more properties are passed
through `props` (as a `Symbol` or `AbstractVector` of `Symbol`s), only those properties are read, although readers
may return further properties. The returned collection holds exactly the requested particle types.

The value of `typeprops` is a vector of tuples or pairs in the format of
`[(:dm, [:pos, :vel]), (:gas, [:pos, :mass])]` or `[:dm => [:pos, :vel], :gas => [:pos, :mass]]`.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.
- `verbose::Bool=false`: whether the output should be verbose or not

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> pc = read_particles(snapshot, :dm, [:id, :mass])
SimulationParticleCollection at z = 1.0 in Box
dm: 6 Particles
 id mass

julia> pc.dm.mass
6-element Vector{Float64}:
 2.0
 2.0
 2.0
 2.0
 2.0
 2.0
```
"""
read_particles(::AbstractSnapshot)

# to implement:
# read_particles(snapshot::AbstractSnapshot)
# read_particles(snapshot::AbstractSnapshot, type::Symbol)
# read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}})
# read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, ids::AbstractVector)
# read_particles_in_cuboid(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, lowerleft::AbstractArray, upperright::AbstractArray)

function read_particles(snapshot::AbstractSnapshot, type::Symbol, prop::Symbol; kwargs...)
    read_particles(snapshot, [(type, [prop])]; kwargs...)
end
function read_particles(snapshot::AbstractSnapshot, type::Symbol, props::AbstractVector; kwargs...)
    read_particles(snapshot, [(type, props)]; kwargs...)
end

"""
    read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, ids::AbstractVector[, centerpos, radius]) -> SimulationParticleCollection

Returns the particles with the given IDs in a snapshot with the specified properties. The particles need not be in
the order of `ids`. Readers may return further properties; with `centerpos` and `radius`, the IDs used to select the
particles are not added.

With `centerpos` and `radius`, the particles are read within the cube of side length `2radius` around `centerpos`,
or within a larger volume depending on the reader, and then selected by their IDs, so particles with the given IDs
outside this volume are not returned. Particles are shifted across the box borders if the cube reaches across the
borders and the box is periodic.

# Keyword arguments
- `shift_to_center=false`: only with `centerpos` and `radius`. If `true`, the particle positions are shifted such
  that `centerpos` becomes the origin. Particles are shifted across the box borders if the box is periodic.
  `typeprops` has to request the positions for at least one particle type.

For the format of `typeprops` and further possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> pc = read_particles(snapshot, [:dm => [:id, :mass], :gas => [:id, :mass]], [1, 3, 8]);

julia> pc.dm.id
2-element Vector{Int64}:
 1
 3

julia> pc.gas.id
1-element Vector{Int64}:
 8
```
"""
read_particles(::AbstractSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractVector)

function read_particles(
    snapshot::AbstractSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    ids::AbstractVector,
    centerpos::AbstractVector,
    radius::Number;
    shift_to_center::Bool=false,
    kwargs...,
)
    _assert_unique_types(typeprops)
    _assert_positions(kwargs, centerpos, radius)
    idprop = _resolve_idprop(snapshot, typeprops)
    posprop = _resolve_posprop(snapshot, typeprops)
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    pc = read_particles_in_cuboid(
        snapshot,
        _add_prop(typeprops, idprop),
        centerpos .- radius,
        centerpos .+ radius;
        shift_to_center,
        kwargs...,
    )
    filter!(pc; ids, idprop)
    _delete_unrequested_prop!(pc, typeprops, idprop)
    _set_frame!(pc, shift_to_center ? collect(centerpos) : nothing, posprop, idprop; wrapcenter=centerpos)
    return pc
end

# Throws if the positions and lengths `vals` do not match the units given by the keyword arguments `kwargs`.
_assert_positions(kwargs, vals...) = foreach(
    v -> assert_pos_of_unit_type(v, get(kwargs, :units, :physical), get(kwargs, :unitful, false)),
    vals,
)

_add_prop(typeprops, prop) = [type => union(props, [prop]) for (type, props) in typeprops]

_throw_shift_without_positions(posprop::Symbol) = throw(
    ArgumentError(
        "shift_to_center=true requires the position property :$posprop, but no particle type has it",
    ),
)

# The shifted particles have to hold positions: `typeprops` has to request `posprop` for at least one type.
_assert_shift_has_positions(typeprops, posprop::Symbol, shift_to_center::Bool) =
    shift_to_center &&
    !isnothing(typeprops) &&
    !any(((_, props),) -> posprop in props, typeprops) &&
    _throw_shift_without_positions(posprop)

# Deletes `prop` from the particle types of `pc` for which `typeprops` does not request it.
function _delete_unrequested_prop!(pc::AbstractParticleCollection, typeprops, prop::Symbol)
    for (type, props) in typeprops
        prop in props || !haskey(pc, type) || delete!(pc[type], prop)
    end
    return pc
end

"""
    read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, geo::AbstractCosmoGeometry) -> SimulationParticleCollection
    read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, geo::CosmoHyperrectangle; exact=false) -> SimulationParticleCollection

Returns the particles within a given volume in a snapshot with the specified properties.

Particles are shifted across the box borders if the volume reaches across the borders and the box is periodic.

If `exact` is `false` for a hyperrectangle (e.g., rectangle or cuboid) volume, the particles can also lie slightly
outside the defined volume. This is particularly relevant for simulations with a Peano-Hilbert indexing method.

Readers may return further properties; the positions used to select the particles are not added.

# Keyword arguments
- `posprop::Symbol`: identifier of the positions by which the particles are selected. It has to be one of the
  identifiers of the position property of the reader (see
  [`position_property`](@ref CosmoReaderBase.position_property) and
  [`property_identifiers`](@ref CosmoReaderBase.property_identifiers)). Defaults to the identifier of the positions
  requested in `typeprops`, and otherwise to the position property of the reader.
- `shift_to_center=false`: if `true`, the particle positions are shifted such that the center of the cuboid
  enclosing `geo` becomes the origin. Particles are shifted across the box borders if the box is periodic.
  `typeprops` has to request the positions for at least one particle type.

For further possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> pc = read_particles(snapshot, [:dm => [:pos]], CosmoSphere([50.0, 50.0, 50.0], 3.0));

julia> pc.dm.pos
3×2 Matrix{Float64}:
 50.0  50.0
 52.0  50.0
 50.0  50.0
```
"""
function read_particles(
    snapshot::AbstractSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    geo::AbstractCosmoGeometry;
    posprop::Union{Symbol,Nothing}=nothing,
    shift_to_center::Bool=false,
    kwargs...,
)
    _assert_unique_types(typeprops)
    posprop = _resolve_posprop(snapshot, typeprops, posprop)
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    lowerleft, upperright = CosmoParticles.geometry_enclosing_corners(geo)
    _assert_positions(kwargs, lowerleft, upperright)
    pc = read_particles_in_cuboid(
        snapshot,
        _add_prop(typeprops, posprop),
        lowerleft,
        upperright;
        shift_to_center,
        kwargs...,
    )
    center = _cuboid_center(lowerleft, upperright)
    if shift_to_center
        geo = translate(geo, -center)
    end
    filter!(pc, geo, posprop)
    _delete_unrequested_prop!(pc, typeprops, posprop)
    _set_frame!(
        pc,
        shift_to_center ? center : nothing,
        posprop,
        _resolve_idprop(snapshot, typeprops);
        wrapcenter=center,
    )
    return pc
end

_cuboid_center(lowerleft, upperright) = @. 1 // 2 * (lowerleft + upperright)

# Returns the identifier of the property `prop` of the particles that a read from the snapshot uses for all
# particle types: `kwprop` if it is given, otherwise the identifier of `prop` requested in `typeprops`, and otherwise
# `prop`. `kind` describes the property in error messages.
function _resolve_identifier(snapshot::AbstractSnapshot, typeprops, prop::Symbol, kwprop, kind::String)
    identifiers = property_identifiers(snapshot, prop)
    requested = unique!(Symbol[p for (_, props) in typeprops for p in props if p in identifiers])
    length(requested) ≤ 1 || throw(
        ArgumentError(
            "the particle types request the $kind under different identifiers " *
            "($(join(repr.(requested), ", "))), but all particle types have to use the same one",
        ),
    )
    isnothing(kwprop) && return isempty(requested) ? prop : only(requested)
    kwprop in identifiers || throw(
        ArgumentError("$(repr(kwprop)) is not an identifier of the $kind $(repr(prop)) of the snapshot"),
    )
    (isempty(requested) || only(requested) === kwprop) || throw(
        ArgumentError(
            "the $kind are requested as $(repr(only(requested))), but the identifier $(repr(kwprop)) is given",
        ),
    )
    return kwprop
end

# Throws if a particle type appears more than once in `typeprops`.
function _assert_unique_types(typeprops)
    isnothing(typeprops) && return nothing
    types = [type for (type, _) in typeprops]
    allunique(types) && return nothing
    duplicate = first(t for t in types if count(==(t), types) > 1)
    throw(ArgumentError("the particle type $(repr(duplicate)) appears more than once in typeprops"))
end

_resolve_posprop(snapshot::AbstractSnapshot, typeprops, posprop=nothing) =
    _resolve_identifier(snapshot, typeprops, position_property(snapshot), posprop, "positions")
_resolve_idprop(snapshot::AbstractSnapshot, typeprops) =
    _resolve_identifier(snapshot, typeprops, id_property(snapshot), nothing, "IDs")

function read_particles(
    snapshot::AbstractSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    geo::CosmoHyperrectangle;
    posprop::Union{Symbol,Nothing}=nothing,
    shift_to_center::Bool=false,
    exact=false,
    kwargs...,
)
    _assert_unique_types(typeprops)
    posprop = _resolve_posprop(snapshot, typeprops, posprop)
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    lowerleft, upperright = CosmoParticles.geometry_enclosing_corners(geo)
    _assert_positions(kwargs, lowerleft, upperright)
    readprops = exact ? _add_prop(typeprops, posprop) : typeprops
    pc = read_particles_in_cuboid(snapshot, readprops, lowerleft, upperright; shift_to_center, kwargs...)
    center = _cuboid_center(lowerleft, upperright)
    if exact
        if shift_to_center
            geo = translate(geo, -center)
        end
        filter!(pc, geo, posprop)
        _delete_unrequested_prop!(pc, typeprops, posprop)
    end
    _set_frame!(
        pc,
        shift_to_center ? center : nothing,
        posprop,
        _resolve_idprop(snapshot, typeprops);
        wrapcenter=center,
    )
    return pc
end

"""
    read_particles!(halo::AbstractHalo, typeprops::AbstractVector{<:Union{Tuple,Pair}}[, minradius])
    read_particles!(halo::AbstractHalo, typeprops::AbstractVector{<:Union{Tuple,Pair}}, sphere::CosmoSphere)
    read_particles!(halo::AbstractHalo, pc::AbstractSimulationParticleCollection[, typeprops][, minradius])
    read_particles!(halo::AbstractHalo, pc::AbstractSimulationParticleCollection, typeprops, sphere::CosmoSphere)

Reads the particles of the given halo with the specified properties into `halo` and returns `halo`.

The first method reads out the particles including at least all the particles within the
given `minradius` (times the scaling factor `rscale`, see the keyword arguments), depending on
the most performant read-out method.
The second method in contrast filters the particles to only include those located within
the radius of the [`CosmoSphere`](@extref CosmoParticles.CosmoSphere) (created by `CosmoSphere(radius)`). The sphere is placed at the center of the
halo, so its center has to be at the origin. This also applies to a `CosmoSphere` passed to the fourth method.
For the first and second methods, readers may return further properties; the positions and IDs used to select the
particles are not added.

For the third and fourth methods, the particles are purely read from the particle collection `pc`. If `typeprops`
are not given or `nothing`, all available particle types and properties are filtered. The particles of `halo` have
exactly the properties requested in `typeprops`: the positions and IDs used to select them are not added. The
particles keep the
units of `pc`, which are the units recorded in `pc` (see [`get_units`](@ref CosmoReaderBase.get_units)), and
otherwise the units given by the keyword arguments.

Particles are shifted across the box borders if the halo reaches across the borders and the box is periodic.
If `pc` is a halo or its positions are relative to an origin, e.g., if it was read with `shift_to_center=true`, the
positions are kept in the frame of `pc` unless `shift_to_center=true`, which shifts them to the center of `halo`.

The units and the frame of the positions are recorded in `halo.props`, see
[`AbstractSimulationParticleCollection`](@ref). Translating the positions of `pc` with
[`translate`](@extref CosmoParticles.translate), [`translate!`](@extref CosmoParticles.translate!),
[`translate_periodic_to_center`](@ref CosmoParticles.translate_periodic_to_center), or
[`translate_periodic_to_center!`](@ref CosmoParticles.translate_periodic_to_center!) updates the recorded origin, so
the particles of `halo` are still selected correctly from the translated `pc`.

# Optional arguments
- `minradius`: A `Number` or a radius property of the halo as a `Symbol` to indicate what cubic volume around the
  halo's center should be read in. When a `Number` is passed, the units are assumed to be identical to the ones
  requested of the particles to read in.

# Keyword arguments
- `units::Symbol=:physical` and `unitful::Bool=false`: units of the particles, see
  [`read_particles(::AbstractSnapshot)`](@ref). When reading from `pc`, they default to the units recorded in
  `pc` and have to match them.
- `shift_to_center::Bool=false`: if `true`, the particle positions are shifted such that the center of the halo
  becomes the origin. Particles are shifted across the box borders if the box is periodic. The particles have to
  include the positions, i.e., `typeprops` has to request them for at least one particle type.
- `posprop::Symbol`: name of the position property used to wrap, shift, and select the particles.
  - When reading from the snapshot, it has to be one of the identifiers of the position property of the reader (see
    [`position_property`](@ref CosmoReaderBase.position_property) and
    [`property_identifiers`](@ref CosmoReaderBase.property_identifiers)). It defaults to the identifier of the
    positions requested in `typeprops`, and otherwise to the position property of the reader. The particle IDs
    are read under the identifier requested in `typeprops` in the same way.
  - When reading from `pc`, it defaults to the position property recorded in `pc` (see
    [`AbstractSimulationParticleCollection`](@ref)), otherwise to the identifier of the positions of the reader
    that `pc` holds, and otherwise to the position property of the reader.
- `idprop::Symbol`: name of the ID property by which the particles of `pc` are selected. Defaults to the identifier
  of the IDs of the reader that `pc` holds (see [`id_property`](@ref CosmoReaderBase.id_property)), and otherwise
  to the ID property of the reader.
- `rscale::Real=1`: factor by which `minradius` is multiplied to determine the volume to read in. This is
  especially relevant for when `minradius` is a halo property.
- `readall::Bool=false`: if `true`, all particles within the volume are returned instead of only the particles
  belonging to the halo. The volume is the cube read from the snapshot for `(halo, typeprops, minradius)`, and
  otherwise the sphere given by `minradius` (times `rscale`) or `sphere`.
- `sortalg=Base.Sort.DEFAULT_UNSTABLE`: algorithm used where the particle IDs of the halo are sorted, passed as
  `alg` to [`sort!`](@extref Base.sort!) or [`sort`](@extref Base.sort).
- `sorted_ids::Bool=false`: `true` declares that the IDs of each particle type of `pc` are sorted in ascending order
  without repeated values. The particles of the halo are then searched in the IDs instead of checking all of them,
  which is much faster for halos with few particles compared with `pc`. The declaration is not checked, and with
  unsorted IDs, the selected particles are wrong.

Each method accepts the following keyword arguments:

| Method                               | Keyword arguments                                                                       |
|:-------------------------------------|:----------------------------------------------------------------------------------------|
| `(halo, typeprops)`                  | `units`, `unitful`, `shift_to_center`, `posprop`, reader keywords                       |
| `(halo, typeprops, minradius)`       | `units`, `unitful`, `shift_to_center`, `posprop`, `rscale`, `readall`, `sortalg`, reader keywords |
| `(halo, typeprops, sphere)`          | `units`, `unitful`, `shift_to_center`, `posprop`, `readall`, `sortalg`, reader keywords |
| `(halo, pc[, typeprops])`            | `units`, `unitful`, `shift_to_center`, `posprop`, `idprop`, `sortalg`, `sorted_ids`     |
| `(halo, pc[, typeprops], minradius)` | `units`, `unitful`, `shift_to_center`, `posprop`, `idprop`, `rscale`, `readall`, `sortalg`, `sorted_ids` |
| `(halo, pc, typeprops, sphere)`      | `units`, `unitful`, `shift_to_center`, `posprop`, `idprop`, `readall`, `sortalg`, `sorted_ids` |

The reader keywords, such as `verbose` (see [`read_particles(::AbstractSnapshot)`](@ref)), are passed on to the
reader's method for reading the particles from the snapshot. Readers that read the particles of a halo directly (see
[`reads_halo_particles`](@ref CosmoReaderBase.reads_halo_particles)) receive them in
[`read_halo_particles`](@ref CosmoReaderBase.read_halo_particles), unless `readall=true`. For the other readers, they
are passed to
[`read_particles(snapshot, typeprops, ids)`](@ref read_particles(::AbstractSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractVector))
for `(halo, typeprops)`, and to [`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid) otherwise.
The reader also receives `units` and `unitful`, and for `minradius` and `sphere` also `shift_to_center`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> halo = Halo(snapshot, 2);

julia> read_particles!(halo, [:dm => [:pos, :mass], :gas => [:pos, :mass]])
Halo 2 at z = 1.0 in Box
dm: 1 Particles
 mass pos
gas: 1 Particles
 mass pos
```
"""
function read_particles!(
    halo::AbstractHalo,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    shift_to_center::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
    posprop::Union{Symbol,Nothing}=nothing,
    kwargs...,
)
    _assert_unique_types(typeprops)
    posprop = _resolve_posprop(get_snapshot(halo), typeprops, posprop)
    idprop = _resolve_idprop(get_snapshot(halo), typeprops)
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    snapshot = get_snapshot(halo)
    pc = if reads_halo_particles(snapshot)
        read_halo_particles(halo, typeprops; units, unitful, kwargs...)
    else
        read_particles(snapshot, typeprops, read_particle_ids(halo); units, unitful, kwargs...)
    end
    _copy_particles!(halo, pc, (; units, unitful), nothing, posprop, idprop)
    _translate_periodic_to_halo!(halo, posprop, shift_to_center)
    return halo
end

# Replaces the particles of `halo` by those of `pc`, and records their units, the frame of their positions, and their
# ID property.
function _copy_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
    u::NamedTuple,
    origin,
    posprop::Symbol,
    idprop::Symbol;
    wrapcenter=nothing,
)
    copy!(halo, pc)
    record_units!(halo, u.units, u.unitful)
    _set_frame!(halo, origin, posprop, idprop; wrapcenter)
    return halo
end

# Wraps the positions in the box frame around the halo center for periodic boxes, and shifts them to the center
# if `shift_to_center=true`. Collections without positions are left as they are.
function _translate_periodic_to_halo!(halo::AbstractHalo, posprop::Symbol, shift_to_center::Bool)
    if !any(p -> haskey(p, posprop), values(halo))
        shift_to_center && _throw_shift_without_positions(posprop)
        return halo
    end
    centerpos = _halo_center(halo; get_units(halo)...)
    if shift_to_center
        translate_periodic_to_center!(halo, centerpos, posprop)
    else
        translate_periodic!(halo, centerpos, posprop)
    end
    return halo
end

_get_val_or_halo_prop(val::Number, _, _, _) = val
_get_val_or_halo_prop(prop::Symbol, halo, units, unitful) = read_prop(halo, prop; units, unitful)

_halo_center(halo::AbstractHalo; kwargs...) =
    read_prop(halo, position_property(get_snapshot(halo), typeof(halo)); kwargs...)


# from simulation within radius
function read_particles!(
    halo::AbstractHalo,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    radius::Union{Number,Symbol};
    rscale::Real=1,
    units::Symbol=:physical,
    unitful::Bool=false,
    readall::Bool=false,
    shift_to_center::Bool=false,
    posprop::Union{Symbol,Nothing}=nothing,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
    kwargs...,
)
    _assert_unique_types(typeprops)
    snapshot = get_snapshot(halo)
    posprop = _resolve_posprop(snapshot, typeprops, posprop)
    idprop = _resolve_idprop(snapshot, typeprops)
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    radius isa Number && assert_pos_of_unit_type(radius, units, unitful)

    centerpos = _halo_center(halo; units, unitful)
    r = rscale * _get_val_or_halo_prop(radius, halo, units, unitful)
    # all particles of the halo include the ones within the radius
    !readall &&
        reads_halo_particles(snapshot) &&
        return read_particles!(halo, typeprops; units, unitful, shift_to_center, posprop, kwargs...)

    pc = read_particles_in_cuboid(
        snapshot,
        readall ? typeprops : _add_prop(typeprops, idprop),
        centerpos .- r,
        centerpos .+ r;
        units,
        unitful,
        shift_to_center,
        kwargs...,
    )

    if !readall
        ids = sort!(read_particle_ids(halo); alg=sortalg)
        filter!(pc; ids, idprop)
        _delete_unrequested_prop!(pc, typeprops, idprop)
    end

    _copy_particles!(
        halo,
        pc,
        (; units, unitful),
        shift_to_center ? centerpos : nothing,
        posprop,
        idprop;
        wrapcenter=centerpos,
    )
    return halo
end

# The sphere is placed at the center of the halo.
_assert_centered_at_origin(sphere::CosmoSphere) =
    all(iszero, sphere.center) || throw(
        ArgumentError(
            "the sphere must be centered at the origin, since it is placed at the center of the halo",
        ),
    )

# The radius of a sphere is the exact radius of the selection.
_assert_no_rscale(kwargs) =
    haskey(kwargs, :rscale) && throw(
        ArgumentError("the keyword argument rscale cannot be used with a CosmoSphere, whose radius is exact"),
    )

# from simulation within sphere
function read_particles!(
    halo::AbstractHalo,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    sphere::CosmoSphere;
    units::Symbol=:physical,
    unitful::Bool=false,
    shift_to_center::Bool=false,
    posprop::Union{Symbol,Nothing}=nothing,
    kwargs...,
)
    _assert_centered_at_origin(sphere)
    _assert_no_rscale(kwargs)
    posprop = _resolve_posprop(get_snapshot(halo), typeprops, posprop)
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    readprops = _add_prop(typeprops, posprop)
    read_particles!(halo, readprops, sphere.radius; units, unitful, shift_to_center, posprop, kwargs...)
    if !shift_to_center
        centerpos = _halo_center(halo; units, unitful)
        sphere = translate(sphere, centerpos)
    end
    filter!(halo, sphere, posprop)
    _delete_unrequested_prop!(halo, typeprops, posprop)

    return halo
end

# Throws if a particle type of `pc` selected by `typeprops` (all types if `nothing`) does not have the property
# `prop`, which `purpose` requires.
# Throws if `pc` lacks a particle type or property requested in `typeprops`.
_assert_holds_requested(_::AbstractParticleCollection, ::Nothing) = nothing
function _assert_holds_requested(pc::AbstractParticleCollection, typeprops)
    for (type, props) in typeprops
        haskey(pc, type) || throw(ArgumentError("the particle collection has no particle type :$type"))
        for prop in props
            haskey(pc[type], prop) ||
                throw(ArgumentError("particle type :$type of the particle collection has no property :$prop"))
        end
    end
    return nothing
end

# Whether the particles selected by `typeprops` from `pc` hold the property `prop`.
_selects_prop(pc::AbstractParticleCollection, ::Nothing, prop::Symbol) = _holds(pc, prop)
_selects_prop(_::AbstractParticleCollection, typeprops, prop::Symbol) =
    any(((_, props),) -> prop in props, typeprops)

function _assert_has_prop(pc::AbstractParticleCollection, typeprops, prop::Symbol, purpose::String)
    types = isnothing(typeprops) ? keys(pc) : (type for (type, _) in typeprops)
    for type in types
        haskey(pc, type) &&
            !haskey(pc[type], prop) &&
            throw(
                ArgumentError(
                    "$purpose requires the property :$prop, but particle type :$type does not have it",
                ),
            )
    end
    return nothing
end

# Returns the mask of the particles `p` within `sphere` that have one of the `ids`, or all particles within `sphere` if
# `ids` is `nothing`. With the box lengths `period`, the distances to the center of `sphere` are those to the closest
# periodic images of the particles, as after `translate_periodic`.
function _halo_mask(
    p::AbstractParticles,
    sphere,
    posprop::Symbol,
    ids,
    idprop::Symbol,
    period,
    sortalg,
    sorted_ids,
)
    pos = p[posprop]
    if !isnothing(ids)
        pids = p[idprop]
        # Few IDs of the halo compared with sorted particle IDs are found by searching them in the particle IDs, and
        # only the particles found are tested for the sphere. Otherwise, the positions of all particles are tested
        # first, which is faster than stepping through all particle IDs. Checking unsorted IDs stops at the first
        # decrease.
        if 50 * length(ids) ≤ length(pids) && firstindex(pids) == 1 && (sorted_ids || issorted(pids; lt=(≤)))
            found = CosmoParticles.findall_in_sorted(pids, issorted(ids) ? ids : sort(ids; alg=sortalg))
            return _mask_in_sphere(pos, found, length(pids), sphere, period)
        end
    end
    mask =
        isnothing(period) ? CosmoParticles.mask_in(pos, sphere) :
        _periodic_mask_in(pos, sphere.center, sphere.radius, period)
    isnothing(ids) && return mask
    return _mask_ids!(mask, p[idprop], ids, sortalg)
end

# Keeps the particles of `mask` whose ID is in `ids`; only the IDs of the particles in `mask` are looked up.
# `findall_in` merges sorted arrays and otherwise builds a `Set` from `ids`, so `ids` is sorted only if the IDs to look
# up are sorted. The particle types are filtered in parallel, so a sorted copy of the shared `ids` is used.
function _mask_ids!(mask::BitVector, pids::AbstractVector, ids::AbstractVector, sortalg)
    inds = findall(mask)
    offset = firstindex(pids) - 1
    sub = map(i -> pids[i + offset], inds)
    sortedids = issorted(sub) && !issorted(ids) ? sort(ids; alg=sortalg) : ids
    fill!(mask, false)
    mask[inds[CosmoParticles.findall_in(sub, sortedids)]] .= true
    return mask
end

function _periodic_mask_in(pos::AbstractMatrix{<:Number}, center, radius::Number, period)
    size(pos, 1) == length(center) || throw(
        DimensionMismatch(
            "the sphere is $(length(center))-dimensional, but the positions have $(size(pos, 1)) rows",
        ),
    )
    T = nonmissingtype(eltype(pos))
    mask = BitVector(undef, size(pos, 2))
    r² = _in_postype(T, radius)^2
    return _periodic_mask_in!(mask, pos, Tuple(convert.(T, center)), Tuple(convert.(T, period)), r²)
end

function _periodic_mask_in!(mask::BitVector, pos::AbstractMatrix, c::NTuple{N}, L::NTuple{N}, r²) where {N}
    Lhalf = L ./ 2
    j₀ = firstindex(pos, 1)
    for (k, i) in enumerate(axes(pos, 2))
        s = zero(nonmissingtype(eltype(pos)))^2
        for n in 1:N
            s += _wrap_periodic(pos[j₀ + n - 1, i] - c[n], L[n], Lhalf[n])^2
        end
        mask[k] = s ≤ r²
    end
    return mask
end

# The coordinate difference to the closest periodic image, as after `translate_periodic`. It is computed without
# branches, which would be mispredicted for particles in no spatial order.
_wrap_periodic(Δ, L, Lhalf) = ifelse(Δ > Lhalf, Δ - L, ifelse(-Δ > Lhalf, Δ + L, Δ))

# Returns the mask of the `n` particles with the positions `pos` whose indices `inds` lie within `sphere`. With the box
# lengths `period`, the distances are those to the closest periodic images, as in `_periodic_mask_in`; otherwise, they
# are those of `CosmoParticles.mask_in`.
function _mask_in_sphere(
    pos::AbstractMatrix{<:Number},
    inds::AbstractVector{<:Integer},
    n::Integer,
    sphere,
    period,
)
    size(pos, 1) == length(sphere.center) || throw(
        DimensionMismatch(
            "the sphere is $(length(sphere.center))-dimensional, but the positions have $(size(pos, 1)) rows",
        ),
    )
    T = nonmissingtype(eltype(pos))
    c, L =
        isnothing(period) ? (Tuple(_in_postype(T, sphere.center)), nothing) :
        (Tuple(convert.(T, sphere.center)), Tuple(convert.(T, period)))
    return _mask_in_sphere!(falses(n), pos, inds, c, L, _in_postype(T, sphere.radius)^2)
end

# Returns `x` in the number type `T` of positions if it is a floating-point type, as `CosmoParticles.mask_in` compares
# positions with the values of a geometry. The center and the period of periodic boxes are always converted, as by
# `translate_periodic`.
_in_postype(::Type{T}, x) where {T} = _is_float_type(T) ? convert.(T, x) : x
_is_float_type(T::Type) = isconcretetype(T) && T <: Number && typeof(float(oneunit(T))) === T

function _mask_in_sphere!(mask::BitVector, pos::AbstractMatrix, inds, c::NTuple{N}, L, r²) where {N}
    Lhalf = isnothing(L) ? nothing : L ./ 2
    j₀ = firstindex(pos, 1)
    i₀ = firstindex(pos, 2) - 1
    for k in inds
        s = zero(nonmissingtype(eltype(pos)))^2
        for n in 1:N
            Δ = pos[j₀ + n - 1, i₀ + k] - c[n]
            s += (isnothing(L) ? Δ : _wrap_periodic(Δ, L[n], Lhalf[n]))^2
        end
        mask[k] = s ≤ r²
    end
    return mask
end

# Throws if `pc` belongs to a different snapshot than `halo`. A collection without a snapshot is not checked.
_assert_same_snapshot(::AbstractHalo, ::AbstractParticleCollection) = nothing
function _assert_same_snapshot(halo::AbstractHalo, pc::AbstractSimulationParticleCollection)
    get_snapshot(pc) == get_snapshot(halo) ||
        throw(ArgumentError("the particle collection belongs to a different snapshot than the halo"))
    return nothing
end

# Returns the position, in coordinates of the box, that the positions of `pc` are wrapped around: the recorded one,
# otherwise the center of a halo, and otherwise the center of the box.
function _wrapcenter(pc::AbstractParticleCollection, snapshot::AbstractSnapshot, u::NamedTuple)
    pc isa AbstractSimulationParticleCollection &&
        haskey(pc.props, :_wrapcenter) &&
        return pc.props[:_wrapcenter]
    pc isa AbstractHalo && return _halo_center(pc; u...)
    return _cuboid_center(boxcorners(snapshot; u...)...)
end

# Returns the center of `halo` in the frame of the positions of `pc`, the same center in coordinates of the box, and
# whether `pc` has to be wrapped around the center to contain all particles within `radius` of it. In periodic
# boxes, the center is the periodic image closest to the position that `pc` is wrapped around.
function _halo_in_frame(halo::AbstractHalo, pc::AbstractParticleCollection, u::NamedTuple, radius=nothing)
    snapshot = get_snapshot(halo)
    center = _halo_center(halo; u...)
    wrap = false
    if isperiodic(get_simulation(snapshot))
        wrapcenter = _wrapcenter(pc, snapshot, u)
        lengths = boxlengths(snapshot; u...)
        Δ = center .- wrapcenter
        Δ = Δ .- lengths .* round.(Δ ./ lengths)
        center = wrapcenter .+ Δ
        # the positions of a halo without a recorded frame are not known to be wrapped around its center
        wrap =
            (pc isa AbstractHalo && !haskey(pc.props, :_wrapcenter)) ||
            (!isnothing(radius) && any(abs.(Δ) .+ radius .≥ lengths ./ 2))
    end
    origin = _origin(pc)
    return (isnothing(origin) ? center : center .- origin), center, wrap
end

"""
    CosmoReaderBase.get_center(halo::AbstractHalo; posprop::Symbol) -> AbstractVector

Returns the center of the halo or subhalo in the coordinates and units of its particles.

This is the origin for particles read with `shift_to_center=true`, and otherwise the position of the halo in the
simulation box. If the particles have been translated since, the center is translated with them. The units of the
particles have to be recorded, as they are by [`read_particles!`](@ref). The center is unknown after the positions have
been rotated.

# Keyword arguments
- `posprop::Symbol`: the position property of the particles; by default, the one that the particles were read with

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> halo = Halo(get_snapshot(sim, 2), 1);

julia> read_particles!(halo, [:dm => [:pos]]);

julia> CosmoReaderBase.get_center(halo) == read_prop(halo, :pos)
true

julia> read_particles!(halo, [:dm => [:pos]]; shift_to_center=true);

julia> iszero(CosmoReaderBase.get_center(halo))
true
```
"""
function get_center(halo::AbstractHalo; posprop::Symbol=_posprop(halo))
    u = get_units(halo)
    isnothing(u) && throw(ArgumentError("the units of the particles of the halo are not recorded"))
    _assert_known_frame(halo, "the center of the halo cannot be determined")
    _assert_frame_posprop(halo, posprop)
    return first(_halo_in_frame(halo, halo, u))
end

# Throws if the recorded frame of `pc` refers to a position property other than `posprop`.
function _assert_frame_posprop(pc::AbstractParticleCollection, posprop::Symbol)
    (!_frame_recorded(pc) || _posprop(pc) === posprop) || throw(
        ArgumentError(
            "the frame of the positions of the particle collection refers to the position property " *
            ":$(_posprop(pc)), not to :$posprop",
        ),
    )
    return nothing
end

# Position and ID properties of a collection read from `snapshot`, see `_posprop`, `_idprop`, and
# `_present_identifier`.
_collection_posprop(pc::AbstractSimulationParticleCollection, ::AbstractSnapshot) = _posprop(pc)
_collection_posprop(pc::AbstractParticleCollection, snapshot::AbstractSnapshot) =
    _present_identifier(pc, snapshot, position_property(snapshot), AbstractParticles, "positions")
_collection_idprop(pc::AbstractSimulationParticleCollection, ::AbstractSnapshot) = _idprop(pc)
_collection_idprop(pc::AbstractParticleCollection, snapshot::AbstractSnapshot) =
    _present_identifier(pc, snapshot, id_property(snapshot), AbstractParticles, "IDs")

# from particle collection
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing}=nothing;
    shift_to_center::Bool=false,
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
    posprop::Symbol=_collection_posprop(pc, get_snapshot(halo)),
    idprop::Symbol=_collection_idprop(pc, get_snapshot(halo)),
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
    sorted_ids::Bool=false,
)
    _assert_unique_types(typeprops)
    _assert_same_snapshot(halo, pc)
    _assert_known_frame(pc, "halo particles cannot be read from it")
    _assert_holds_requested(pc, typeprops)
    _assert_has_prop(pc, typeprops, idprop, "selecting the particles of the halo by their IDs")
    haspos = _selects_prop(pc, typeprops, posprop)
    shift_to_center && !haspos && _throw_shift_without_positions(posprop)
    haspos && _assert_frame_posprop(pc, posprop)
    u = _resolve_units(pc, units, unitful)
    ids = sort!(read_particle_ids(halo); alg=sortalg)
    pc_halo =
        sorted_ids ? filter(p -> CosmoParticles.findall_in_sorted(p[idprop], ids), pc; affect=typeprops) :
        filter(pc; ids, idprop, affect=typeprops)
    _copy_particles!(halo, pc_halo, u, _origin(pc), posprop, idprop)

    if haspos
        # the halo can lie across the border of the region that `pc` is wrapped to
        centerpos, _, _ = _halo_in_frame(halo, pc, u)
        if shift_to_center
            translate_periodic_to_center!(halo, centerpos, posprop)
        else
            translate_periodic!(halo, centerpos, posprop)
        end
    end
    return halo
end

# from particle collection within radius
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractSimulationParticleCollection,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing},
    radius::Union{Number,Symbol};
    rscale::Real=1,
    shift_to_center::Bool=false,
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
    posprop::Symbol=_collection_posprop(pc, get_snapshot(halo)),
    idprop::Symbol=_collection_idprop(pc, get_snapshot(halo)),
    readall::Bool=false,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
    sorted_ids::Bool=false,
)
    _assert_unique_types(typeprops)
    _assert_same_snapshot(halo, pc)
    _assert_known_frame(pc, "halo particles cannot be read from it")
    _assert_holds_requested(pc, typeprops)
    _assert_has_prop(pc, typeprops, posprop, "selecting the particles within a radius")
    readall || _assert_has_prop(pc, typeprops, idprop, "selecting the particles of the halo by their IDs")
    _assert_shift_has_positions(typeprops, posprop, shift_to_center)
    u = _resolve_units(pc, units, unitful)
    radius isa Number && assert_pos_of_unit_type(radius, u.units, u.unitful)
    r = rscale * _get_val_or_halo_prop(radius, halo, u.units, u.unitful)

    _assert_frame_posprop(pc, posprop)
    centerpos, wrapcenter, wrap = _halo_in_frame(halo, pc, u, r)
    # if the sphere reaches across the border of the region that `pc` is wrapped to, the particles are selected by
    # their distances to the closest periodic images, and only the positions of the selected particles are wrapped
    period = wrap ? boxlengths(get_snapshot(halo); u...) : nothing

    # the positions and IDs select the particles, and only the requested properties are copied
    sphere = CosmoHypersphere(centerpos, r)
    ids = readall ? nothing : read_particle_ids(halo)
    pc_halo = filter(
        p -> _halo_mask(p, sphere, posprop, ids, idprop, period, sortalg, sorted_ids),
        pc;
        affect=typeprops,
    )
    if wrap
        for p in values(pc_halo)
            haskey(p, posprop) && translate_periodic!(p, centerpos, period, posprop)
        end
    end

    _copy_particles!(halo, pc_halo, u, _origin(pc), posprop, idprop; wrapcenter)
    if shift_to_center
        any(p -> haskey(p, posprop), values(halo)) || _throw_shift_without_positions(posprop)
        translate!(halo, -centerpos, posprop)
    end
    return halo
end

# from particle collection within sphere; the selection within the radius is already exact
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractSimulationParticleCollection,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing},
    sphere::CosmoSphere;
    kwargs...,
)
    _assert_centered_at_origin(sphere)
    _assert_no_rscale(kwargs)
    return read_particles!(halo, pc, typeprops, sphere.radius; kwargs...)
end



# from particle collection within radius without specifying typeprops
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractSimulationParticleCollection,
    radius::Union{Number,Symbol};
    kwargs...,
)
    read_particles!(halo, pc, nothing, radius; kwargs...)
end

"""
    CosmoReaderBase.position_property(snapshot::AbstractSnapshot, T::Type=AbstractParticles) -> Symbol

Returns the name of the property that holds the positions in the snapshot: of the particles for
`T<:AbstractParticles`, and of the halos or subhalos for `T<:Halo` or `T<:Subhalo`.

The reader selects particles within a volume by the position property of the particles (see
[`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid)). It is the default position property
of [`read_particles`](@ref) with a volume, [`read_particles!`](@ref), and the periodic translations of
[`SimulationParticleCollection`](@ref)s, such as [`translate_periodic`](@ref CosmoParticles.translate_periodic). The
position property of halos and subhalos gives their centers, e.g., for [`read_particles!`](@ref).

The default methods return `:pos`, and readers whose positions have another name implement this method.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.position_property(get_snapshot(sim, 2))
:pos

julia> CosmoReaderBase.position_property(get_snapshot(sim, 2), Halo)
:pos
```
"""
position_property(::AbstractSnapshot, ::Type{<:Union{AbstractParticles,AbstractHalo}}=AbstractParticles) =
    :pos

"""
    CosmoReaderBase.id_property(snapshot::AbstractSnapshot, T::Type=AbstractParticles) -> Symbol

Returns the name of the property that holds the IDs in the snapshot: of the particles for `T<:AbstractParticles`,
and of the halos or subhalos for `T<:Halo` or `T<:Subhalo`.

The ID property of the particles is the property by which [`read_particles!`](@ref) selects the particles of a halo.
The ID property of the halos and subhalos is the property of [`Halos`](@ref) and [`Subhalos`](@ref) that indexing
them uses to create a [`Halo`](@ref) or [`Subhalo`](@ref).

The default methods return `:id`, and readers whose IDs have another name implement this method.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.id_property(get_snapshot(sim, 2))
:id

julia> CosmoReaderBase.id_property(get_snapshot(sim, 2), Subhalo)
:id
```
"""
id_property(::AbstractSnapshot, ::Type{<:Union{AbstractParticles,AbstractHalo}}=AbstractParticles) = :id

"""
    CosmoReaderBase.velocity_property(snapshot::AbstractSnapshot, T::Type=AbstractParticles) -> Symbol

Returns the name of the property that holds the velocities in the snapshot: of the particles for
`T<:AbstractParticles`, and of the halos or subhalos for `T<:Halo` or `T<:Subhalo`.

[`rotate`](@extref CosmoParticles.rotate) and [`rotate!`](@extref CosmoParticles `LinearAlgebra.rotate!`) of
[`SimulationParticleCollection`](@ref)s without properties rotate the velocity property of the particles together
with the position property, under the identifier that the collection holds (see
[`property_identifiers`](@ref CosmoReaderBase.property_identifiers)).

The default methods return `:vel`, and readers whose velocities have another name implement this method.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.velocity_property(get_snapshot(sim, 2))
:vel
```
"""
velocity_property(::AbstractSnapshot, ::Type{<:Union{AbstractParticles,AbstractHalo}}=AbstractParticles) =
    :vel

"""
    CosmoReaderBase.property_identifiers(snapshot::AbstractSnapshot, prop::Symbol, T::Type=AbstractParticles) -> Vector{Symbol}

Returns all identifiers that refer to the same property as `prop` in the snapshot, including `prop`: of the
particles for `T<:AbstractParticles`, and of the halos or subhalos for `T<:Halo` or `T<:Subhalo`.

The identifiers of the position and ID properties (see [`position_property`](@ref CosmoReaderBase.position_property)
and [`id_property`](@ref CosmoReaderBase.id_property)) determine under which name the positions and IDs are used:
- [`read_particles`](@ref) with a volume and [`read_particles!`](@ref) from the snapshot select, wrap, and shift the
  particles by the identifier of the positions requested in `typeprops`, and select them by the identifier of the
  IDs requested in `typeprops`.
- [`read_particles!`](@ref) from a particle collection, the periodic translations of
  [`SimulationParticleCollection`](@ref)s, such as [`translate_periodic`](@ref CosmoParticles.translate_periodic),
  and indexing [`Halos`](@ref) and [`Subhalos`](@ref) use the identifier of the positions or IDs that the
  collection holds.

The reader's [`read_particles_in_cuboid`](@ref CosmoReaderBase.read_particles_in_cuboid) therefore has to wrap and
shift the positions under each identifier requested in `typeprops`.

The default methods return `[prop]`. Readers whose position or ID properties have several identifiers implement
this method for them, e.g., with [`ConfigManager.propertyidentifiers`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.property_identifiers(get_snapshot(sim, 2), :pos)
2-element Vector{Symbol}:
 :Coordinates
 :pos

julia> pc = read_particles(get_snapshot(sim, 2), [:gas => [:Coordinates]], CosmoSphere([50.0, 50.0, 50.0], 1.5));

julia> pc.gas.Coordinates
3×1 Matrix{Float64}:
 50.0
 51.0
 50.0
```
"""
property_identifiers(
    ::AbstractSnapshot,
    prop::Symbol,
    ::Type{<:Union{AbstractParticles,AbstractHalo}}=AbstractParticles,
) = [prop]

function read_particles_in_cuboid end

"""
    CosmoReaderBase.read_particles_in_cuboid(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, lowerleft::AbstractArray, upperright::AbstractArray) -> SimulationParticleCollection

Returns the particles within the cuboid given by the lower left and upper right corner in a snapshot with the
specified properties.
Particles are shifted across the box borders if the cuboid reaches across the borders and the box is periodic.
This applies to the positions under each of their identifiers requested in `typeprops` (see
[`property_identifiers`](@ref CosmoReaderBase.property_identifiers)).

The returned collection does not record the frame of its positions (see
[`AbstractSimulationParticleCollection`](@ref)), so it is not meant as input to
[`read_particles!`](@ref)`(halo, pc, ...)`. To read particles within a cuboid, use
[`read_particles`](@ref read_particles(::AbstractSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}, ::AbstractCosmoGeometry))
with a [`CosmoCuboid`](@extref CosmoParticles.CosmoCuboid).

# Keyword arguments
For the possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref), and additionally:
- `shift_to_center=false`: if `true`, the particle positions are shifted such that the center of the cuboid
  becomes the origin. Particles are shifted across the box borders if the box is periodic.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> pc = CosmoReaderBase.read_particles_in_cuboid(snapshot, [:gas => [:pos]], [45.0, 45.0, 45.0], [55.0, 55.0, 55.0]);

julia> pc.gas.pos
3×1 Matrix{Float64}:
 50.0
 51.0
 50.0
```
"""
read_particles_in_cuboid(
    ::AbstractSnapshot,
    ::AbstractVector{<:Union{Tuple,Pair}},
    ::AbstractArray,
    ::AbstractArray,
)

"""
    CosmoReaderBase.reads_halo_particles(snapshot::AbstractSnapshot) -> Bool

Returns whether the reader reads the particles of the halos and subhalos of the snapshot directly with
[`read_halo_particles`](@ref CosmoReaderBase.read_halo_particles), e.g., from their positions in the files.

[`read_particles!`](@ref) then uses this function for the particles belonging to a halo, also if a `minradius` is
given. Otherwise, it selects the particles by their IDs from the snapshot or from the cube around the halo.

The default method returns `false`, and readers that implement `read_halo_particles` implement this method.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.reads_halo_particles(get_snapshot(sim, 2))
false
```
"""
reads_halo_particles(::AbstractSnapshot) = false

function read_halo_particles end

"""
    CosmoReaderBase.read_halo_particles(halo::AbstractHalo, typeprops::AbstractVector{<:Union{Tuple,Pair}}; units::Symbol, unitful::Bool, kwargs...) -> SimulationParticleCollection

Returns the particles belonging to the halo or subhalo in a new particle collection, with the positions as they are in
the snapshot, i.e., not wrapped around the halo in periodic boxes. The particles are the ones whose IDs
[`read_particle_ids`](@ref) returns. As for [`read_particles`](@ref), the collection holds exactly the requested
particle types and at least the requested properties, and records its units with
[`record_units!`](@ref CosmoReaderBase.record_units!).

Readers implement this method if the particles of a halo can be read without searching the snapshot for their IDs.
[`read_particles!`](@ref) uses it if [`reads_halo_particles`](@ref CosmoReaderBase.reads_halo_particles) returns `true`
for the snapshot, and passes on further keyword arguments, which are reader-specific.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(mocksim(; halo_particles=true), 2);

julia> CosmoReaderBase.reads_halo_particles(snapshot)
true

julia> pc = CosmoReaderBase.read_halo_particles(Halo(snapshot, 1), [:gas => [:id]]; units=:sim, unitful=false);

julia> pc.gas.id
1-element Vector{Int64}:
 7
```
"""
read_halo_particles(::AbstractHalo, ::AbstractVector{<:Union{Tuple,Pair}})

function read_particle_ids end

"""
    read_particle_ids(halo::AbstractHalo) -> Vector

Returns the particle IDs of the halo in a new array, which the caller can modify, e.g., sort in place. Implementations
must not return an array that they keep, such as a cached one.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> read_particle_ids(Halo(snapshot, 1))
3-element Vector{Int64}:
 1
 2
 7
```
"""
read_particle_ids(::AbstractHalo)

"""
    read_prop(halo::AbstractHalo, prop::Symbol; units=:physical, unitful=false, kwargs...)

Returns the halo property.

If `halo.props` contains the property, that value in simulation units is used. Otherwise, the value is read with
[`read_prop_simunits`](@ref) and stored in `halo.props`.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`

Further keyword arguments are reader-specific and passed on to
[`read_prop_simunits`](@ref read_prop_simunits(::AbstractHalo, ::Symbol)) when the value is read.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> halo = Halo(snapshot, 1);

julia> read_prop(halo, :mvir)
5.0

julia> read_prop(halo, :rvir; unitful=true)
5.0 kpc

julia> read_prop(halo, :rvir; units=:sim)
5.0
```
"""
function read_prop(halo::AbstractHalo, prop::Symbol; units::Symbol=:physical, unitful::Bool=false, kwargs...)
    val = get!(() -> read_prop_simunits(halo, prop; kwargs...), halo.props, prop)
    return convert_halo_prop(val, prop, halo; units, unitful)
end

function has_prop end

"""
    has_prop(halo::AbstractHalo, prop::Symbol) -> Bool

Returns `true` if the halo or subhalo has the passed property, which can then be read with [`read_prop`](@ref).

Packages implement this method for their halo types.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> has_prop(Halo(snapshot, 1), :mvir), has_prop(Halo(snapshot, 1), :msub)
(true, false)
```
"""
has_prop(::AbstractHalo, ::Symbol)

function read_prop_simunits end

"""
    CosmoReaderBase.read_prop_simunits(halo::AbstractHalo, prop::Symbol; kwargs...)

Returns the halo property in simulation units.

Contrary to [`read_prop`](@ref), this function always reads in the value from the simulation.
Packages implement this method for their halo types. It can accept reader-specific keyword arguments, which
[`read_prop`](@ref) passes on.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> CosmoReaderBase.read_prop_simunits(Halo(snapshot, 1), :rvir)
5.0
```
"""
read_prop_simunits(halo::AbstractHalo, ::Symbol) =
    throw(ArgumentError("read_prop_simunits is not implemented for $(typeof(halo))"))

function convert_halo_prop end

"""
    CosmoReaderBase.convert_halo_prop(val, prop::Symbol, halo::AbstractHalo; units::Symbol, unitful::Bool)

Returns the halo's property or properties converted from simulation units to the specified units.

For the allowed values of `units` and `unitful`, see [`read_prop`](@ref).
The passed value can be a scalar value (`Number`) or an array of values (`AbstractArray`). An array is
returned as a new array, also for `units=:sim`, since `val` can be the value stored in `halo.props`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 0.0)

julia> CosmoReaderBase.convert_halo_prop(5.0, :rvir, Halo(snapshot, 1); units=:physical, unitful=true)
10.0 kpc
```
"""
convert_halo_prop(_, ::Symbol, ::AbstractHalo)


function convert_particle_prop! end

"""
    CosmoReaderBase.convert_particle_prop!(val, prop::Symbol, snapshot::AbstractSnapshot; units::Symbol, unitful::Bool)

Returns the particles' property or properties converted in-place from simulation units to the specified units.

For the allowed values of `units` and `unitful`, see [`read_prop`](@ref).
The passed value can be a scalar value (`Number`) or an array of values (`AbstractArray`).
"""
convert_particle_prop!(_, ::Symbol, ::AbstractSnapshot)
