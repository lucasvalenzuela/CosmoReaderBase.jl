function read_particles end

"""
    read_particles(snapshot::AbstractSnapshot[, type::Symbol[, props]]) -> SimulationParticleCollection
    read_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}) -> SimulationParticleCollection

Returns particles in a snapshot with all or the specified properties.

If the particle type is given, only the particles of that type are read, and if one or more properties are passed
through `props` (as a `Symbol` or `AbstractVector` of `Symbol`s), only those properties are read.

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


Returns the particles with the given IDs in a snapshot with the specified properties.

If a center position and radius are given, only the particles in at least the volume of such a surrounding cube
are read and filtered by their IDs. Particles are shifted across the box borders if the volume reaches across the
borders and the box is periodic. Depending on the implementation it is also possible that a larger volume is
read in first and particles outside the radius are read in.


# Keyword arguments
- `shift_to_center=false`: if `true`, the particle positions are shifted such that `centerpos` becomes the
  origin. Particles are shifted across the box borders if the box is periodic. This leads to an error if
  `centerpos` is not given.

For the format of `typeprops` and further possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> pc = read_particles(snapshot, [:dm => [:mass], :gas => [:mass]], [1, 3, 8]);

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
    pc = read_particles_in_cuboid(
        snapshot,
        _add_prop(typeprops, :id),
        centerpos .- radius,
        centerpos .+ radius;
        shift_to_center,
        kwargs...,
    )
    filter!(pc; ids)
    _set_frame!(pc, shift_to_center ? collect(centerpos) : nothing, :pos)
    return pc
end

_add_prop(typeprops, prop) = [type => union(props, [prop]) for (type, props) in typeprops]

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

# Keyword arguments
- `posprop=:pos`: name of the position property by which to filter the read-in particles
- `shift_to_center=false`: if `true`, the particle positions are shifted such that the center of the cuboid
  enclosing `geo` becomes the origin. Particles are shifted across the box borders if the box is periodic.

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
 50.0  52.0
 50.0  50.0
```
"""
function read_particles(
    snapshot::AbstractSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    geo::AbstractCosmoGeometry;
    posprop=:pos,
    shift_to_center=false,
    kwargs...,
)
    lowerleft, upperright = CosmoParticles.geometry_enclosing_corners(geo)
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
    _set_frame!(pc, shift_to_center ? center : nothing, posprop)
    return pc
end

_cuboid_center(lowerleft, upperright) = @. 1 // 2 * (lowerleft + upperright)

function read_particles(
    snapshot::AbstractSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    geo::CosmoHyperrectangle;
    posprop=:pos,
    shift_to_center=false,
    exact=false,
    kwargs...,
)
    lowerleft, upperright = CosmoParticles.geometry_enclosing_corners(geo)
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
    _set_frame!(pc, shift_to_center ? center : nothing, posprop)
    return pc
end

"""
    read_particles!(halo::AbstractHalo, typeprops::AbstractVector{<:Union{Tuple,Pair}}[, minradius])
    read_particles!(halo::AbstractHalo, typeprops::AbstractVector{<:Union{Tuple,Pair}}, sphere::CosmoSphere)
    read_particles!(halo::AbstractHalo, pc::AbstractSimulationParticleCollection[, typeprops][, minradius])
    read_particles!(halo::AbstractHalo, pc::AbstractSimulationParticleCollection, typeprops, sphere::CosmoSphere)

Returns the particles within the given halo with the specified properties.

The first method reads out the particles including at least all the particles within the
given `minradius` (times the scaling factor `rscale`, see the keyword arguments), depending on
the most performant read-out method.
The second method in contrast filters the particles to only include those located within
the radius of the [`CosmoSphere`](@extref CosmoParticles.CosmoSphere) (created by `CosmoSphere(radius)`). The sphere is placed at the center of the
halo, so its center has to be at the origin. This also applies to a `CosmoSphere` passed to the fourth method.

For the third and fourth methods, the particles are purely read from the particle collection `pc`. If `typeprops`
are not given or `nothing`, all available particle types and properties are filtered. The particles keep the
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
  becomes the origin. Particles are shifted across the box borders if the box is periodic.
- `posprop::Symbol=:pos`: name of the position property used to wrap, shift, and select the particles.
- `rscale::Real=1`: factor by which `minradius` is multiplied to determine the volume to read in. This is
  especially relevant for when `minradius` is a halo property.
- `readall::Bool=false`: if `true`, all particles within the volume are returned instead of only the particles
  belonging to the halo. The volume is the cube read from the snapshot for `(halo, typeprops, minradius)`, and
  otherwise the sphere given by `minradius` (times `rscale`) or `sphere`.
- `sortalg=Base.Sort.DEFAULT_UNSTABLE`: algorithm used to sort the particle IDs of the halo, passed as `alg` to
  [`sort!`](@extref Base.sort!).

Each method accepts the following keyword arguments:

| Method                               | Keyword arguments                                                                       |
|:-------------------------------------|:----------------------------------------------------------------------------------------|
| `(halo, typeprops)`                  | `units`, `unitful`, `shift_to_center`, `posprop`, reader keywords                       |
| `(halo, typeprops, minradius)`       | `units`, `unitful`, `shift_to_center`, `rscale`, `readall`, `sortalg`, reader keywords  |
| `(halo, typeprops, sphere)`          | `units`, `unitful`, `shift_to_center`, `posprop`, `readall`, `sortalg`, reader keywords |
| `(halo, pc[, typeprops])`            | `units`, `unitful`, `shift_to_center`, `posprop`, `sortalg`                             |
| `(halo, pc[, typeprops], minradius)` | `units`, `unitful`, `shift_to_center`, `posprop`, `rscale`, `readall`, `sortalg`        |
| `(halo, pc, typeprops, sphere)`      | `units`, `unitful`, `shift_to_center`, `posprop`, `readall`, `sortalg`                  |

The reader keywords, such as `verbose` (see [`read_particles(::AbstractSnapshot)`](@ref)), are passed on to the
reader's method for reading the particles from the snapshot: to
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
 id mass pos
gas: 1 Particles
 id mass pos
```
"""
function read_particles!(
    halo::AbstractHalo,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    shift_to_center::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
    posprop::Symbol=:pos,
    kwargs...,
)
    pc = read_particles(get_snapshot(halo), typeprops, read_particle_ids(halo); units, unitful, kwargs...)
    _copy_particles!(halo, pc, (; units, unitful), nothing, posprop)
    _translate_periodic_to_halo!(halo, posprop, shift_to_center)
    return halo
end

# Replaces the particles of `halo` by those of `pc`, and records their units and the frame of their positions.
function _copy_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
    u::NamedTuple,
    origin,
    posprop::Symbol,
)
    copy!(halo, pc)
    record_units!(halo, u.units, u.unitful)
    _set_frame!(halo, origin, posprop)
    return halo
end

# Wraps the positions in the box frame around the halo center for periodic boxes, and shifts them to the center
# if `shift_to_center=true`. Collections without positions are left as they are.
function _translate_periodic_to_halo!(halo::AbstractHalo, posprop::Symbol, shift_to_center::Bool)
    if !any(p -> haskey(p, posprop), values(halo))
        shift_to_center && throw(
            ArgumentError(
                "shift_to_center=true requires the position property :$posprop, but no particle type has it",
            ),
        )
        return halo
    end
    centerpos = read_prop(halo, :pos; get_units(halo)...)
    if shift_to_center
        translate_periodic_to_center!(halo, centerpos, posprop)
    else
        translate_periodic!(halo, centerpos, posprop)
    end
    return halo
end

_get_val_or_halo_prop(val::Number, _, _, _) = val
_get_val_or_halo_prop(prop::Symbol, halo, units, unitful) = read_prop(halo, prop; units, unitful)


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
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
    kwargs...,
)
    radius isa Number && assert_pos_of_unit_type(radius, units, unitful)

    centerpos = read_prop(halo, :pos; units, unitful)
    r = rscale * _get_val_or_halo_prop(radius, halo, units, unitful)
    pc = read_particles_in_cuboid(
        get_snapshot(halo),
        _add_prop(typeprops, :id),
        centerpos .- r,
        centerpos .+ r;
        units,
        unitful,
        shift_to_center,
        kwargs...,
    )

    if !readall
        ids = sort!(read_particle_ids(halo); alg=sortalg)
        filter!(pc; ids)
    end

    _copy_particles!(halo, pc, (; units, unitful), shift_to_center ? centerpos : nothing, :pos)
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
    posprop::Symbol=:pos,
    kwargs...,
)
    _assert_centered_at_origin(sphere)
    _assert_no_rscale(kwargs)
    readprops = _add_prop(typeprops, posprop)
    read_particles!(halo, readprops, sphere.radius; units, unitful, shift_to_center, kwargs...)
    if !shift_to_center
        centerpos = read_prop(halo, :pos; units, unitful)
        sphere = translate(sphere, centerpos)
    end
    filter!(halo, sphere, posprop)
    _delete_unrequested_prop!(halo, typeprops, posprop)

    return halo
end

# Throws if a particle type of `pc` selected by `typeprops` (all types if `nothing`) has no positions.
function _assert_has_positions(pc::AbstractParticleCollection, typeprops, posprop::Symbol)
    types = isnothing(typeprops) ? keys(pc) : (type for (type, _) in typeprops)
    for type in types
        haskey(pc, type) &&
            !haskey(pc[type], posprop) &&
            throw(
                ArgumentError(
                    "selecting particles within a radius requires the position property :$posprop, " *
                    "but particle type :$type does not have it",
                ),
            )
    end
    return nothing
end

# Throws if `pc` belongs to a different snapshot than `halo`. A collection without a snapshot is not checked.
_assert_same_snapshot(::AbstractHalo, ::AbstractParticleCollection) = nothing
function _assert_same_snapshot(halo::AbstractHalo, pc::AbstractSimulationParticleCollection)
    get_snapshot(pc) == get_snapshot(halo) ||
        throw(ArgumentError("the particle collection belongs to a different snapshot than the halo"))
    return nothing
end

# Whether the positions of `pc` are coordinates of the box that are not wrapped around a center. The positions of
# a halo in the box frame are wrapped around the halo center.
_in_unwrapped_box_frame(pc::AbstractParticleCollection) = !(pc isa AbstractHalo) && isnothing(_origin(pc))

# Returns the center of `halo` in the frame of the particle positions of `pc`, which is either a halo or has an
# origin. For periodic boxes, this is the periodic image closest to the origin of the frame, or to the center of
# `pc` for coordinates of the box.
function _center_in_frame(halo::AbstractHalo, pc::AbstractSimulationParticleCollection, u::NamedTuple)
    origin = _origin(pc)
    reference = isnothing(origin) ? read_prop(pc, :pos; u...) : origin
    Δ = read_prop(halo, :pos; u...) .- reference
    snapshot = get_snapshot(pc)
    if isperiodic(get_simulation(snapshot))
        lengths = boxlengths(snapshot; u...)
        Δ = Δ .- lengths .* round.(Δ ./ lengths)
    end
    return isnothing(origin) ? reference .+ Δ : Δ
end

# Throws if the positions of `pc` are relative to an origin that refers to a position property other than `posprop`.
function _assert_frame_posprop(pc::AbstractParticleCollection, posprop::Symbol)
    (isnothing(_origin(pc)) || _posprop(pc) === posprop) || throw(
        ArgumentError(
            "the origin of the positions of the particle collection refers to the position property " *
            ":$(_posprop(pc)), not to :$posprop",
        ),
    )
    return nothing
end

# from particle collection
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing}=nothing;
    shift_to_center::Bool=false,
    units::Union{Symbol,Nothing}=nothing,
    unitful::Union{Bool,Nothing}=nothing,
    posprop::Symbol=:pos,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
)
    _assert_same_snapshot(halo, pc)
    u = _resolve_units(pc, units, unitful)
    ids = sort!(read_particle_ids(halo); alg=sortalg)
    pc_halo = filter(pc; ids, affect=typeprops)

    if _in_unwrapped_box_frame(pc)
        _copy_particles!(halo, pc_halo, u, nothing, posprop)
        _translate_periodic_to_halo!(halo, posprop, shift_to_center)
    else
        _assert_frame_posprop(pc, posprop)
        _copy_particles!(halo, pc_halo, u, _origin(pc), posprop)
        if any(p -> haskey(p, posprop), values(halo))
            # the halo can lie across the border of the region that `pc` is wrapped to
            centerpos = _center_in_frame(halo, pc, u)
            if shift_to_center
                translate_periodic_to_center!(halo, centerpos, posprop)
            else
                translate_periodic!(halo, centerpos, posprop)
            end
        elseif shift_to_center
            throw(
                ArgumentError(
                    "shift_to_center=true requires the position property :$posprop, but no particle type has it",
                ),
            )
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
    posprop::Symbol=:pos,
    readall::Bool=false,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
)
    _assert_same_snapshot(halo, pc)
    _assert_has_positions(pc, typeprops, posprop)
    u = _resolve_units(pc, units, unitful)
    radius isa Number && assert_pos_of_unit_type(radius, u.units, u.unitful)
    r = rscale * _get_val_or_halo_prop(radius, halo, u.units, u.unitful)

    if _in_unwrapped_box_frame(pc)
        centerpos = read_prop(halo, :pos; u...)
        snapshot = get_snapshot(pc)
        # for periodic boxes, wrap the particles around the halo center if the sphere reaches across the box border
        if isperiodic(get_simulation(snapshot))
            lowerleft, upperright = boxcorners(snapshot; u...)
            if any(centerpos .- r .≤ lowerleft) || any(centerpos .+ r .≥ upperright)
                pc = translate_periodic(pc, centerpos, posprop; u...)
            end
        end
    else
        _assert_frame_posprop(pc, posprop)
        centerpos = _center_in_frame(halo, pc, u)
        # the sphere can reach across the border of the region that `pc` is wrapped to
        isperiodic(get_simulation(get_snapshot(pc))) &&
            (pc = translate_periodic(pc, centerpos, posprop; u...))
    end

    pc_halo = filter(pc, CosmoHypersphere(centerpos, r), posprop; affect=typeprops)

    if !readall
        ids = sort!(read_particle_ids(halo); alg=sortalg)
        filter!(pc_halo; ids)
    end

    _copy_particles!(halo, pc_halo, u, _origin(pc), posprop)
    shift_to_center && translate!(halo, -centerpos, posprop)
    return halo
end

# from particle collection within sphere; the selection within the radius is already exact
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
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

function read_particles_in_cuboid end

"""
    CosmoReaderBase.read_particles_in_cuboid(snapshot::AbstractSnapshot, typeprops::AbstractVector{<:Union{Tuple,Pair}}, lowerleft::AbstractArray, upperright::AbstractArray) -> SimulationParticleCollection

Returns the particles within the cuboid given by the lower left and upper right corner in a snapshot with the
specified properties.
Particles are shifted across the box borders if the cuboid reaches across the borders and the box is periodic.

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

function read_particle_ids end

"""
    read_particle_ids(halo::AbstractHalo) -> Vector

Returns the particle IDs of the halo.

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
    read_prop(halo::AbstractHalo, prop::Symbol)

Returns the halo property.

If `halo.props` contains the property, that value in simulation units is used. Otherwise, the value is read with
[`read_prop_simunits`](@ref) and stored in `halo.props`.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`
- `verbose::Bool=false`: whether the output should be verbose or not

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
    CosmoReaderBase.read_prop_simunits(halo::AbstractHalo, prop::Symbol; verbose=false)

Returns the halo property in simulation units.

Contrary to [`read_prop`](@ref), this function always reads in the value from the simulation.
Packages implement this method for their halo types.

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
