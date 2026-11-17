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
    kwargs...,
)
    pc = read_particles_in_cuboid(
        snapshot,
        _add_prop(typeprops, :id),
        centerpos .- radius,
        centerpos .+ radius;
        kwargs...,
    )
    filter!(pc; ids)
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
    if shift_to_center
        negative_center = @. -1 // 2 * (lowerleft + upperright)
        geo = translate(geo, negative_center)
    end
    filter!(pc, geo, posprop)
    _delete_unrequested_prop!(pc, typeprops, posprop)
    return pc
end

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
    if exact
        if shift_to_center
            negative_center = @. -1 // 2 * (lowerleft + upperright)
            geo = translate(geo, negative_center)
        end
        filter!(pc, geo, posprop)
        _delete_unrequested_prop!(pc, typeprops, posprop)
    end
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
are not given or `nothing`, all available particle types and properties are filtered. The units passed should be
the same as the particle collection was read in with.

Particles are shifted across the box borders if the halo reaches across the borders and the box is periodic.
If `pc` is a halo, the positions are kept as they are in `pc` unless `shift_to_center=true`, which shifts them
to the center of `halo`, also if `pc` is shifted to its own center.

The frame of the positions is stored in `halo.props`: `halo.props[:origin]` is the position in simulation units
that the positions are relative to, or `nothing` if they are coordinates of the simulation box, and
`halo.props[:shift_to_center]` is the value of the keyword argument `shift_to_center`.

# Optional arguments
- `minradius`: A `Number` or a radius property of the halo as a `Symbol` to indicate what cubic volume around the
  halo's center should be read in. When a `Number` is passed, the units are assumed to be identical to the ones
  requested of the particles to read in.

# Keyword arguments
- `units::Symbol=:physical` and `unitful::Bool=false`: units of the particles, see
  [`read_particles(::AbstractSnapshot)`](@ref).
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
    copy!(halo, pc)
    _translate_periodic_to_halo!(halo, posprop, shift_to_center; units, unitful)
    _set_origin!(halo, shift_to_center)

    return halo
end

# Wraps the positions around the halo center for periodic boxes, and shifts them to the center if
# `shift_to_center=true`. Collections without positions are left as they are.
function _translate_periodic_to_halo!(
    halo::AbstractHalo,
    posprop::Symbol,
    shift_to_center::Bool;
    units,
    unitful,
)
    if !any(p -> haskey(p, posprop), values(halo))
        shift_to_center && throw(
            ArgumentError(
                "shift_to_center=true requires the position property :$posprop, but no particle type has it",
            ),
        )
        return halo
    end
    centerpos = read_prop(halo, :pos; units, unitful)
    if shift_to_center
        translate_periodic_to_center!(halo, centerpos, posprop; units, unitful)
    else
        translate_periodic!(halo, centerpos, posprop; units, unitful)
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

    copy!(halo, pc)
    _set_origin!(halo, shift_to_center)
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

# from particle collection
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing}=nothing;
    shift_to_center::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
    posprop::Symbol=:pos,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
)
    _assert_same_snapshot(halo, pc)
    ids = sort!(read_particle_ids(halo); alg=sortalg)
    copy!(halo, filter(pc; ids, affect=typeprops))
    _translate_periodic_to_halo!(halo, posprop, shift_to_center; units, unitful)
    _set_origin!(halo, shift_to_center)
    return halo
end

# Records the frame of the particle positions of `halo`: `halo.props[:origin]` is the position in simulation units
# that the positions are relative to, or `nothing` if they are coordinates of the simulation box.
function _set_origin!(halo::AbstractHalo, shift_to_center::Bool, origin=nothing)
    halo.props[:shift_to_center] = shift_to_center
    halo.props[:origin] = shift_to_center ? read_prop(halo, :pos; units=:sim) : origin
    return halo
end

# Returns the center of `halo` in the frame of the particle positions of `pc`. For periodic boxes, this is the
# periodic image closest to the origin of the frame, or to the center of `pc` for coordinates of the box.
function _center_in_frame(halo::AbstractHalo, pc::AbstractHalo; units::Symbol, unitful::Bool)
    origin = get(pc.props, :origin, nothing)
    reference = if isnothing(origin)
        read_prop(pc, :pos; units, unitful)
    else
        convert_halo_prop(origin, :pos, pc; units, unitful)
    end
    Δ = read_prop(halo, :pos; units, unitful) .- reference
    snapshot = get_snapshot(pc)
    if isperiodic(get_simulation(snapshot))
        lengths = boxlengths(snapshot; units, unitful)
        Δ = Δ .- lengths .* round.(Δ ./ lengths)
    end
    return isnothing(origin) ? reference .+ Δ : Δ
end

# from already read-out halo within radius
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractHalo,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing},
    radius::Union{Number,Symbol};
    rscale::Real=1,
    shift_to_center::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
    posprop::Symbol=:pos,
    readall::Bool=false,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
)
    _assert_same_snapshot(halo, pc)
    _assert_has_positions(pc, typeprops, posprop)
    radius isa Number && assert_pos_of_unit_type(radius, units, unitful)

    centerpos = _center_in_frame(halo, pc; units, unitful)
    r = rscale * _get_val_or_halo_prop(radius, halo, units, unitful)

    pc_halo = filter(pc, CosmoHypersphere(centerpos, r), posprop; affect=typeprops)

    if !readall
        ids = sort!(read_particle_ids(halo); alg=sortalg)
        filter!(pc_halo; ids)
    end

    if shift_to_center
        pc_halo = translate(pc_halo, -centerpos, posprop)
    end

    copy!(halo, pc_halo)
    _set_origin!(halo, shift_to_center, get(pc.props, :origin, nothing))
    return halo
end

# from already read-out halo
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractHalo,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing}=nothing;
    shift_to_center::Bool=false,
    units::Symbol=:physical,
    unitful::Bool=false,
    posprop::Symbol=:pos,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
)
    _assert_same_snapshot(halo, pc)
    ids = sort!(read_particle_ids(halo); alg=sortalg)
    pc_halo = filter(pc; ids, affect=typeprops)

    if shift_to_center
        pc_halo = translate(pc_halo, -_center_in_frame(halo, pc; units, unitful), posprop)
    end

    copy!(halo, pc_halo)
    _set_origin!(halo, shift_to_center, get(pc.props, :origin, nothing))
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
    units::Symbol=:physical,
    unitful::Bool=false,
    posprop::Symbol=:pos,
    readall::Bool=false,
    sortalg=Base.Sort.DEFAULT_UNSTABLE,
)
    _assert_same_snapshot(halo, pc)
    _assert_has_positions(pc, typeprops, posprop)
    radius isa Number && assert_pos_of_unit_type(radius, units, unitful)

    centerpos = read_prop(halo, :pos; units, unitful)
    r = rscale * _get_val_or_halo_prop(radius, halo, units, unitful)

    snapshot = get_snapshot(pc)

    # for periodic boxes, wrap the particles around the halo center if the sphere reaches across the box border
    if isperiodic(get_simulation(snapshot))
        lowerleft, upperright = boxcorners(snapshot; units, unitful)
        if any(centerpos .- r .≤ lowerleft) || any(centerpos .+ r .≥ upperright)
            pc = translate_periodic(pc, centerpos, posprop; units, unitful)
        end
    end

    pc_halo = filter(pc, CosmoHypersphere(centerpos, r), posprop; affect=typeprops)

    if !readall
        ids = sort!(read_particle_ids(halo); alg=sortalg)
        filter!(pc_halo; ids)
    end

    if shift_to_center
        pc_halo = translate(pc_halo, -centerpos, posprop)
    end

    copy!(halo, pc_halo)
    _set_origin!(halo, shift_to_center)
    return halo
end

# from particle collection within sphere
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractParticleCollection,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing},
    sphere::CosmoSphere;
    units::Symbol=:physical,
    unitful::Bool=false,
    shift_to_center::Bool=false,
    posprop::Symbol=:pos,
    kwargs...,
)
    _assert_centered_at_origin(sphere)
    _assert_no_rscale(kwargs)
    read_particles!(halo, pc, typeprops, sphere.radius; units, unitful, shift_to_center, posprop, kwargs...)
    if !shift_to_center
        centerpos = read_prop(halo, :pos; units, unitful)
        sphere = translate(sphere, centerpos)
    end
    filter!(halo, sphere, posprop)

    return halo
end

# from alread read-out halo within sphere
function read_particles!(
    halo::AbstractHalo,
    pc::AbstractHalo,
    typeprops::Union{AbstractVector{<:Union{Tuple,Pair}},Nothing},
    sphere::CosmoSphere;
    kwargs...,
)
    _assert_centered_at_origin(sphere)
    _assert_no_rscale(kwargs)
    read_particles!(halo, pc, typeprops, sphere.radius; kwargs...)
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
