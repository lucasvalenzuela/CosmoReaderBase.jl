"""
    abstract type AbstractCosmoReaderConfig end

Abstract type for representing different configurations for simulations, cosmological or not.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractCosmoReaderConfig`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref).
"""
abstract type AbstractCosmoReaderConfig end

Base.broadcastable(config::AbstractCosmoReaderConfig) = Ref(config)

function particle_properties end

"""
    particle_properties(config::AbstractCosmoReaderConfig)
    particle_properties(sim::AbstractCosmoSimulation)
    particle_properties(snapshot::AbstractSnapshot)

Returns the available particle properties as a `NamedTuple` vector.

The table has the following column names:
- `prop`: the property name as saved in the simulation output
- `unit`: the unit of the property, or `nothing` if unitless
- `identifiers`: the possible identifiers of the property
- `rownames`: row names of the properties, else `nothing`
- `available`: `true`, `false`, or `missing`, depending on whether the property is actually available for the
  current simulation at hand

Packages implement the method for their configuration type.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> table = particle_properties(sim);

julia> sort([row.prop for row in table])
4-element Vector{String}:
 "id"
 "mass"
 "pos"
 "vel"

julia> only(row for row in table if row.prop == "vel").available
false
```
"""
particle_properties(config::AbstractCosmoReaderConfig) =
    throw(ArgumentError("particle_properties is not implemented for $(typeof(config))"))

function particle_types end

"""
    particle_types(config::AbstractCosmoReaderConfig) -> Vector{Symbol}
    particle_types(sim::AbstractCosmoSimulation) -> Vector{Symbol}
    particle_types(snapshot::AbstractSnapshot) -> Vector{Symbol}

Returns the identifiers of the particle types of the simulation format, e.g., `[:gas, :dm, :stars]`.

Packages implement the method for their configuration type.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> particle_types(sim)
2-element Vector{Symbol}:
 :dm
 :gas
```
"""
particle_types(config::AbstractCosmoReaderConfig) =
    throw(ArgumentError("particle_types is not implemented for $(typeof(config))"))

function halo_properties end

"""
    halo_properties(config::AbstractCosmoReaderConfig)
    halo_properties(sim::AbstractCosmoSimulation)
    halo_properties(snapshot::AbstractSnapshot)

Returns the available halo properties as a `NamedTuple` vector.

The table has the following column names:
- `prop`: the property name as saved in the simulation output
- `unit`: the unit of the property, or `nothing` if unitless
- `identifiers`: the possible identifiers of the property
- `rownames`: row names of the properties, else `nothing`
- `available`: `true`, `false`, or `missing`, depending on whether the property is actually available for the
  current simulation at hand

Packages implement the method for their configuration type.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> table = halo_properties(get_snapshot(sim, 2));

julia> only(row for row in table if row.prop == "rvir").unit
kpc
```
"""
halo_properties(config::AbstractCosmoReaderConfig) =
    throw(ArgumentError("halo_properties is not implemented for $(typeof(config))"))

function subhalo_properties end

"""
    subhalo_properties(config::AbstractCosmoReaderConfig)
    subhalo_properties(sim::AbstractCosmoSimulation)
    subhalo_properties(snapshot::AbstractSnapshot)

Returns the available subhalo properties as a `NamedTuple` vector.

The table has the following column names:
- `prop`: the property name as saved in the simulation output
- `unit`: the unit of the property, or `nothing` if unitless
- `identifiers`: the possible identifiers of the property
- `rownames`: row names of the properties, else `nothing`
- `available`: `true`, `false`, or `missing`, depending on whether the property is actually available for the
  current simulation at hand

Packages implement the method for their configuration type.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> table = subhalo_properties(sim);

julia> sort(only(row for row in table if row.prop == "id").identifiers)
2-element Vector{Symbol}:
 :HaloID
 :id
```
"""
subhalo_properties(config::AbstractCosmoReaderConfig) =
    throw(ArgumentError("subhalo_properties is not implemented for $(typeof(config))"))

"""
    abstract type AbstractCosmoSimulation end

Abstract type for representing a simulation, cosmological or not.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractCosmoSimulation`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref). The default methods of
[`get_config`](@ref) and [`get_dir`](@ref) exist only for [`CosmoSimulation`](@ref)s, so other subtypes implement
them.
"""
abstract type AbstractCosmoSimulation end

Base.broadcastable(sim::AbstractCosmoSimulation) = Ref(sim)

"""
    has_tree(sim::AbstractCosmoSimulation)

Returns whether the simulation has a merger tree or not.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> has_tree(sim)
true
```
"""
has_tree(::AbstractCosmoSimulation) = false

"""
    get_tree(sim::AbstractCosmoSimulation) -> AbstractMergerTree

Returns the merger tree of the simulation.

Packages implement this method for simulations that have a merger tree (see [`has_tree`](@ref)).
Implementations can take keyword arguments, e.g., to select one of several merger trees.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> tree = get_tree(sim);

julia> get_simulation(tree) == sim
true
```
"""
get_tree(sim::AbstractCosmoSimulation; kwargs...) =
    throw(ArgumentError("the simulation has no merger tree: get_tree is not implemented for $(typeof(sim))"))

function get_snapshot end

"""
    get_snapshot(sim::AbstractCosmoSimulation, snapshotid) -> AbstractSnapshot

Returns the simulation's snapshot of the given `snapshotid`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> redshift(snapshot)
1.0
```
"""
get_snapshot(::AbstractCosmoSimulation, snapshotid)

function get_nearest_snapshot end

"""
    get_nearest_snapshot(sim::AbstractCosmoSimulation, z::Real; kwargs...) -> AbstractSnapshot

Returns the nearest snapshot of the simulation to the redshift `z`.

The default method returns the snapshot whose scale factor is nearest to that of `z`, and passes the keyword
arguments on to [`snapshots`](@ref). It finds the snapshot with a binary search, which reads the redshifts of
O(log(n)) of the n snapshots. Packages can implement this method for their simulation types.

For the snapshot nearest to a simulation time, see
[`get_nearest_snapshot(::AbstractCosmoSimulation; time)`](@ref get_nearest_snapshot(::AbstractCosmoSimulation)).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_nearest_snapshot(sim, 0.8);

julia> get_snapshotid(snapshot), redshift(snapshot)
(2, 1.0)
```
"""
function get_nearest_snapshot(sim::AbstractCosmoSimulation, z::Real; kwargs...)
    is_cosmological(sim) || throw(
        ArgumentError(
            "a non-cosmological simulation has no redshifts; use get_nearest_snapshot(sim; time) for the simulation time",
        ),
    )
    z > -1 || throw(ArgumentError("the redshift has to be greater than -1, but is $z"))
    return _nearest_snapshot(scale_factor, sim, scale_factor(z); kwargs...)
end

"""
    get_nearest_snapshot(sim::AbstractCosmoSimulation; time::Number, units::Symbol=:physical, kwargs...) -> AbstractSnapshot

Returns the snapshot of the simulation whose [`simulation_time`](@ref) is nearest to `time`.

The default method passes the further keyword arguments on to [`snapshots`](@ref). It finds the snapshot with a
binary search, which reads the times of O(log(n)) of the n snapshots. Packages can implement this method for
their simulation types.

A unitful `time` is compared to the unitful simulation times, and a `time` without units is compared to the
simulation times in `units`.

For the snapshot nearest to a redshift, see
[`get_nearest_snapshot(::AbstractCosmoSimulation, ::Real)`](@ref).

# Examples
```jldoctest; setup = :(sim = mocksim(; cosmological=false))
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> simulation_time.(snapshots(sim); unitful=true)
3-element Vector{Quantity{Float64, 𝐓, Unitful.FreeUnits{(Myr,), 𝐓, nothing}}}:
 1.0 Myr
 2.0 Myr
 3.0 Myr

julia> get_snapshotid(get_nearest_snapshot(sim; time=2.2))
2

julia> get_snapshotid(get_nearest_snapshot(sim; time=0.0028u"Gyr"))
3
```
"""
function get_nearest_snapshot(sim::AbstractCosmoSimulation; time::Number, units::Symbol=:physical, kwargs...)
    assert_unit_type(units)
    isnan(time) && throw(ArgumentError("the time cannot be NaN"))
    units === :sim && _assert_not_unitful(time)
    unitful = time isa Quantity
    return _nearest_snapshot(s -> simulation_time(s; units, unitful), sim, time; kwargs...)
end

# Returns the snapshot whose `key` is nearest to `x`. `key` increases with time, such as the scale factor or the
# simulation time, so a binary search over the snapshots in chronological order evaluates it only for
# O(log(n)) of the n snapshots. The order of `snapshots` is fixed by `rev=false`, which does not change the result.
_nearest_snapshot(key, sim::AbstractCosmoSimulation, x; kwargs...) =
    _nearest_sorted(key, collect(snapshots(sim; kwargs..., rev=false)), x)

# Returns the element of `v` whose `key` is nearest to `x`, where `key` increases along `v`. Of two elements at the
# same distance, the earlier one is returned.
function _nearest_sorted(key, v::AbstractVector, x)
    isempty(v) && throw(ArgumentError("the simulation has no snapshots"))

    # first index whose key is not smaller than x, or the last index; the keys of v[hi] and v[lo - 1] are kept once
    # they are computed, so that the key of each element is computed at most once
    lo, hi = firstindex(v), lastindex(v)
    khi = klo = nothing
    while lo < hi
        mid = (lo + hi) ÷ 2
        kmid = key(v[mid])
        if kmid < x
            lo, klo = mid + 1, kmid
        else
            hi, khi = mid, kmid
        end
    end

    lo == firstindex(v) && return v[lo]
    # lo has moved, so the key of v[lo - 1] is known
    k = isnothing(khi) ? key(v[lo]) : khi
    return abs(k - x) < abs(klo - x) ? v[lo] : v[lo - 1]
end

function get_first_snapshot end

"""
    get_first_snapshot(sim::AbstractCosmoSimulation) -> AbstractSnapshot

Returns the first snapshot of the simulation, i.e., the one at the highest redshift.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> redshift(get_first_snapshot(sim))
2.0
```
"""
get_first_snapshot(::AbstractCosmoSimulation)

function get_last_snapshot end

"""
    get_last_snapshot(sim::AbstractCosmoSimulation) -> AbstractSnapshot

Returns the last snapshot of the simulation, i.e., the one at the lowest redshift.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> redshift(get_last_snapshot(sim))
0.0
```
"""
get_last_snapshot(::AbstractCosmoSimulation)

function snapshots end

"""
    snapshots(sim::AbstractCosmoSimulation)

Returns an iterator over the snapshots from earliest to latest in time. The order is required, e.g., by
[`get_nearest_snapshot`](@ref), which searches the snapshots by their times.

# Keyword arguments
- `rev::Bool=false`: if `true`, the latest snapshots will be iterated over first

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> [redshift(snapshot) for snapshot in snapshots(sim)]
3-element Vector{Float64}:
 2.0
 1.0
 0.0

julia> [get_snapshotid(snapshot) for snapshot in snapshots(sim; rev=true)]
3-element Vector{Int64}:
 3
 2
 1

```
"""
snapshots(::AbstractCosmoSimulation)

"""
    nsnapshots(sim::AbstractCosmoSimulation; kwargs...)

Returns the number of snapshots of the simulation. The keyword arguments are passed on to [`snapshots`](@ref).

The default method counts the snapshots by iterating over `snapshots(sim; kwargs...)`. Readers can implement a faster
method.

# Examples
```jldoctest
julia> nsnapshots(sim)
3
```
"""
nsnapshots(sim::AbstractCosmoSimulation; kwargs...) = count(Returns(true), snapshots(sim; kwargs...))

"""
    Cosmology.cosmology(sim::AbstractCosmoSimulation) -> Cosmology.AbstractCosmology

Returns the cosmology associated with the simulation.

See [Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> c = cosmology(sim);

julia> c.h
0.5
```
"""
cosmology(::AbstractCosmoSimulation)

function isperiodic end

"""
    isperiodic(sim::AbstractCosmoSimulation) -> Bool

Returns whether the simulated volume is periodic or not.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> isperiodic(sim)
true
```
"""
isperiodic(::AbstractCosmoSimulation)

function boxcorners end

"""
    boxcorners(sim::AbstractCosmoSimulation) -> Vector, Vector

Returns a tuple of the lower left and upper right corners.

# Keyword arguments
- `units::Symbol=:comoving`: `:sim` or `:comoving` for simulation or comoving units, respectively. A
  non-cosmological simulation (see [`is_cosmological`](@ref)) also accepts `:physical`, which gives the same values
  as `:comoving` since its redshift is 0. Physical units are not available from a cosmological simulation, only from
  its snapshots.
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> cosmology(sim).h
0.5

julia> boxcorners(sim)
([0.0, 0.0, 0.0], [200.0, 200.0, 200.0])

julia> boxcorners(sim; units=:sim)
([0.0, 0.0, 0.0], [100.0, 100.0, 100.0])
```
"""
boxcorners(::AbstractCosmoSimulation)

"""
    boxlengths(sim::AbstractCosmoSimulation) -> Vector

Returns a vector of the side lengths along the three axes.

# Keyword arguments
- `units::Symbol=:comoving`: `:sim` or `:comoving` for simulation or comoving units, respectively. A
  non-cosmological simulation (see [`is_cosmological`](@ref)) also accepts `:physical`, which gives the same values
  as `:comoving` since its redshift is 0. Physical units are not available from a cosmological simulation, only from
  its snapshots.
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> cosmology(sim).h
0.5

julia> boxlengths(sim)
3-element Vector{Float64}:
 200.0
 200.0
 200.0

julia> boxlengths(sim; units=:sim)
3-element Vector{Float64}:
 100.0
 100.0
 100.0
```
"""
function boxlengths(sim::AbstractCosmoSimulation; kwargs...)
    corners = boxcorners(sim; kwargs...)
    return corners[2] .- corners[1]
end

function is_cosmological end

"""
    is_cosmological(sim::AbstractCosmoSimulation)

Returns whether the simulation is cosmological, that is whether there is a redshift evolving.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> is_cosmological(sim)
true
```
"""
is_cosmological(::AbstractCosmoSimulation)

function get_name end

"""
    CosmoReaderBase.get_name(::AbstractCosmoSimulation)

Returns the name of the simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.get_name(sim)
"Box"
```
"""
get_name(::AbstractCosmoSimulation)

particle_properties(sim::AbstractCosmoSimulation) = particle_properties(get_config(sim))
particle_types(sim::AbstractCosmoSimulation) = particle_types(get_config(sim))
halo_properties(sim::AbstractCosmoSimulation) = halo_properties(get_config(sim))
subhalo_properties(sim::AbstractCosmoSimulation) = subhalo_properties(get_config(sim))


"""
    struct CosmoSimulation{C<:AbstractCosmoReaderConfig,T} <: AbstractCosmoSimulation
        config::C
        dir::T
    end

Simulation with an associated configuration object and a main directory.

The methods defined for [`AbstractCosmoSimulation`](@ref) need to be implemented for concrete types of
configuration types, e.g., by `has_tree(::CosmoSimulation{ConcreteCosmoReaderConfig})`.
"""
struct CosmoSimulation{C<:AbstractCosmoReaderConfig,T} <: AbstractCosmoSimulation
    config::C
    dir::T
end

"""
    CosmoReaderBase.get_config(cs::CosmoSimulation) -> AbstractCosmoReaderConfig

Returns the configuration object associated with the simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.get_config(sim) isa CosmoReaderBase.AbstractCosmoReaderConfig
true
```
"""
get_config(cs::CosmoSimulation) = cs.config

"""
    CosmoReaderBase.get_dir(cs::CosmoSimulation)

Returns the directory of the simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> CosmoReaderBase.get_dir(sim)
"path/to/simulation"
```
"""
get_dir(cs::CosmoSimulation) = cs.dir


"""
    abstract type AbstractSnapshot{ACS<:AbstractCosmoSimulation} end

Abstract type for representing simulation snapshots in time.

Usually has the fields `sim::<:AbstractCosmoSimulation` and `id`.

The methods that subtypes implement are listed in [Implementing a Reader](@ref).

Subtypes that define [`Base.:(==)`](@extref) also have to define a matching [`Base.hash`](@extref), since the equality and hashing of
particle collections, halos, and halo lists use those of their snapshots.
"""
abstract type AbstractSnapshot{ACS<:AbstractCosmoSimulation} end

Base.broadcastable(s::AbstractSnapshot) = Ref(s)

"""
    get_simulation(snapshot::AbstractSnapshot) -> AbstractCosmoSimulation

Returns the simulation to which the snapshot belongs.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> get_simulation(snapshot) == sim
true
```
"""
get_simulation(s::AbstractSnapshot) = s.sim

"""
    get_snapshotid(snapshot::AbstractSnapshot)

Returns the id of the snapshot. The IDs of the snapshots of a simulation increase with time.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> get_snapshotid(snapshot)
3
```
"""
get_snapshotid(s::AbstractSnapshot) = s.id

"""
    CosmoReaderBase.get_config(snapshot::AbstractSnapshot) -> AbstractCosmoReaderConfig

Returns the configuration object associated with the snapshot.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> CosmoReaderBase.get_config(snapshot) == CosmoReaderBase.get_config(sim)
true
```
"""
get_config(s::AbstractSnapshot) = get_config(get_simulation(s))

function prev_snapshot end

"""
    prev_snapshot(snapshot::AbstractSnapshot) -> Union{AbstractSnapshot,Nothing}

Returns the previous existing snapshot in time, or `nothing` if `snapshot` is the first snapshot of the simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> get_snapshotid(prev_snapshot(snapshot))
1

julia> isnothing(prev_snapshot(get_first_snapshot(sim)))
true
```
"""
prev_snapshot(::AbstractSnapshot)

function next_snapshot end

"""
    next_snapshot(snapshot::AbstractSnapshot) -> Union{AbstractSnapshot,Nothing}

Returns the next existing snapshot in time, or `nothing` if `snapshot` is the last snapshot of the simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> get_snapshotid(next_snapshot(snapshot))
3

julia> isnothing(next_snapshot(get_last_snapshot(sim)))
true
```
"""
next_snapshot(::AbstractSnapshot)

function has_snapdata end

"""
    has_snapdata(snapshot::AbstractSnapshot) -> Bool

Returns whether the snapshot has files with particles.

Packages whose snapshots can be without them implement this method for their snapshot type. See also [`has_subdata`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> has_snapdata(get_snapshot(sim, 2))
true
```
"""
has_snapdata(::AbstractSnapshot)

function has_subdata end

"""
    has_subdata(snapshot::AbstractSnapshot) -> Bool

Returns whether the snapshot has files with halos or subhalos.

Packages whose snapshots can be without them implement this method for their snapshot type. See also [`has_snapdata`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> has_subdata(get_snapshot(sim, 2))
true
```
"""
has_subdata(::AbstractSnapshot)

"""
    CosmoParticles.redshift(snapshot::AbstractSnapshot)

Returns the redshift of the snapshot.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> redshift(snapshot)
1.0
```
"""
CosmoParticles.redshift(::AbstractSnapshot)

"""
    Cosmology.scale_factor(snapshot::AbstractSnapshot)

Returns the scale factor `1 / (1 + z)` at the redshift `z` of the snapshot of a cosmological simulation.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> scale_factor(get_snapshot(sim, 2))
0.5
```
"""
Cosmology.scale_factor(snapshot::AbstractSnapshot) = scale_factor(redshift(snapshot))

"""
    Cosmology.lookback_time(snapshot::AbstractSnapshot)

Returns the lookback time of the snapshot in Gyr, or 0 if the simulation is not cosmological.

See [Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl).

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively (physical and comoving are the same for times). The lookback time is computed from the
  redshift, so `units=:sim` returns the same value as `units=:physical`.
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> round(lookback_time(snapshot); digits=2)
10.8

julia> round(u"Gyr", lookback_time(snapshot; unitful=true); digits=2)
10.8 Gyr
```
"""
function lookback_time(s::AbstractSnapshot; units::Symbol=:physical, unitful::Bool=false)
    assert_unit_type(units)
    sim = get_simulation(s)
    if is_cosmological(sim)
        lb = lookback_time(u"Gyr", cosmology(sim), redshift(s))
    else
        lb = 0.0u"Gyr"
    end

    return units !== :sim && unitful ? lb : ustrip(lb)
end

"""
    simulation_time(snapshot::AbstractSnapshot)

Returns the time of the snapshot.

For cosmological simulations, this is the age of the universe in Gyr computed from the redshift. For
non-cosmological simulations, this is the time saved in the simulation output, as returned by
[`simulation_time_isolated`](@ref).

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively (physical and comoving are the same for times). For non-cosmological simulations,
  `units=:sim` returns the time as saved in the simulation output. For cosmological simulations, the time is
  computed from the redshift, so `units=:sim` returns the same value as `units=:physical`.
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_last_snapshot(sim);

julia> round(simulation_time(snapshot); digits=2)
18.84

julia> round(u"Gyr", simulation_time(snapshot; unitful=true); digits=2)
18.84 Gyr
```
"""
function simulation_time(s::AbstractSnapshot; units::Symbol=:physical, unitful::Bool=false)
    assert_unit_type(units)
    sim = get_simulation(s)
    if is_cosmological(sim)
        age = Cosmology.age(u"Gyr", cosmology(sim), redshift(s))
        return units !== :sim && unitful ? age : ustrip(age)
    else
        return simulation_time_isolated(s; units, unitful)
    end
end

function simulation_time_isolated end

"""
    CosmoReaderBase.simulation_time_isolated(s::AbstractSnapshot)

Returns the time of the snapshot for an isolated simulation.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively (physical and comoving are the same for times). With `units=:sim`, the time is returned
  as saved in the simulation output.
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.

This is called by [`simulation_time`](@ref).

# Examples
```jldoctest; setup = :(sim = mocksim(; cosmological=false))
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> is_cosmological(sim)
false

julia> snapshot = get_snapshot(sim, 2);

julia> CosmoReaderBase.simulation_time_isolated(snapshot)
2.0
```
"""
simulation_time_isolated(s::AbstractSnapshot)

"""
    Cosmology.cosmology(snapshot::AbstractSnapshot) -> Cosmology.AbstractCosmology

Returns the cosmology associated with the simulation of the snapshot.

See [Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot) == cosmology(sim)
true
```
"""
cosmology(s::AbstractSnapshot) = cosmology(get_simulation(s))

"""
    boxcorners(snapshot::AbstractSnapshot) -> Vector, Vector

Returns a tuple of the lower left and upper right corners.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> boxcorners(snapshot)
([0.0, 0.0, 0.0], [100.0, 100.0, 100.0])

julia> boxcorners(snapshot; units=:comoving)
([0.0, 0.0, 0.0], [200.0, 200.0, 200.0])
```
"""
function boxcorners(s::AbstractSnapshot; units::Symbol=:physical, unitful::Bool=false)
    assert_unit_type(units)
    sim = get_simulation(s)
    if units === :physical && is_cosmological(sim)
        a = scale_factor(s)
        corners = boxcorners(sim; units=:comoving, unitful)
        return _product(corners[1], a), _product(corners[2], a)
    else
        return boxcorners(sim; units=units === :physical ? :comoving : units, unitful)
    end
end

"""
    boxlengths(snapshot::AbstractSnapshot) -> Vector

Returns a vector of the side lengths along the three axes.

# Keyword arguments
- `units::Symbol=:physical`: has to be `:sim`, `:physical`, or `:comoving` for simulation, physical, or comoving
  units, respectively
- `unitful::Bool=false`: whether unitful units should be added to the properties or not. This is ignored if
  `units=:sim`.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> boxlengths(snapshot)
3-element Vector{Float64}:
 100.0
 100.0
 100.0

julia> boxlengths(snapshot; units=:comoving)
3-element Vector{Float64}:
 200.0
 200.0
 200.0
```
"""
function boxlengths(s::AbstractSnapshot; units::Symbol=:physical, unitful::Bool=false)
    assert_unit_type(units)
    sim = get_simulation(s)
    if units === :physical && is_cosmological(sim)
        a = scale_factor(s)
        return _product(boxlengths(sim; units=:comoving, unitful), a)
    else
        return boxlengths(sim; units=units === :physical ? :comoving : units, unitful)
    end
end

particle_properties(s::AbstractSnapshot) = particle_properties(get_config(get_simulation(s)))
particle_types(s::AbstractSnapshot) = particle_types(get_config(get_simulation(s)))
halo_properties(s::AbstractSnapshot) = halo_properties(get_config(get_simulation(s)))
subhalo_properties(s::AbstractSnapshot) = subhalo_properties(get_config(get_simulation(s)))
