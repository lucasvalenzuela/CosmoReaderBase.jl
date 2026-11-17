"""
    abstract type AbstractSimulationParticleCollection{AS,AP} <: AbstractParticleCollection{AP} end

Abstract type representing a particle collection belonging to a `snapshot::AS<:AbstractSnapshot` with
`particles::AP<:AbstractParticles`.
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

# Snapshot description for `show`: the redshift for cosmological simulations or the simulation time otherwise, and
# the simulation name.
function _show_snapshot(io::IO, snapshot::AbstractSnapshot)
    sim = get_simulation(snapshot)
    if is_cosmological(sim)
        print(io, " at z = ", round(redshift(snapshot); sigdigits=4))
    else
        t = simulation_time(snapshot; unitful=true)
        print(io, " at t = ", round(ustrip(t); sigdigits=4) * unit(t))
    end
    println(io, " in ", get_name(sim))
end


"""
    struct SimulationParticleCollection{AS<:AbstractSnapshot,AP<:AbstractParticles} <: AbstractSimulationParticleCollection{AS,AP}
        snapshot::AS
        particles::OrderedDict{Symbol,AP}
    end

Particle collection belonging to a snapshot of a cosmological simulation.
"""
struct SimulationParticleCollection{AS<:AbstractSnapshot,AP<:AbstractParticles} <:
       AbstractSimulationParticleCollection{AS,AP}
    snapshot::AS
    particles::OrderedDict{Symbol,AP}
end


"""
    SimulationParticleCollection([::Type{AP}=Particles,] snapshot::AbstractSnapshot) where {AP<:AbstractParticles}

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
) where {AP<:AbstractParticles,AS<:AbstractSnapshot}
    return SimulationParticleCollection{AS,AP}(snapshot, OrderedDict{Symbol,AP}())
end
function SimulationParticleCollection(s::AS) where {AS<:AbstractSnapshot}
    return SimulationParticleCollection(Particles, s)
end

"""
    SimulationParticleCollection(snapshot::AbstractSnapshot, pairs::Pair{Symbol,AP}...) where {AP<:AbstractParticles}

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
    pair::Pair{Symbol,AP},
    pairs::Pair{Symbol,AP}...,
) where {AP<:AbstractParticles,AS<:AbstractSnapshot}
    SimulationParticleCollection{AS,AP}(snapshot, _particles_dict(AP, (pair, pairs...)))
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
    SimulationParticleCollection(snapshot::AbstractSnapshot, p::Particles...)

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
function SimulationParticleCollection(snapshot::AbstractSnapshot, p::Particles, ps::Particles...)
    particles = _particles_dict(Particles, (q.type => q for q in (p, ps...)))
    return SimulationParticleCollection(snapshot, particles)
end


Base.copy(pc::SimulationParticleCollection) = SimulationParticleCollection(pc.snapshot, copy(pc.particles))
Base.empty(pc::SimulationParticleCollection) = SimulationParticleCollection(pc.snapshot, empty(pc.particles))
function Base.:(==)(pc1::SimulationParticleCollection, pc2::SimulationParticleCollection)
    return pc1.snapshot == pc2.snapshot && pc1.particles == pc2.particles
end
Base.hash(pc::SimulationParticleCollection, h::UInt) =
    hash(pc.particles, hash(pc.snapshot, hash(:SimulationParticleCollection, h)))

function Base.propertynames(pc::SimulationParticleCollection, private::Bool=false)
    if private
        return [fieldnames(SimulationParticleCollection) |> collect; :all; keys(pc) |> collect]
    else
        return [:snapshot; :all; keys(pc) |> collect]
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

A halo's particle collection belonging to a snapshot of a cosmological simulation.

Individual properties of the halo can be saved in `props`. The reading routines
will use `props` to save properties in simulation units. To get the values converted to units,
[`read_prop`](@ref) should be used.

Two `Halo`s are equal ([`==`](@extref Base.:(==))) if they have the same snapshot, id and particles; `props` is not compared.

The following methods have to be implemented for `Halo{<:AbstractSnapshot}`:
- [`get_subhalos`](@ref)
- [`get_main_subhalo`](@ref)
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

A subhalo's particle collection belonging to a snapshot of a cosmological simulation.

Individual properties of the subhalo can be saved in `props`. The reading routines
will use `props` to save properties in simulation units. To get the values converted to units,
[`read_prop`](@ref) should be used.

Two `Subhalo`s are equal ([`==`](@extref Base.:(==))) if they have the same snapshot, id and particles; `props` is not compared.

The following methods have to be implemented for `Subhalo{<:AbstractSnapshot}`:
- [`get_halo(::Subhalo)`](@ref)
- [`is_main_subhalo`](@ref)
- [`get_parent_subhalo`](@ref) if parent subhalos exist
"""
struct Subhalo{AS<:AbstractSnapshot,AP<:AbstractParticles,T} <: AbstractHalo{AS,AP,T}
    snapshot::AS
    id::T
    props::Dict{Symbol,Any}
    particles::OrderedDict{Symbol,AP}
end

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
            props=Dict{Symbol,Any}(),
        ) where {AP<:AbstractParticles,AS<:AbstractSnapshot,T}
            return $H{AS,AP,T}(snapshot, id, Dict{Symbol,Any}(props), OrderedDict{Symbol,AP}())
        end
        function $H(s::AS, id, props=Dict{Symbol,Any}()) where {AS<:AbstractSnapshot}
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
            $($(String(H)))(snapshot::AbstractSnapshot, [props,] p::Particles...)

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
            particles = _particles_dict(Particles, (q.type => q for q in (p, ps...)))
            return $H(snapshot, id, Dict{Symbol,Any}(props), particles)
        end
        function $H(snapshot::AbstractSnapshot, id, p::Particles, ps::Particles...)
            return $H(snapshot, id, Dict{Symbol,Any}(), p, ps...)
        end


        Base.copy(halo::$H) = $H(halo.snapshot, halo.id, copy(halo.props), copy(halo.particles))
        Base.empty(halo::$H) = $H(halo.snapshot, halo.id, empty(halo.props), empty(halo.particles))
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
    CosmoParticles.translate_periodic(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}, posprop::Symbol=:pos)

Translates the particles periodically along the simulation box borders to minimize the distances to `centerpos`.

The particle positions are not shifted if the simulation box is not periodic. In both cases, the returned
collection is a copy as returned by [`translate`](@extref CosmoParticles.translate).

# Keyword arguments
- `units::Symbol=:physical`: the units the particles were read in with, `:sim`, `:physical`, or `:comoving`
- `unitful::Bool=false`: whether the particles were read in with unitful units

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
   4.0  198.0    6.0  100.0  100.0  160.0
 100.0  100.0  100.0  100.0  104.0   40.0
 100.0  100.0  100.0  100.0  100.0   40.0

julia> translate_periodic(pc, [10.0, 100.0, 100.0]).dm.pos
3×6 Matrix{Float64}:
   4.0   -2.0    6.0  100.0  100.0  -40.0
 100.0  100.0  100.0  100.0  104.0   40.0
 100.0  100.0  100.0  100.0  100.0   40.0
```
"""
function CosmoParticles.translate_periodic(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=:pos;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    snapshot = get_snapshot(pc)
    sim = get_simulation(snapshot)
    isperiodic(sim) || return translate(pc, zero(centerpos), posprop)

    lengths = boxlengths(snapshot; units, unitful)
    return translate_periodic(pc, centerpos, lengths, posprop)
end


"""
    CosmoParticles.translate_periodic!(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}, posprop::Symbol=:pos)

In-place version of [`translate_periodic`](@ref).

For the possible keyword arguments, see [`translate_periodic`](@ref).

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
   4.0   -2.0    6.0  100.0  100.0  -40.0
 100.0  100.0  100.0  100.0  104.0   40.0
 100.0  100.0  100.0  100.0  100.0   40.0
```
"""
function CosmoParticles.translate_periodic!(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=:pos;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    snapshot = get_snapshot(pc)
    sim = get_simulation(snapshot)
    isperiodic(sim) || return pc

    lengths = boxlengths(snapshot; units, unitful)
    return translate_periodic!(pc, centerpos, lengths, posprop)
end


"""
    CosmoParticles.translate_periodic_to_center(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}, posprop::Symbol=:pos)

Translates the specified property of the particles or collection to place `centerpos` at the origin.

The particles are translated periodically to place them closest to `centerpos`.
The particle positions are not shifted if the simulation box is not periodic.

For the possible keyword arguments, see [`translate_periodic`](@ref).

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
   4.0  198.0    6.0  100.0  100.0  160.0
 100.0  100.0  100.0  100.0  104.0   40.0
 100.0  100.0  100.0  100.0  100.0   40.0

julia> translate_periodic_to_center(pc, [10.0, 100.0, 100.0]).dm.pos
3×6 Matrix{Float64}:
 -6.0  -12.0  -4.0  90.0  90.0  -50.0
  0.0    0.0   0.0   0.0   4.0  -60.0
  0.0    0.0   0.0   0.0   0.0  -60.0
```
"""
function CosmoParticles.translate_periodic_to_center(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=:pos;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    snapshot = get_snapshot(pc)
    sim = get_simulation(snapshot)
    isperiodic(sim) || return translate(pc, -centerpos, posprop)

    lengths = boxlengths(snapshot; units, unitful)
    return translate_periodic_to_center(pc, centerpos, lengths, posprop)
end


"""
    CosmoParticles.translate_periodic_to_center!(pc::AbstractSimulationParticleCollection, centerpos::AbstractVector{<:Number}, posprop::Symbol=:pos)

In-place version of [`translate_periodic_to_center`](@ref).

For the possible keyword arguments, see [`translate_periodic`](@ref).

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
 -6.0  -12.0  -4.0  90.0  90.0  -50.0
  0.0    0.0   0.0   0.0   4.0  -60.0
  0.0    0.0   0.0   0.0   0.0  -60.0
```
"""
function CosmoParticles.translate_periodic_to_center!(
    pc::AbstractSimulationParticleCollection,
    centerpos::AbstractVector{<:Number},
    posprop::Symbol=:pos;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    snapshot = get_snapshot(pc)
    sim = get_simulation(snapshot)
    isperiodic(sim) || return translate!(pc, -centerpos, posprop)

    lengths = boxlengths(snapshot; units, unitful)
    return translate_periodic_to_center!(pc, centerpos, lengths, posprop)
end
