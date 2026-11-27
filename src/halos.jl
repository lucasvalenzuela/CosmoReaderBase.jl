function get_subhalos end

"""
    get_subhalos(halo::Halo) -> Vector{Subhalo}

Returns the subhalos of the halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> subhalos = get_subhalos(Halo(snapshot, 1));

julia> CosmoReaderBase.get_id.(subhalos)
2-element Vector{Int64}:
 1
 2
```
"""
get_subhalos(::Halo)

function get_halo end

"""
    get_halo(subhalo::Subhalo) -> Halo

Returns the host halo of the subhalo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> get_halo(Subhalo(snapshot, 3))
Halo 2 at z = 1.0 in Box
```
"""
get_halo(::Subhalo)

function get_parent_subhalo end

"""
    get_parent_subhalo(subhalo::Subhalo) -> Union{Subhalo,Nothing}

Returns the parent subhalo of the subhalo, or `nothing` if it does not have a parent subhalo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> isnothing(get_parent_subhalo(Subhalo(snapshot, 2)))
true
```
"""
get_parent_subhalo(::Subhalo)

function get_main_subhalo end

"""
    get_main_subhalo(halo::Halo) -> Union{Subhalo,Nothing}

Returns the main subhalo of the halo, or `nothing` if the halo has no subhalos.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> get_main_subhalo(Halo(snapshot, 2))
Subhalo 3 at z = 1.0 in Box

julia> isnothing(get_main_subhalo(Halo(snapshot, 3)))
true
```
"""
get_main_subhalo(::Halo)

"""
    is_main_subhalo(subhalo::Subhalo)

Returns true if the subhalo is the main subhalo in the host halo.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> is_main_subhalo(Subhalo(snapshot, 1)), is_main_subhalo(Subhalo(snapshot, 2))
(true, false)
```
"""
function is_main_subhalo(s::Subhalo)
    smain = get_main_subhalo(get_halo(s))
    return smain.id == s.id
end



"""
    abstract type AbstractHalos <: AbstractParticles end

Abstract type for lists of halo properties.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractHalos`.
"""
abstract type AbstractHalos <: AbstractParticles end

for H in [:Halos, :Subhalos]
    quote
        """
            struct $($(String(H))){AS<:AbstractSnapshot} <: AbstractHalos
                snapshot::AS
                props::Dict{Symbol,Any}
            end

        Property list of $($(lowercase(String(H)))) at a given `snapshot`.

        See the documentation of
        [`AbstractParticles`](@extref CosmoParticles.AbstractParticles)
        for how to access and set the properties.

        The property arrays have 1-based indexing. Indexing with an integer from `1` to `length(h)` returns a [`$($(String(H)[1:end-1]))`](@ref) with the ID at
        that index, which `h` holds under one of the identifiers (see
        [`property_identifiers`](@ref CosmoReaderBase.property_identifiers)) of the ID property
        [`id_property`](@ref CosmoReaderBase.id_property), and iterating
        returns all of them in order. As for particles, [`keys`](@extref Base.keys) and
        [`eachindex`](@extref Base.eachindex) return the property names.
        """
        struct $H{AS<:AbstractSnapshot} <: AbstractHalos
            snapshot::AS
            props::Dict{Symbol,Any}

            function $H{AS}(snapshot, props) where {AS<:AbstractSnapshot}
                props = convert(Dict{Symbol,Any}, props)
                foreach(_require_one_based, values(props))
                return new{AS}(snapshot, props)
            end
        end
        $H(snapshot::AS, props::AbstractDict) where {AS<:AbstractSnapshot} = $H{AS}(snapshot, props)

        """
            $($(String(H)))(snapshot::AbstractSnapshot[, pairs::Pair...])

        Create a [`$($(String(H)))`](@ref) object at the given `snapshot` and pairs of `Symbol` to the property
        values. The properties are set one after another like `h[key] = val`, so they need the same number of
        $($(lowercase(String(H)))).

        # Examples
        ```jldoctest
        julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
        true

        julia> snapshot = get_snapshot(sim, 2);

        julia> h = $($(String(H)))(snapshot, :id => [1, 2], :$($(H === :Halos ? "mvir" : "msub")) => [5.0, 3.0])
        $($(String(H))) at z = 1.0 in Box
        2 $($(String(H)))
         id $($(H === :Halos ? "mvir" : "msub"))
        ```
        """
        $H(snapshot::AbstractSnapshot) = $H(snapshot, Dict{Symbol,Any}())
        function $H(snapshot::AbstractSnapshot, pairs::Pair...)
            h = $H(snapshot)
            for (key, val) in pairs
                h[key] = val
            end
            return h
        end

        CosmoParticles.particle_name(::$H) = $(String(H))
    end |> eval
end

# Halos are indexed from 1 to their number, so their property arrays have 1-based indexing.
_require_one_based(val::AbstractArray) = Base.require_one_based_indexing(val)
_require_one_based(_) = nothing

function Base.setindex!(h::AbstractHalos, val, sym::Symbol)
    _require_one_based(val)
    return @invoke setindex!(h::AbstractParticles, val, sym::Symbol)
end

Base.copy(h::AH) where {AH<:AbstractHalos} = AH(h.snapshot, copy(h.props))
Base.empty(h::AH) where {AH<:AbstractHalos} = AH(h.snapshot, empty(h.props))
Base.:(==)(h1::AH, h2::AH) where {AH<:AbstractHalos} =
    h1.snapshot == h2.snapshot && isequal(h1.props, h2.props)
Base.hash(h::AH, x::UInt) where {AH<:AbstractHalos} = hash(h.props, hash(h.snapshot, hash(nameof(AH), x)))

"""
    get_snapshot(h::AbstractHalos)

Returns the snapshot of the halos.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> halos = read_halos(snapshot, [:mvir]);

julia> get_snapshot(halos) == snapshot
true
```
"""
get_snapshot(h::AbstractHalos) = h.snapshot

"""
    CosmoParticles.redshift(h::AbstractHalos)

Returns the redshift of the halos.

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> halos = read_halos(get_snapshot(sim, 2), [:mvir]);

julia> redshift(halos)
1.0
```
"""
CosmoParticles.redshift(h::AbstractHalos) = CosmoParticles.redshift(h.snapshot)

function Base.propertynames(h::AH, private::Bool=false) where {AH<:AbstractHalos}
    if private
        return [fieldnames(AH) |> collect; keys(h) |> collect]
    else
        return [:snapshot; keys(h) |> collect]
    end
end

function Base.show(io::IO, mime::MIME"text/plain", h::AbstractHalos)
    printstyled(io, String(CosmoParticles.particle_name(h)); bold=true)
    _show_snapshot(io, get_snapshot(h))
    CosmoParticles.show_properties(io, mime, h)
end


function _throw_missing_ids(snapshot::AbstractSnapshot, idprop::Symbol, T::Type)
    identifiers = property_identifiers(snapshot, idprop, T)
    required = if length(identifiers) == 1
        "the property $(repr(only(identifiers)))"
    else
        "one of the properties $(join(repr.(identifiers), ", "))"
    end
    throw(ArgumentError("creating a $(nameof(T)) requires $required"))
end

# Returns the IDs of the halos or subhalos `h` of type `T`. The ID property of the reader comes first if the IDs are
# held under several identifiers.
function _halo_ids(h::AbstractHalos, T::Type)
    idprop = id_property(h.snapshot, T)
    haskey(h, idprop) || (idprop = _present_identifier(h, h.snapshot, idprop, T, "IDs"))
    haskey(h, idprop) || _throw_missing_ids(h.snapshot, idprop, T)
    return h[idprop]
end

# The IDs are passed as an argument, so that the construction of the halos is inferred for their type.
_halo_at(T::Type, snapshot::AbstractSnapshot, ids::AbstractVector, index) = T(snapshot, ids[index])
_iterate_halos(T::Type, snapshot::AbstractSnapshot, ids::AbstractVector, index) =
    index > lastindex(ids) ? nothing : (T(snapshot, ids[index]), (ids, index + 1))

for (H, T) in [(:Halos, :Halo), (:Subhalos, :Subhalo)]
    quote
        Base.getindex(h::$H, index::Integer) = _halo_at($T, h.snapshot, _halo_ids(h, $T), index)

        # the IDs are looked up once and passed on in the state
        function Base.iterate(h::$H)
            # an empty collection does not need to hold the IDs
            iszero(length(h)) && return nothing
            ids = _halo_ids(h, $T)
            return _iterate_halos($T, h.snapshot, ids, firstindex(ids))
        end
        Base.iterate(h::$H, (ids, index)) = _iterate_halos($T, h.snapshot, ids, index)

        Base.eltype(::Type{<:$H}) = $T
    end |> eval
end

Base.length(h::AbstractHalos) = CosmoParticles.particle_number(h)
Base.firstindex(::AbstractHalos) = 1
Base.lastindex(h::AbstractHalos) = length(h)
