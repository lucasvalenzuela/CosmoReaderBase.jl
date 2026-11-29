function read_halos end

"""
    read_halos(snapshot::AbstractSnapshot, props::AbstractVector{Symbol}[, ids::AbstractVector]) -> Halos
    read_halos(snapshot::AbstractSnapshot, prop::Symbol[, ids::AbstractVector]) -> Halos

Returns the halos in a snapshot with the specified properties, or only the halos with the IDs `ids` in the order
of `ids`. The halos also hold the ID property (see
[`id_property`](@ref CosmoReaderBase.id_property)) if it is not requested.

# Keyword arguments
For the possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> halos = read_halos(snapshot, [:mvir, :rvir])
Halos at z = 1.0 in Box
3 Halos
 id mvir rvir

julia> halos.mvir
3-element Vector{Float64}:
 5.0
 3.0
 2.0

julia> read_halos(snapshot, :mvir, [3, 1]).mvir
2-element Vector{Float64}:
 2.0
 5.0
```
"""
read_halos(::AbstractSnapshot, ::AbstractVector{Symbol})

read_halos(snapshot::AbstractSnapshot, prop::Symbol, args...; kwargs...) =
    read_halos(snapshot, [prop], args...; kwargs...)

function read_subhalos end

"""
    read_subhalos(snapshot::AbstractSnapshot, props::AbstractVector{Symbol}[, ids::AbstractVector]) -> Subhalos
    read_subhalos(snapshot::AbstractSnapshot, prop::Symbol[, ids::AbstractVector]) -> Subhalos

Returns the subhalos in a snapshot with the specified properties, or only the subhalos with the IDs `ids` in the order
of `ids`. The subhalos also hold the ID property (see
[`id_property`](@ref CosmoReaderBase.id_property)) if it is not requested.

# Keyword arguments
For the possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> cosmology(snapshot).h, redshift(snapshot)
(0.5, 1.0)

julia> subhalos = read_subhalos(snapshot, [:msub])
Subhalos at z = 1.0 in Box
3 Subhalos
 id msub

julia> subhalos.msub
3-element Vector{Float64}:
 4.0
 1.0
 3.0
```
"""
read_subhalos(::AbstractSnapshot, ::AbstractVector{Symbol})

read_subhalos(snapshot::AbstractSnapshot, prop::Symbol, args...; kwargs...) =
    read_subhalos(snapshot, [prop], args...; kwargs...)

# """
# read_halos_in_cuboid(snapshot::AbstractSnapshot, props::AbstractVector{<:Symbol}, lowerleft::AbstractArray, upperright::AbstractArray) -> Halos

# Returns the halos within the cuboid given by the lower left and upper right corner in a snapshot with the
# specified properties.
# Particles are shifted across the box borders if the cuboid reaches across the borders and the box is periodic.

# # Keyword arguments
# For the possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref), and additionally:
# - `shift_to_center=false`: if `true`, the particle positions are shifted such that `centerpos` becomes the
# origin. Particles are shifted across the box borders if the box is periodic.
# """
# function read_halos_in_cuboid(
# ::AbstractSnapshot,
# ::AbstractVector{Symbol},
# ::AbstractVector,
# ::AbstractVector,
# ) end

# """
# read_subhalos_in_cuboid(snapshot::AbstractSnapshot, props::AbstractVector{<:Symbol}, lowerleft::AbstractArray, upperright::AbstractArray) -> Halos

# Returns the subhalos within the cuboid given by the lower left and upper right corner in a snapshot with the
# specified properties.

# Like [`read_halos_in_cuboid`](@ref), just for subhalos.
# """
# function read_subhalos_in_cuboid(
# ::AbstractSnapshot,
# ::AbstractVector{Symbol},
# ::AbstractVector,
# ::AbstractVector,
# ) end

"""
    read_halos(snapshot::AbstractSnapshot, props::AbstractVector{<:Symbol}, ids::AbstractVector) -> Halos
    read_halos(snapshot::AbstractSnapshot, prop::Symbol, ids::AbstractVector) -> Halos

Returns the halos with the given ids in a snapshot with the specified properties.

For the possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> read_halos(snapshot, [:id, :mvir], [1, 3]).id
2-element Vector{Int64}:
 1
 3
```
"""
read_halos(::AbstractSnapshot, ::AbstractVector{Symbol}, ::AbstractVector)

"""
    read_subhalos(snapshot::AbstractSnapshot, props::AbstractVector{<:Symbol}, ids::AbstractVector) -> Subhalos
    read_subhalos(snapshot::AbstractSnapshot, prop::Symbol, ids::AbstractVector) -> Subhalos

Returns the subhalos with the given ids in a snapshot with the specified properties.

For the possible keywords, see [`read_particles(::AbstractSnapshot)`](@ref).

# Examples
```jldoctest
julia> sim isa CosmoReaderBase.AbstractCosmoSimulation
true

julia> snapshot = get_snapshot(sim, 2);

julia> read_subhalos(snapshot, [:id, :msub], [2, 3]).id
2-element Vector{Int64}:
 2
 3
```
"""
read_subhalos(::AbstractSnapshot, ::AbstractVector{Symbol}, ::AbstractVector)
