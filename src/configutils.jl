"""
    CosmoReaderBase.assert_unit_type(units::Symbol)

Returns `true` if `units` has one of the supported values, else throws an `ArgumentError`.

The supported values for `units` are `:physical`, `:comoving`, and `:sim`.

# Examples
```jldoctest
julia> CosmoReaderBase.assert_unit_type(:comoving)
true

julia> CosmoReaderBase.assert_unit_type(:km)
ERROR: ArgumentError: invalid units :km, which have to be :physical, :comoving, or :sim
```
"""
function assert_unit_type(units::Symbol)
    if units !== :physical && units !== :comoving && units !== :sim
        throw(ArgumentError("invalid units :$units, which have to be :physical, :comoving, or :sim"))
    end

    return true
end

"""
    CosmoReaderBase.assert_pos_of_unit_type(pos, units::Symbol, unitful::Bool)   
    CosmoReaderBase.assert_pos_of_unit_type(::Type, units::Symbol, unitful::Bool)

Returns `true` if the position value and the units are compatible, else throws an `ArgumentError`. The elements of
a tuple are checked individually.

The supported combinations are the following:
- If `units` is `:physical` or `:comoving` and `unitful === true`, the value has to be a unitful quantity.
- If `units` is `:sim` or `unitful === false`, the value has to be a non-unitful real quantity.

# Examples
```jldoctest
julia> CosmoReaderBase.assert_pos_of_unit_type([1.0, 2.0, 3.0]u"kpc", :physical, true)
true

julia> CosmoReaderBase.assert_pos_of_unit_type([1.0, 2.0, 3.0], :sim, false)
true
```
"""
assert_pos_of_unit_type(_::T, units, unitful) where {T} = assert_pos_of_unit_type(T, units, unitful)
assert_pos_of_unit_type(_::AbstractArray{T}, units, unitful) where {T} =
    assert_pos_of_unit_type(T, units, unitful)
function assert_pos_of_unit_type(pos::Tuple, units, unitful)
    foreach(x -> assert_pos_of_unit_type(x, units, unitful), pos)
    return true
end
function assert_pos_of_unit_type(T::Type, units::Symbol, unitful::Bool)
    assert_unit_type(units)
    if (units === :physical || units === :comoving) && unitful && !(T <: Unitful.Length)
        throw(
            ArgumentError(
                "the position and radius have to be unitful lengths such as 10u\"kpc\" with unitful=true",
            ),
        )
    elseif (!unitful || units === :sim) && !(T <: Real)
        throw(
            ArgumentError(
                "the position and radius cannot be unitful with unitful=false or units=:sim, pass real values such as 10 instead",
            ),
        )
    end

    return true
end


"""
    abstract type AbstractSnapParams end

Abstract type containing parameters for conversion of properties between simulation and physical
or comoving units.

This type is not exported; it is accessible as `CosmoReaderBase.AbstractSnapParams`.
"""
abstract type AbstractSnapParams end

"""
    struct SnapParams{T,S} <: AbstractSnapParams
        h0::T
        z::S
    end

Type containing little h and redshift `z` for property conversions.

This type is not exported; it is accessible as `CosmoReaderBase.SnapParams`.

# Examples
```jldoctest
julia> p = CosmoReaderBase.SnapParams(0.7, 1.0);

julia> p.h0, p.z
(0.7, 1.0)
```
"""
struct SnapParams{T,S} <: AbstractSnapParams
    h0::T
    z::S
end


"""
    CosmoReaderBase.convert_by_factor(a, factor, u::Unitful.Units)
    CosmoReaderBase.convert_by_factor!(a::AbstractArray, factor, u::Unitful.Units)

Multiply the scalar or array `a` with `factor` and the unit `u` or strip the unit if `a` is unitful.

The `convert_by_factor!` function modifies the arrays in-place.
Any of `factor` and `u` can be `nothing`.

# Examples
```jldoctest
julia> CosmoReaderBase.convert_by_factor(1.5, 2, u"kpc")
3.0 kpc

julia> CosmoReaderBase.convert_by_factor(3.0u"kpc", 0.5, u"pc")
1500.0
```
"""
function convert_by_factor(a::Real, factor::Real, _::Nothing)
    return _product(a, factor)
end

function convert_by_factor(a::Real, _::Nothing, _::Nothing)
    a
end

# A factor outside the finite, normal range of the floating-point type of an array turns the converted values into
# infinities or zeros. The non-in-place conversions then return arrays of the type of the factor, and the in-place
# conversions throw.
_representable(factor::Real, ::Type{T}) where {T<:AbstractFloat} =
    iszero(factor) || floatmin(T) <= abs(factor) <= floatmax(T)
_representable(::Real, ::Type) = true

_numtype(::Type{T}) where {T<:Real} = T
_numtype(::Type{<:Quantity{T}}) where {T} = T
_numtype(::Type{T}) where {T<:AbstractArray} = _numtype(eltype(T))

# Number type of values of type `T` converted by `factor` in the non-in-place conversions: integers become
# floating-point numbers, and floating-point numbers keep their type unless the factor lies outside its range.
function _converted_numtype(::Type{T}, factor::Real) where {T}
    F = float(_numtype(T))
    return _representable(factor, F) ? F : promote_type(F, typeof(float(factor)))
end
_converted_numtype(a::AbstractArray, factor::Real) = _converted_numtype(eltype(a), factor)

# The scalar `a` multiplied by `factor` in the converted number type.
function _product(a::Real, factor::Real)
    F = _converted_numtype(typeof(a), factor)
    return convert(F, a) * convert(F, factor)
end

# `a` multiplied by `factor` in a new array of the converted number type.
function _product(a::AbstractArray, factor::Real)
    F = _converted_numtype(a, factor)
    F === _numtype(eltype(a)) && return CosmoParticles.product_preserve_type(a, factor)
    return a .* convert(F, factor)
end

# Factor that converts values in the unit `from` to the unit `to`, exact (an integer or rational number) where possible.
_unit_conversion(to::Unitful.Units, from::Unitful.Units) = ustrip(to, 1 * from)

# Factor of the conversion of the values of `a` to the unit `u`, including the factor between their units.
_unit_factor(a::AbstractArray{Q}, factor::Real, u::Unitful.Units) where {Q<:Quantity} =
    factor * _unit_conversion(u, unit(Q))

# The values of the unitful `a` multiplied by `factor` and stripped of the unit `u` in a new array.
function _product_ustrip(a::AbstractArray{Q}, factor::Real, u::Unitful.Units) where {Q<:Quantity}
    unitfactor = _unit_factor(a, factor, u)
    F = _converted_numtype(a, unitfactor)
    F === _numtype(Q) || return ustrip.(a) .* convert(F, unitfactor)
    a = isone(factor) ? copy(a) : CosmoParticles.product_preserve_type(a, factor)
    return CosmoParticles.ustrip_lazy!(u, a)
end

function _assert_representable(a::AbstractArray, factor::Real)
    T = _numtype(eltype(a))
    _representable(factor, T) || throw(
        ArgumentError(
            "the conversion factor $factor is outside the range of $T, so the values cannot be converted in place; " *
            "the non-in-place conversion returns an array of $(promote_type(T, typeof(float(factor))))",
        ),
    )
    return nothing
end

function convert_by_factor(a::AbstractArray{T}, factor::Real, _::Nothing) where {T<:Real}
    _product(a, factor)
end

function convert_by_factor(a::AbstractArray{T}, _::Nothing, _::Nothing) where {T<:Real}
    copy(a)
end

function convert_by_factor!(a::AbstractArray{T}, factor::Real, _::Nothing) where {T<:Real}
    _assert_representable(a, factor)
    CosmoParticles.product_preserve_type!(a, factor)
end

function convert_by_factor!(a::AbstractArray{T}, _::Nothing, _::Nothing) where {T<:Real}
    a
end


function convert_by_factor(a::Real, factor::Real, u::U) where {U<:Unitful.Units}
    return _product(a, factor) * u
end

function convert_by_factor(a::Real, _::Nothing, u::U) where {U<:Unitful.Units}
    a * u
end

function convert_by_factor(a::AbstractArray{T}, factor::Real, u::U) where {T<:Real,U<:Unitful.Units}
    a = _product(a, factor)
    Q = Quantity{eltype(a),dimension(u),U}
    return reinterpret(Q, a)
end

function convert_by_factor(a::AbstractArray{T}, _::Nothing, u::U) where {T<:Real,U<:Unitful.Units}
    a = copy(a)
    Q = Quantity{T,dimension(u),U}
    return reinterpret(Q, a)
end

function convert_by_factor!(a::AbstractArray{T}, factor::Real, u::U) where {T<:Real,U<:Unitful.Units}
    _assert_representable(a, factor)
    CosmoParticles.product_preserve_type!(a, factor)
    Q = Quantity{T,dimension(u),U}
    return reinterpret(Q, a)
end

function convert_by_factor!(a::AbstractArray{T}, _::Nothing, u::U) where {T<:Real,U<:Unitful.Units}
    Q = Quantity{T,dimension(u),U}
    return reinterpret(Q, a)
end


function convert_by_factor(a::Quantity, factor::Real, u::U) where {U<:Unitful.Units}
    return _product(ustrip(a), factor * _unit_conversion(u, unit(a)))
end

function convert_by_factor(a::Quantity, _::Nothing, u::U) where {U<:Unitful.Units}
    return _product(ustrip(a), _unit_conversion(u, unit(a)))
end

function convert_by_factor(a::AbstractArray{Q}, factor::Real, u::U) where {Q<:Quantity,U<:Unitful.Units}
    return _product_ustrip(a, factor, u)
end

function convert_by_factor(a::AbstractArray{Q}, _::Nothing, u::U) where {Q<:Quantity,U<:Unitful.Units}
    return _product_ustrip(a, 1, u)
end

function convert_by_factor!(a::AbstractArray{Q}, factor::Real, u::U) where {Q<:Quantity,U<:Unitful.Units}
    _assert_representable(a, _unit_factor(a, factor, u))
    a = CosmoParticles.product_preserve_type!(a, factor)
    return CosmoParticles.ustrip_lazy!(u, a)
end

function convert_by_factor!(a::AbstractArray{Q}, _::Nothing, u::U) where {Q<:Quantity,U<:Unitful.Units}
    _assert_representable(a, _unit_factor(a, 1, u))
    return CosmoParticles.ustrip_lazy!(u, a)
end


"""
    CosmoReaderBase.convert_sim_to(a, prop::Symbol, simunits::AbstractDict, params::AbstractSnapParams; units=:physical, unitful=false, propexp)
    CosmoReaderBase.convert_sim_to!(a, prop::Symbol, simunits::AbstractDict, params::AbstractSnapParams; units=:physical, unitful=false, propexp)

Returns the (in-place) property array converted from simulation to other units given by `units`.

Floating-point values keep their type, unless the conversion factor lies outside the range of that type: then the
non-in-place version returns values of the type of the factor, and the in-place version throws. If a conversion factor
applies, integer values are converted to floating-point values by the non-in-place version. Without a factor, e.g.,
with `units=:sim` or for a property such as the IDs that has no factor in `simunits` and no entry in `propexp`, the
values keep their type, so integers stay integers also with `units=:physical` or `unitful=true`.

A property without an entry in `simunits` is not converted from simulation to comoving units and has no unit, also
with `unitful=true`, so that properties with unknown units can be returned as they are stored. With
`units=:physical`, the factor from comoving to physical units still applies if `propexp` has an entry for the
property.

# Arguments
- `prop::Symbol`: property name to be converted, this is used to look up conversion information from `simunits`
  and `propexp`
- `simunits::AbstractDict`: dictionary of the format `prop => (func, unit)`, where `func` is a function that takes a
  `AbstractSnapParams` object as an argument and returns the conversion factor from simulation to comoving units
- `params::AbstractSnapParams`: parameters of the snapshot typically containing little h and the redshift

# Keyword arguments
- `units::Symbol=:physical`: one of `:sim`, `:physical`, or `:comoving`
- `unitful::Bool=false`: `true` if the returned scalar or array should be unitful objects
- `propexp=Dict{Symbol,Float64}(:pos => 1, :vel => 1)`: dictionary of the format `prop => n`, where `n` is the
  positional dimension of the unit (e.g. 1 for positions or -3 for densities)

# Examples
```jldoctest
julia> simunits = Dict(:pos => (p -> 1 / p.h0, u"kpc"));

julia> params = CosmoReaderBase.SnapParams(0.5, 1.0);

julia> CosmoReaderBase.convert_sim_to(10.0, :pos, simunits, params; units=:comoving)
20.0

julia> CosmoReaderBase.convert_sim_to(10.0, :pos, simunits, params; unitful=true)
10.0 kpc
```
"""
function convert_sim_to end


"""
    CosmoReaderBase.convert_to_sim(a, prop::Symbol, simunits::AbstractDict, params::AbstractSnapParams; units=:physical, propexp)
    CosmoReaderBase.convert_to_sim!(a, prop::Symbol, simunits::AbstractDict, params::AbstractSnapParams; units=:physical, propexp)

Returns the (in-place) property array converted from the units given by `units` to simulation units.

Floating-point values keep their type, unless the conversion factor lies outside the range of that type: then the
non-in-place version returns values of the type of the factor, and the in-place version throws. If a conversion factor
applies, integer values are converted to floating-point values by the non-in-place version. Without a factor, e.g.,
with `units=:sim` or for a property such as the IDs that has no factor in `simunits` and no entry in `propexp`, the
values keep their type, so integers stay integers also with `units=:physical`.

A property without an entry in `simunits` is not converted from comoving to simulation units. With
`units=:physical`, the factor from physical to comoving units still applies if `propexp` has an entry for the
property.

# Arguments
- `prop::Symbol`: property name to be converted, this is used to look up conversion information from `simunits`
  and `propexp`
- `simunits::AbstractDict`: dictionary of the format `prop => (func, unit)`, where `func` is a function that takes a
  `AbstractSnapParams` object as an argument and returns the conversion factor from simulation to comoving units
- `params::AbstractSnapParams`: parameters of the snapshot typically containing little h and the redshift

# Keyword arguments
- `units::Symbol=:physical`: one of `:sim`, `:physical`, or `:comoving`
- `propexp=Dict{Symbol,Float64}(:pos => 1, :vel => 1)`: dictionary of the format `prop => n`, where `n` is the
  positional dimension of the unit (e.g. 1 for positions or -3 for densities)

# Examples
```jldoctest
julia> simunits = Dict(:pos => (p -> 1 / p.h0, u"kpc"));

julia> params = CosmoReaderBase.SnapParams(0.5, 1.0);

julia> CosmoReaderBase.convert_to_sim(20.0, :pos, simunits, params; units=:comoving)
10.0

julia> CosmoReaderBase.convert_to_sim(10.0u"kpc", :pos, simunits, params)
10.0
```
"""
function convert_to_sim end

_assert_not_unitful(_) = nothing
_assert_not_unitful(::Union{Quantity,AbstractArray{<:Quantity}}) =
    throw(ArgumentError("values in simulation units cannot be unitful, but a unitful value was passed"))

# The unit to strip from `a`, which is the unit of the property `prop` in simulation units.
_to_sim_unit(::Union{Real,AbstractArray{<:Real}}, u, ::Symbol) = nothing
_to_sim_unit(::Union{Quantity,AbstractArray{<:Quantity}}, u, ::Symbol) = u
_to_sim_unit(::Union{Quantity,AbstractArray{<:Quantity}}, ::Nothing, prop::Symbol) =
    throw(ArgumentError("the property :$prop has no unit, so its values cannot be unitful"))

# default of the keyword argument `propexp` of the conversion functions, which only read it
const DEFAULT_PROPEXP = Dict{Symbol,Float64}(:pos => 1, :vel => 1)

for (excl, sim_return) in zip(["", "!"], [:(copy(a)), :a])
    quote
        function $(Symbol("convert_sim_to", excl))(
            a,
            prop::Symbol,
            simunits::AbstractDict,
            params::AbstractSnapParams;
            units::Symbol=:physical,
            unitful::Bool=false,
            propexp=DEFAULT_PROPEXP,
        )
            assert_unit_type(units)
            _assert_not_unitful(a)

            units === :sim && return $sim_return

            f, u = get(simunits, prop, (nothing, nothing))
            u = unitful ? u : nothing

            factor = nothing
            if units === :physical && haskey(propexp, prop)
                n = propexp[prop]
                factor = CosmoParticles.factor_to_physical(params.z, n)
            end

            if !isnothing(f)
                if isnothing(factor)
                    factor = f(params)
                else
                    factor *= f(params)
                end
            end

            return $(Symbol("convert_by_factor", excl))(a, factor, u)
        end

        function $(Symbol("convert_to_sim", excl))(
            a,
            prop::Symbol,
            simunits::AbstractDict,
            params::AbstractSnapParams;
            units::Symbol=:physical,
            propexp=DEFAULT_PROPEXP,
        )
            assert_unit_type(units)
            if units === :sim
                _assert_not_unitful(a)
                return $sim_return
            end

            f, u = get(simunits, prop, (nothing, nothing))

            factor = nothing
            if units === :physical && haskey(propexp, prop)
                n = propexp[prop]
                factor = CosmoParticles.factor_to_comoving(params.z, n)
            end

            if !isnothing(f)
                if isnothing(factor)
                    factor = 1 / f(params)
                else
                    factor /= f(params)
                end
            end

            u = _to_sim_unit(a, u, prop)
            return $(Symbol("convert_by_factor", excl))(a, factor, u)
        end
    end |> eval
end

"""
    CosmoReaderBase.convert_by_factor!(a::AbstractArray, factor, u)

In-place version of [`convert_by_factor`](@ref) for arrays.

# Examples
```jldoctest
julia> a = [1.0, 2.0];

julia> CosmoReaderBase.convert_by_factor!(a, 2, nothing);

julia> a
2-element Vector{Float64}:
 2.0
 4.0
```
"""
convert_by_factor!

"""
    CosmoReaderBase.convert_sim_to!(a, prop::Symbol, simunits::AbstractDict, params::AbstractSnapParams; units=:physical, unitful=false, propexp)

In-place version of [`convert_sim_to`](@ref).

# Examples
```jldoctest
julia> simunits = Dict(:pos => (p -> 1 / p.h0, u"kpc"));

julia> params = CosmoReaderBase.SnapParams(0.5, 1.0);

julia> a = [10.0, 20.0];

julia> CosmoReaderBase.convert_sim_to!(a, :pos, simunits, params; units=:comoving);

julia> a
2-element Vector{Float64}:
 20.0
 40.0
```
"""
convert_sim_to!

"""
    CosmoReaderBase.convert_to_sim!(a, prop::Symbol, simunits::AbstractDict, params::AbstractSnapParams; units=:physical, propexp)

In-place version of [`convert_to_sim`](@ref).

# Examples
```jldoctest
julia> simunits = Dict(:pos => (p -> 1 / p.h0, u"kpc"));

julia> params = CosmoReaderBase.SnapParams(0.5, 1.0);

julia> a = [20.0, 40.0];

julia> CosmoReaderBase.convert_to_sim!(a, :pos, simunits, params; units=:comoving);

julia> a
2-element Vector{Float64}:
 10.0
 20.0
```
"""
convert_to_sim!
