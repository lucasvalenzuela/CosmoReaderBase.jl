"""
    CosmoReaderBase.ConfigManager

Configuration objects for the property names, units and particle types found in simulation files:
[`PropertyConfig`](@ref) and [`ParticleTypeConfig`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = add_property!(PropertyConfig(), "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates)
PropertyConfig: POS

julia> c[:Coordinates]
"POS"
```
"""
module ConfigManager

using Unitful

export PropertyConfig,
    ParticleTypeConfig,
    add_property!,
    add_identifier!,
    add_particle_type!,
    set_units!,
    set_rownames!,
    propertyidentifier,
    propertyidentifiers,
    hasname,
    particleidentifier,
    particleindex,
    particlearray,
    particlearrayview

public properties

"""
    struct PropertyConfig{T}
        props::Dict{T,Symbol}
        identifiers::Dict{Symbol,T}
        units::Dict{Symbol,<:Tuple}
        dist_exponents::Dict{Symbol,Int}
        rownames::Dict{Symbol,NTuple}
        propidentifiers::Dict{T,Vector{Symbol}}
    end

Configuration struct to manage the properties in a simulation file.

It is recommended to create this configuration object with `PropertyConfig()` (where `T` is `String`) and to
add the properties with [`add_property!`](@ref), as shown in the example below.

# Fields
- `props`: `Dict` of the property names saved in the simulation output pointing to the default `Symbol`
  identifier, e.g. `"POS" => :pos`
- `identifiers`: `Dict` of all possible `Symbol` identifiers pointing to the property name in the simulation
  output, e.g. `:pos => "POS"` and `:Coordinates => "POS"`
- `units`: `Dict` of the format `:pos => (f, unit)`, where `f(props)` is the
  factor used to convert simulation units to comoving units (`props` has the fields `h0` and `z`); and `unit`
  is the unitful unit corresponding to the quantity, e.g. `u"kpc"`
- `dist_exponents`: `Dict` of the exponential dependence on distance, e.g. `:pos => 1`, `:vel => 1`,
  or `:rho => -3`. This is necessary for the conversion between comoving and physical quantities.
- `rownames::Dict{Symbol,NTuple}`: `Dict` of the row names of the properties,
  they can be used to create a [`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)
- `propidentifiers`: `Dict` of the property names in the simulation output pointing to all of their identifiers in
  sorted order, e.g. `"POS" => [:Coordinates, :pos]`. It is built from `identifiers` when the configuration is
  created, and kept up to date by the functions that change the configuration, such as [`add_property!`](@ref)
  and `delete!`, so the configuration has to be changed only through these functions.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig(); # or PropertyConfig{String}()

julia> add_property!(c, "POS", (h -> 1 / h.h0, u"kpc"), 1, :pos, :Coordinates, :POS);

julia> add_property!(c, "ID", (nothing, nothing), :id, :ParticleIDs, :ID);

julia> c[:ParticleIDs]
"ID"
```
"""
struct PropertyConfig{T}
    props::Dict{T,Symbol}
    identifiers::Dict{Symbol,T}
    units::Dict{Symbol,<:Tuple}
    dist_exponents::Dict{Symbol,Int}
    rownames::Dict{Symbol,NTuple}
    propidentifiers::Dict{T,Vector{Symbol}}

    function PropertyConfig(
        props::Dict{T,Symbol},
        identifiers::Dict{Symbol,T},
        units::Dict{Symbol,<:Tuple},
        dist_exponents::Dict{Symbol,Int},
        rownames::Dict{Symbol,NTuple},
    ) where {T}
        propidentifiers = Dict{T,Vector{Symbol}}()
        for (identifier, prop) in identifiers
            push!(get!(Vector{Symbol}, propidentifiers, prop), identifier)
        end
        foreach(sort!, values(propidentifiers))
        return new{T}(props, identifiers, units, dist_exponents, rownames, propidentifiers)
    end
end
PropertyConfig{T}() where {T} = PropertyConfig(
    Dict{T,Symbol}(),
    Dict{Symbol,T}(),
    Dict{Symbol,Tuple}(),
    Dict{Symbol,Int}(),
    Dict{Symbol,NTuple}(),
)
PropertyConfig() = PropertyConfig{String}()

"""
    add_property!(config::PropertyConfig, prop, units, [dist_exponent], [rownames], identifiers...)
    add_property!(config::PropertyConfig, prop, f, unit, [dist_exponent], [rownames], identifiers...)

Adds the property `prop` with the given parameters to the configuration and returns `config`.

If `prop` already exists in the configuration, it is replaced including all of its identifiers.

# Arguments
- `config::PropertyConfig{T}`: the configuration object to which to add the property
- `prop::T`: property name saved in the simulation output, e.g. `"POS"`
- `f::Union{Function,Nothing}`: function where `f(props)` is the factor used to convert simulation units to
  comoving units (`props` has the fields `h0` and `z`), or `nothing` if no conversion is necessary
- `unit::Union{Unitful.Units,Nothing}`: unitful unit corresponding to the quantity, e.g. `u"kpc"`, or `nothing`
  for dimensionless quantities
- `units`: `Tuple` of the format `(f, unit)` as an alternative to passing `f` and `unit` individually
- `dist_exponent::Union{Integer,Nothing}`: exponential dependence on distance, e.g. `1` for positional and
  velocity quantities, or `-3` for densities. This is necessary for the conversion between comoving and physical
  quantities.
- `rownames::Union{NTuple{N,Symbol},Nothing}`: row names of the property, for example for metals
- `identifiers::Symbol...`: possible identifiers (at least one is needed) for usage when reading properties,
  e.g. `:pos`, `:Coordinates`, `:positions`, etc.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (h -> 1 / h.h0, u"kpc"), 1, :pos, :Coordinates, :POS);

julia> add_property!(c, "MASS", h -> 1e10 / h.h0, u"Msun", :mass, :Masses, :MASS);

julia> add_property!(c, "ID", (nothing, nothing), :id, :ParticleIDs, :ID);

julia> add_property!(c, "Zs", (nothing, nothing), (:He, :C, :O, :Ej), :zs, :GFM_Metals, :Zs);

julia> c[:GFM_Metals], c.rownames[:GFM_Metals]
("Zs", (:He, :C, :O, :Ej))
```
"""
function add_property!(
    c::PropertyConfig,
    prop,
    units::Tuple,
    dist_exponent::Union{Integer,Nothing},
    rownames::Union{NTuple,Nothing},
    default_identifier::Symbol,
    identifiers::Symbol...,
)
    isnothing(rownames) ||
        isempty(rownames) ||
        eltype(rownames) === Symbol ||
        throw(ArgumentError("row names must be Symbols"))
    _check_units(units)
    _check_identifier_free(c, prop, default_identifier)
    foreach(identifier -> _check_identifier_free(c, prop, identifier), identifiers)

    # an existing property is replaced with all of its identifiers and settings
    haskey(c.props, prop) && delete!(c, prop)

    c.props[prop] = default_identifier
    c.propidentifiers[prop] = sort!(unique!([default_identifier; identifiers...]))
    c.identifiers[default_identifier] = prop
    c.units[default_identifier] = units
    if !isnothing(dist_exponent) && !iszero(dist_exponent)
        c.dist_exponents[default_identifier] = dist_exponent
    end
    if !isnothing(rownames) && !isempty(rownames)
        c.rownames[default_identifier] = rownames
    end

    for identifier in identifiers
        c.identifiers[identifier] = prop
        c.units[identifier] = units
        if !isnothing(dist_exponent) && !iszero(dist_exponent)
            c.dist_exponents[identifier] = dist_exponent
        end
        if !isnothing(rownames) && !isempty(rownames)
            c.rownames[identifier] = rownames
        end
    end

    return c
end

function add_property!(c::PropertyConfig, prop, units::Tuple, identifiers::Symbol...)
    add_property!(c, prop, units, nothing, nothing, identifiers...)
end

function add_property!(c::PropertyConfig, prop, units::Tuple, dist_exponent::Integer, identifiers::Symbol...)
    add_property!(c, prop, units, dist_exponent, nothing, identifiers...)
end

function add_property!(
    c::PropertyConfig,
    prop,
    units::Tuple,
    rownames::NTuple{N,Symbol},
    identifiers::Symbol...,
) where {N}
    add_property!(c, prop, units, nothing, rownames, identifiers...)
end

function add_property!(
    c::PropertyConfig,
    prop,
    func_sim_to_comoving::Union{Function,Nothing},
    unit::Union{Unitful.Units,Nothing},
    identifiers::Symbol...,
)
    add_property!(c, prop, (func_sim_to_comoving, unit), nothing, nothing, identifiers...)
end

function add_property!(
    c::PropertyConfig,
    prop,
    func_sim_to_comoving::Union{Function,Nothing},
    unit::Union{Unitful.Units,Nothing},
    rownames::NTuple{N,Symbol},
    identifiers::Symbol...,
) where {N}
    add_property!(c, prop, (func_sim_to_comoving, unit), nothing, rownames, identifiers...)
end

function add_property!(
    c::PropertyConfig,
    prop,
    func_sim_to_comoving::Union{Function,Nothing},
    unit::Union{Unitful.Units,Nothing},
    dist_exponent::Integer,
    identifiers::Symbol...,
)
    add_property!(c, prop, (func_sim_to_comoving, unit), dist_exponent, nothing, identifiers...)
end

function add_property!(
    c::PropertyConfig,
    prop,
    func_sim_to_comoving::Union{Function,Nothing},
    unit::Union{Unitful.Units,Nothing},
    dist_exponent::Integer,
    rownames::NTuple{N,Symbol},
    identifiers::Symbol...,
) where {N}
    add_property!(c, prop, (func_sim_to_comoving, unit), dist_exponent, rownames, identifiers...)
end

function _undefined_property_message(prop)
    return "the property $(repr(prop)) is not in the configuration, add it first with `add_property!`"
end

_check_property(c::PropertyConfig, prop) =
    haskey(c.props, prop) || throw(ArgumentError(_undefined_property_message(prop)))

# Throws if `units` is not of the form `(f, unit)` used by the unit conversions.
function _check_units(units::Tuple)
    length(units) == 2 &&
        units[1] isa Union{Nothing,Base.Callable} &&
        units[2] isa Union{Nothing,Unitful.Units} &&
        return nothing
    throw(
        ArgumentError(
            "the units have to be a tuple (f, unit) of a function or nothing and a unit or nothing, but are $units",
        ),
    )
end

# Throws if `identifier` belongs to a property other than `prop`.
function _check_identifier_free(c::PropertyConfig, prop, identifier::Symbol)
    owner = get(c.identifiers, identifier, prop)
    isequal(owner, prop) || throw(
        ArgumentError(
            "the identifier $(repr(identifier)) already belongs to the property $(repr(owner)), " *
            "delete that property first with `delete!`",
        ),
    )
    return nothing
end

# Returns the property name for a property name or a Symbol identifier, checking the property names first.
function _property_name(c::PropertyConfig, prop)
    # the stored key, which can differ in type from `prop`, e.g., a `String` for a `SubString`
    key = getkey(c.props, prop, nothing)
    isnothing(key) || return key
    prop isa Symbol && haskey(c.identifiers, prop) && return c.identifiers[prop]
    throw(ArgumentError(_undefined_property_message(prop)))
end

"""
    add_identifier!(config::PropertyConfig, prop, identifier::Symbol)

Adds a further identifier for an already existing property in the configuration and returns `config`.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> add_identifier!(c, "POS", :positions);

julia> c[:positions], c.units[:positions][2], c.dist_exponents[:positions]
("POS", kpc, 1)
```
"""
function add_identifier!(c::PropertyConfig, prop, identifier::Symbol)
    _check_property(c, prop)
    _check_identifier_free(c, prop, identifier)
    default_identifier = c.props[prop]
    propidentifiers = c.propidentifiers[prop]
    if !(identifier in propidentifiers)
        insert!(propidentifiers, searchsortedfirst(propidentifiers, identifier), identifier)
    end
    c.identifiers[identifier] = prop
    c.units[identifier] = c.units[default_identifier]
    for d in (c.dist_exponents, c.rownames)
        if haskey(d, default_identifier)
            d[identifier] = d[default_identifier]
        else
            delete!(d, identifier)
        end
    end
    return c
end


# """
# set_default_identifier!(config::PropertyConfig, prop, identifier::Symbol)
# 
# Sets the default identifier of `prop` in the configuration and returns `config`.
# 
# The default identifier is returned when 
# """
# function set_default_identifier!(c::PropertyConfig, prop, identifier::Symbol)
# c.props[prop] = identifier
# c.identifiers[identifier] = prop
# return c
# end

"""
    set_units!(c::PropertyConfig, prop, units)
    set_units!(c::PropertyConfig, prop, f, unit)

Modifies the units of an existing property `prop` in the configuration.

The property can be passed by its original name or by any of its identifiers.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (h -> 1 / h.h0, u"kpc"), 1, :pos, :Coordinates, :POS);

julia> set_units!(c, "POS", (nothing, u"kpc")); # no little h involved

julia> c.units[:pos]
(nothing, kpc)

julia> set_units!(c, :Coordinates, h -> 1000, u"pc"); # four arguments and a Symbol identifier

julia> c.units[:pos][2]
pc
```

See [`add_property!`](@ref) about creating new properties.
"""
function set_units!(c::PropertyConfig, prop, units::Tuple)
    _check_units(units)
    prop = _property_name(c, prop)

    for identifier in c.propidentifiers[prop]
        c.units[identifier] = units
    end

    return c
end

function set_units!(
    c::PropertyConfig,
    prop,
    func_sim_to_comoving::Union{Function,Nothing},
    unit::Union{Unitful.Units,Nothing},
)
    set_units!(c, prop, (func_sim_to_comoving, unit))
end

"""
    set_rownames!(c::PropertyConfig, prop, rownames)

Modifies the row names of an existing property `prop` in the configuration.

The property can be passed by its original name or by any of its identifiers.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "Zs", (h -> 1e10 / h.h0, u"Msun"), (:H, :He), :Zs, :Metallicities);

julia> set_rownames!(c, "Zs", (:H, :He, :Fe));

julia> c.rownames[:Metallicities]
(:H, :He, :Fe)

julia> set_rownames!(c, "Zs", nothing); # removes the row names

julia> haskey(c.rownames, :Metallicities)
false
```

See [`add_property!`](@ref) about creating new properties.
"""
function set_rownames!(c::PropertyConfig, prop, rownames::Union{Nothing,Tuple{Vararg{Symbol}}})
    prop = _property_name(c, prop)

    for identifier in c.propidentifiers[prop]
        if isnothing(rownames) || isempty(rownames)
            delete!(c.rownames, identifier)
        else
            c.rownames[identifier] = rownames
        end
    end

    return c
end

"""
    Base.delete!(config::PropertyConfig, prop)

Deletes the property with all its identifiers and settings from the configuration and returns `config`. The property
is given by its name `prop` in the simulation output, or by one of its identifiers if `prop` is a `Symbol` that is
not the name of a property. Nothing is deleted if the configuration has no such property.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> delete!(c, :Coordinates);

julia> hasname(c, "POS"), haskey(c, :pos)
(false, false)
```
"""
function Base.delete!(c::PropertyConfig, prop::Symbol)
    if haskey(c.props, prop)
        @invoke delete!(c::PropertyConfig, prop::Any)
    elseif haskey(c.identifiers, prop)
        delete!(c, c.identifiers[prop])
    end

    return c
end

function Base.delete!(c::PropertyConfig, prop)
    haskey(c.props, prop) || return c

    delete!(c.props, prop)
    for identifier in pop!(c.propidentifiers, prop)
        delete!(c.identifiers, identifier)
        delete!(c.units, identifier)
        delete!(c.dist_exponents, identifier)
        delete!(c.rownames, identifier)
    end

    return c
end

"""
    Base.getindex(config::PropertyConfig, identifier::Symbol)

Returns the property corresponding to the identifier.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> c[:Coordinates]
"POS"
```
"""
Base.getindex(c::PropertyConfig, prop::Symbol) = getindex(c.identifiers, prop)

"""
    propertyidentifier(config::PropertyConfig, prop) -> Symbol

Returns the default identifier of the property, given by its name `prop` in the simulation output or by one of its
identifiers.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> propertyidentifier(c, "POS")
:pos

julia> propertyidentifier(c, :Coordinates)
:pos
```
"""
propertyidentifier(c::PropertyConfig, prop) = c.props[_property_name(c, prop)]

"""
    propertyidentifiers(config::PropertyConfig, prop) -> Vector{Symbol}

Returns all identifiers of the property `prop`, given by its name in the simulation output or by one of its
identifiers, in sorted order.

This gives the identifiers for [`CosmoReaderBase.property_identifiers`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> propertyidentifiers(c, :pos)
2-element Vector{Symbol}:
 :Coordinates
 :pos
```
"""
propertyidentifiers(c::PropertyConfig, prop) = _get_identifiers(c, _property_name(c, prop))

"""
    Base.get(config::PropertyConfig, identifier::Symbol, default)

Returns the property corresponding to the identifier, or `default` if the identifier does not exist.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> get(c, :Coordinates, nothing)
"POS"

julia> get(c, :Velocities, nothing) === nothing
true
```
"""
Base.get(c::PropertyConfig, prop::Symbol, default) = get(c.identifiers, prop, default)

"""
    Base.haskey(config::PropertyConfig, identifier::Symbol)

Returns if the identifier exists in the configuration, i.e., if `config[identifier]` returns a property.

For the names of the properties in the simulation output, see [`hasname`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig{Symbol}();

julia> add_property!(c, :POS, (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> haskey(c, :Coordinates), haskey(c, :POS)
(true, false)
```
"""
Base.haskey(c::PropertyConfig, identifier::Symbol) = haskey(c.identifiers, identifier)

"""
    hasname(config::PropertyConfig, prop)

Returns if the property with the name `prop` in the simulation output exists in the configuration.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> hasname(c, "POS"), hasname(c, "VEL")
(true, false)
```
"""
hasname(c::PropertyConfig, prop) = haskey(c.props, prop)

Base.copy(c::PropertyConfig) = PropertyConfig(
    copy(c.props),
    copy(c.identifiers),
    copy(c.units),
    copy(c.dist_exponents),
    copy(c.rownames),
)

"""
    ConfigManager.properties(c::PropertyConfig, available_props=nothing; private=prop -> startswith(string(prop), "_"))

Returns the available properties as a `NamedTuple` vector.

The table has the following column names:
- `prop`: the property name as saved in the simulation output
- `unit`: the unit of the property, or `nothing` if unitless
- `identifiers`: the possible identifiers of the property
- `rownames`: row names of the properties, else `nothing`
- `available`: `true`, `false`, or `missing`, depending on whether the property is actually available for the
  current simulation at hand

# Arguments
- `available_props`: vector of properties that are available from the simulation output, used for the `available`
  column

# Keyword arguments
- `private=prop -> startswith(string(prop), "_")`: function that takes a property name and returns true if it
  should not be output in the table

See also [`CosmoReaderBase.particle_properties`](@ref), [`CosmoReaderBase.halo_properties`](@ref), [`CosmoReaderBase.subhalo_properties`](@ref), which require
the format returned here.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = PropertyConfig();

julia> add_property!(c, "POS", (p -> 1 / p.h0, u"kpc"), 1, :pos, :Coordinates);

julia> table = ConfigManager.properties(c, ["POS", "MASS"]);

julia> first(table).prop, first(table).unit, first(table).available
("POS", kpc, true)

julia> last(table).prop, last(table).available
("MASS", true)
```
"""
function properties(
    c::PropertyConfig{T},
    available_props=nothing;
    private=prop -> startswith(string(prop), "_"),
) where {T}
    if !isnothing(available_props)
        avail = Set(available_props)
    else
        avail = nothing
    end

    Row = @NamedTuple{
        prop::T,
        unit::Union{Nothing,Unitful.Units},
        identifiers::Vector{Symbol},
        rownames::Union{Nothing,Tuple{Vararg{Symbol}}},
        available::Union{Bool,Missing},
    }
    arr = Row[
        (;
            prop,
            unit=c.units[ident][2],
            identifiers=_get_identifiers(c, prop),
            rownames=get(c.rownames, ident, nothing),
            available=isnothing(avail) ? missing : prop in avail,
        ) for (prop, ident) in pairs(c.props) if !(private(prop))
    ]

    # add properties that are available but not contained in the property config
    if !isnothing(avail)
        additional_props = setdiff(avail, keys(c.props))
        for prop in additional_props
            private(prop) && continue
            push!(arr, (; prop, unit=nothing, identifiers=Symbol[], rownames=nothing, available=true))
        end
    end

    return arr
end

# a copy, so that changing the returned vector does not change the configuration
_get_identifiers(c::PropertyConfig{T}, prop::T) where {T} = copy(c.propidentifiers[prop])


function Base.show(io::IO, mime::MIME"text/plain", c::PropertyConfig)
    printstyled(io, "PropertyConfig: "; bold=true)
    print(io, join(keys(c.props), ", "))
end




"""
    struct ParticleTypeConfig{T}
        props::Dict{T,Symbol}
        identifiers::Dict{Symbol,T}
        indices::Dict{Symbol,Int}
    end

Configuration struct to manage the particle types in a simulation file.

It is recommended to create this configuration object in the following way (where in this example the first
number indicates the particle name, such as the 0-based index in Gadget format 2, and the second number is the
1-based index that Julia is supposed to use when indexing into arrays):
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> add_particle_type!(c, 4, :stars, 5);

julia> c[:stars], particleindex(c, :stars)
(4, 5)
```

# Fields
- `props`: `Dict` of the particle type names saved in the simulation output pointing to the default `Symbol`
  identifier, e.g. `0 => :gas` or `"PartType0" => :gas`
- `identifiers`: `Dict` of the `Symbol` identifiers pointing to the particle type name in the simulation output,
  e.g. `:gas => 0` or `:gas => "PartType0"`
- `indices`: `Dict` of the 1-based indices with which Julia should access arrays, e.g. `:gas => 1`, `:dm => 2`
"""
struct ParticleTypeConfig{T}
    props::Dict{T,Symbol}
    identifiers::Dict{Symbol,T}
    indices::Dict{Symbol,Int}
end

ParticleTypeConfig{T}() where {T} = ParticleTypeConfig(Dict{T,Symbol}(), Dict{Symbol,T}(), Dict{Symbol,Int}())

"""
    add_particle_type!(config::ParticleTypeConfig, prop, identifier, index)

Adds the particle type `prop` with the given identifier and 1-based index to the configuration and returns `config`.
An existing particle type `prop` is replaced, and the identifier must not belong to another particle type.

Example usage:
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> add_particle_type!(c, 4, :stars, 5);

julia> c[:stars], particleindex(c, :stars)
(4, 5)
```

# Arguments
- `config::ParticleTypeConfig{T}`: the configuration object to which to add the particle type
- `prop::T`: particle type name saved in the simulation output, e.g. `0` or `"PartType0"`
- `identifier::Symbol`: `Symbol` identifier of the particle type, e.g. `:gas` or `:dm`
- `index::Int`: 1-based indices with which Julia should access arrays for the particle type, e.g. `1` or `2`
"""
function add_particle_type!(c::ParticleTypeConfig, prop, identifier::Symbol, index::Integer)
    owner = get(c.identifiers, identifier, prop)
    isequal(owner, prop) || throw(
        ArgumentError(
            "the identifier $(repr(identifier)) already belongs to the particle type $(repr(owner)), " *
            "delete that particle type first with `delete!`",
        ),
    )
    index ≥ 1 || throw(ArgumentError("the index of a particle type has to be at least 1, but is $index"))
    for (other, i) in pairs(c.indices)
        i == index &&
            !isequal(c.identifiers[other], prop) &&
            throw(
                ArgumentError(
                    "the index $index already belongs to the particle type $(repr(c.identifiers[other]))",
                ),
            )
    end
    # an existing particle type is replaced with its identifier and index
    @invoke delete!(c::ParticleTypeConfig, prop::Any)

    c.props[prop] = identifier
    c.identifiers[identifier] = prop
    c.indices[identifier] = index

    return c
end

"""
    Base.delete!(config::ParticleTypeConfig, prop)

Deletes the particle type with its identifier and index from the configuration and returns `config`. The particle
type is given by its name `prop` in the simulation output, or by its identifier if `prop` is a `Symbol` that is not
the name of a particle type. Nothing is deleted if the configuration has no such particle type.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> delete!(c, :gas);

julia> haskey(c, :gas), haskey(c, :dm)
(false, true)
```
"""
function Base.delete!(c::ParticleTypeConfig, prop::Symbol)
    if haskey(c.props, prop)
        @invoke delete!(c::ParticleTypeConfig, prop::Any)
    elseif haskey(c.identifiers, prop)
        delete!(c, c.identifiers[prop])
    end

    return c
end

function Base.delete!(c::ParticleTypeConfig, prop)
    haskey(c.props, prop) || return c

    identifier = c.props[prop]

    delete!(c.props, prop)
    delete!(c.identifiers, identifier)
    delete!(c.indices, identifier)

    return c
end

"""
    Base.getindex(config::ParticleTypeConfig, identifier::Symbol)

Returns the property corresponding to the identifier.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> c[:dm]
1
```
"""
Base.getindex(c::ParticleTypeConfig, identifier::Symbol) = getindex(c.identifiers, identifier)

"""
    Base.get(config::ParticleTypeConfig, identifier::Symbol, default)

Returns the property corresponding to the identifier, or `default` if the identifier does not exist.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> get(c, :dm, nothing)
1

julia> get(c, :stars, nothing) === nothing
true
```
"""
Base.get(c::ParticleTypeConfig, identifier::Symbol, default) = get(c.identifiers, identifier, default)

"""
    Base.haskey(config::ParticleTypeConfig, identifier::Symbol)

Returns if the identifier exists in the configuration, i.e., if `config[identifier]` returns a particle type.

For the names of the particle types in the simulation output, see [`hasname`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> haskey(c, :dm), haskey(c, :stars)
(true, false)
```
"""
Base.haskey(c::ParticleTypeConfig, identifier::Symbol) = haskey(c.identifiers, identifier)

"""
    hasname(config::ParticleTypeConfig, prop)

Returns if the particle type with the name `prop` in the simulation output exists in the configuration.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> hasname(c, 0), hasname(c, 1)
(true, false)
```
"""
hasname(c::ParticleTypeConfig, prop) = haskey(c.props, prop)

Base.copy(c::ParticleTypeConfig) = ParticleTypeConfig(copy(c.props), copy(c.identifiers), copy(c.indices))

"""
    particleidentifier(config::ParticleTypeConfig, prop)

Returns the identifier corresponding to the particle type name.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> particleidentifier(c, 1)
:dm
```
"""
particleidentifier(c::ParticleTypeConfig, prop) = getindex(c.props, prop)

"""
    particleindex(config::ParticleTypeConfig, identifier::Symbol)

Returns the 1-based index corresponding to the particle type identifier.

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> particleindex(c, :dm)
2
```
"""
particleindex(c::ParticleTypeConfig, identifier::Symbol) = getindex(c.indices, identifier)

"""
    particlearray(config::ParticleTypeConfig, identifier::Symbol, a::AbstractVector)

Returns the element of `a` at the position given by the config for the particle identifier, counted from the first
element.

This is relevant for the mass table array, which has an entry for each particle type.

See also [`particlearrayview`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> masstab = [0.0, 1.5, 0.0, 0.0, 0.0, 0.0];

julia> particlearray(c, :dm, masstab)
1.5
```
"""
# The index of a particle type counts from the first element, so that arrays of any axes are supported.
_particlerow(c::ParticleTypeConfig, identifier::Symbol, a::AbstractArray) =
    firstindex(a, 1) + particleindex(c, identifier) - 1

particlearray(c::ParticleTypeConfig, identifier::Symbol, a::AbstractVector) =
    a[_particlerow(c, identifier, a)]

"""
    particlearray(config::ParticleTypeConfig, identifier::Symbol, a::AbstractMatrix)

Returns the row of `a` at the position given by the config for the particle identifier, counted from the first row.

This is relevant for the subhalo mass table array, which has a row for each particle type and a column for each
subhalo.

See also [`particlearrayview`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> smst = [0.5 0.2 0.0; 4.0 5.0 6.0; 0.0 0.0 0.0; 0.0 0.0 0.0; 1.0 0.3 0.0; 0.0 0.0 0.0];

julia> particlearray(c, :dm, smst)
3-element Vector{Float64}:
 4.0
 5.0
 6.0
```
"""
particlearray(c::ParticleTypeConfig, identifier::Symbol, a::AbstractMatrix) =
    a[_particlerow(c, identifier, a), :]

"""
    particlearrayview(config::ParticleTypeConfig, identifier::Symbol, a::AbstractMatrix)

Returns a view of the row of `a` at the position given by the config for the particle identifier, counted from the
first row.

This is relevant for the subhalo mass table array, which has a row for each particle type and a column for each
subhalo.

See also [`particlearray`](@ref).

# Examples
```jldoctest
julia> using CosmoReaderBase.ConfigManager

julia> c = ParticleTypeConfig{Int}();

julia> add_particle_type!(c, 0, :gas, 1);

julia> add_particle_type!(c, 1, :dm, 2);

julia> smst = [0.5 0.2 0.0; 4.0 5.0 6.0; 0.0 0.0 0.0; 0.0 0.0 0.0; 1.0 0.3 0.0; 0.0 0.0 0.0];

julia> particlearrayview(c, :dm, smst)
3-element view(::Matrix{Float64}, 2, :) with eltype Float64:
 4.0
 5.0
 6.0
```
"""
particlearrayview(c::ParticleTypeConfig, identifier::Symbol, a::AbstractMatrix) =
    @view a[_particlerow(c, identifier, a), :]


function Base.show(io::IO, mime::MIME"text/plain", c::ParticleTypeConfig)
    printstyled(io, "ParticleTypeConfig: "; bold=true)
    print(io, join(keys(c.identifiers), ", "))
end

end # module
