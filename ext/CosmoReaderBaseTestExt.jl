module CosmoReaderBaseTestExt

using CosmoParticles: particle_number, redshift
using CosmoReaderBase
using CosmoReaderBase:
    AbstractCosmoSimulation,
    AbstractHalo,
    AbstractMergerTree,
    AbstractSimulationMergerTreeNode,
    _add_prop,
    get_id,
    get_name,
    get_units,
    id_property,
    position_property,
    property_identifiers,
    read_halo_particles,
    read_particles_in_cuboid,
    reads_halo_particles,
    simulation_time_isolated,
    velocity_property
using Cosmology: Cosmology
using MergerTreeInterface: MergerTreeInterface
using Test: @test, @test_skip, @test_throws, @testset
using Unitful: Quantity, Unitful, dimension, unit, ustrip

function CosmoReaderBase.test_interface(
    sim::AbstractCosmoSimulation;
    snapshotid,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    haloid=nothing,
    subhaloid=nothing,
    haloprops::AbstractVector{Symbol}=Symbol[],
    subhaloprops::AbstractVector{Symbol}=Symbol[],
    nodeprops::AbstractVector{Symbol}=Symbol[],
    fof::Bool=false,
    cuboid_kwargs::NamedTuple=(;),
)
    @testset "CosmoReaderBase interface" begin
        snapshot = get_snapshot(sim, snapshotid)
        _test_simulation(sim, snapshot)
        _test_snapshot(sim, snapshot)
        typeprops_idpos = _add_prop(_add_prop(typeprops, id_property(snapshot)), position_property(snapshot))
        if sim isa CosmoSimulation
            _test_property_tables(snapshot, typeprops_idpos)
        else
            _skip("Particle types and properties", "the simulation is not a CosmoSimulation")
        end
        _test_particles(snapshot, typeprops_idpos, cuboid_kwargs)
        if isnothing(haloid)
            _skip("Halo", "no haloid given")
        else
            _test_halo(Halo(snapshot, haloid), haloprops, typeprops)
        end
        if isnothing(subhaloid)
            _skip("Subhalo", "no subhaloid given")
            _skip("Merger tree", "no subhaloid given")
        else
            subhalo = Subhalo(snapshot, subhaloid)
            _test_subhalo(subhalo, subhaloprops, typeprops)
            if has_tree(sim)
                _test_tree(sim, subhalo, nodeprops, fof)
            else
                _skip("Merger tree", "the simulation has no merger tree")
            end
        end
    end
end

# Records the part `name` of the interface as skipped, which the test summary counts as broken.
function _skip(name, reason)
    @testset "$name (not tested: $reason)" begin
        @test_skip name
    end
end

function _test_simulation(sim::AbstractCosmoSimulation, snapshot::AbstractSnapshot)
    @testset "Simulation" begin
        @test get_name(sim) isa AbstractString
        @test is_cosmological(sim) isa Bool
        @test isperiodic(sim) isa Bool
        @test has_tree(sim) isa Bool
        has_tree(sim) || @test_throws ArgumentError get_tree(sim)
        is_cosmological(sim) && @test cosmology(sim) isa Cosmology.AbstractCosmology
        for units in (:sim, :comoving)
            lowerleft, upperright = boxcorners(sim; units)
            @testset "boxcorners with units=$(repr(units))" begin
                for d in eachindex(lowerleft, upperright)
                    @test lowerleft[d] < upperright[d]
                end
            end
        end
        if !is_cosmological(sim)
            @testset "Physical box units of a non-cosmological simulation" begin
                @test boxcorners(sim; units=:physical) == boxcorners(sim; units=:comoving)
                @test boxlengths(sim; units=:physical) == boxlengths(sim; units=:comoving)
            end
        end
        @test boxlengths(snapshot; unitful=true) isa AbstractVector{<:Quantity}
    end
end

function _test_snapshot(sim::AbstractCosmoSimulation, snapshot::AbstractSnapshot)
    @testset "Snapshots" begin
        @testset "Series of snapshots" begin
            @test get_simulation(snapshot) == sim
            @test get_snapshot(sim, get_snapshotid(snapshot)) == snapshot
            firstsnap, lastsnap = get_first_snapshot(sim), get_last_snapshot(sim)
            @test first(snapshots(sim)) == firstsnap
            @test first(snapshots(sim; rev=true)) == lastsnap
            @test nsnapshots(sim) == length(collect(snapshots(sim)))
            # the snapshots are in chronological order
            times = [simulation_time(s) for s in snapshots(sim)]
            @test issorted(times)
            @test allunique(times)
            @test collect(snapshots(sim; rev=true)) == reverse(collect(snapshots(sim)))
            @test isnothing(prev_snapshot(firstsnap))
            @test isnothing(next_snapshot(lastsnap))
            prev, next = prev_snapshot(snapshot), next_snapshot(snapshot)
            isnothing(prev) || @test next_snapshot(prev) == snapshot
            isnothing(next) || @test prev_snapshot(next) == snapshot
        end

        @testset "Time" begin
            if is_cosmological(sim)
                @test redshift(snapshot) isa Real
                @test get_nearest_snapshot(sim, redshift(snapshot)) == snapshot
            else
                @test simulation_time_isolated(snapshot) isa Real
                @test simulation_time_isolated(snapshot; unitful=true) isa Unitful.Time
                @test simulation_time_isolated(snapshot; units=:sim) isa Real
            end
            @test get_nearest_snapshot(sim; time=simulation_time(snapshot)) == snapshot
        end
    end
end

# `particle_types` and `particle_properties` of the configuration include the requested particle types and properties.
function _test_property_tables(snapshot::AbstractSnapshot, typeprops::AbstractVector)
    @testset "Particle types and properties" begin
        types = particle_types(snapshot)
        @test types isa AbstractVector{Symbol}
        @test all(type in types for (type, _) in typeprops)

        table = particle_properties(snapshot)
        columns = (:prop, :unit, :identifiers, :rownames, :available)
        @test all(row -> issubset(columns, propertynames(row)), table)
        identifiers = Set(identifier for row in table for identifier in row.identifiers)
        @test all(prop in identifiers for (_, props) in typeprops for prop in props)
    end
end

function _test_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector, cuboid_kwargs)
    @testset "Particles" begin
        @test hasmethod(read_particles, Tuple{typeof(snapshot)})
        @test hasmethod(read_particles, Tuple{typeof(snapshot),Symbol})

        pc = read_particles(snapshot, typeprops)
        @test pc isa AbstractSimulationParticleCollection
        @test get_snapshot(pc) == snapshot
        @test get_units(pc) == (; units=:physical, unitful=false)
        _test_requested_props(pc, typeprops)

        type = first(first(typeprops))
        p = pc[type]
        @test !isempty(p)
        idprop = id_property(snapshot)
        posprop = position_property(snapshot)

        @testset "Units" begin
            for (units, unitful) in ((:sim, false), (:physical, true), (:comoving, false), (:comoving, true))
                @test get_units(read_particles(snapshot, typeprops; units, unitful)) == (; units, unitful)
            end
            # the positions are converted to the requested units
            pcunitful = read_particles(snapshot, typeprops; unitful=true)
            lengthunit = unit(first(boxlengths(snapshot; unitful=true)))
            @test pcunitful[type][posprop] isa AbstractArray{<:Quantity}
            @test ustrip.(lengthunit, pcunitful[type][posprop]) ≈ p[posprop]
            if is_cosmological(get_simulation(snapshot))
                pccomoving = read_particles(snapshot, typeprops; units=:comoving)
                @test pccomoving[type][posprop] ./ (1 + redshift(snapshot)) ≈ p[posprop]
            end
        end

        @testset "Particles by ID" begin
            ids = p[idprop][begin:min(begin + 2, end)]
            pcids = read_particles(snapshot, typeprops, ids)
            @test issetequal(pcids[type][idprop], ids)
            @test get_units(pcids) == (; units=:physical, unitful=false)
            _test_requested_props(pcids, typeprops)
            # the positions belong to the particles with the IDs
            for (j, id) in pairs(pcids[type][idprop])
                k = findfirst(==(id), p[idprop])
                isnothing(k) || @test pcids[type][posprop][:, j] ≈ p[posprop][:, k]
            end
            # the IDs that select the particles need not be requested
            typeprops_noids = _without_identifiers(snapshot, typeprops, idprop)
            pcnoids = read_particles(snapshot, typeprops_noids, ids)
            _test_requested_props(pcnoids, typeprops_noids)
            @test particle_number(pcnoids[type]) == length(ids)
        end

        @testset "Particles by ID in other units" begin
            # the IDs, positions, and velocities equal those of the read of all particles in the same units
            ids = p[idprop][begin:min(begin + 2, end)]
            velprop = velocity_property(snapshot)
            tp = [type => [idprop, posprop, velprop]]
            for (units, unitful) in ((:comoving, false), (:physical, true))
                pcall = read_particles(snapshot, tp; units, unitful)[type]
                pcu = read_particles(snapshot, tp, ids; units, unitful)
                @test get_units(pcu) == (; units, unitful)
                pu = pcu[type]
                @test issetequal(pu[idprop], ids)
                for (j, id) in pairs(pu[idprop])
                    k = findfirst(==(id), pcall[idprop])
                    isnothing(k) && continue
                    @test pu[posprop][:, j] ≈ pcall[posprop][:, k]
                    @test pu[velprop][:, j] ≈ pcall[velprop][:, k]
                end
                if unitful
                    @test !(eltype(pu[idprop]) <: Quantity)
                    @test dimension(eltype(pu[posprop])) == Unitful.𝐋
                    @test dimension(eltype(pu[velprop])) == Unitful.𝐋 / Unitful.𝐓
                end
            end
        end

        @testset "Velocity property" begin
            velprop = velocity_property(snapshot)
            @test haskey(read_particles(snapshot, [type => [velprop]])[type], velprop)
        end

        # cuboids around the first particle of the first particle type
        i = firstindex(p[idprop])
        id = p[idprop][i]
        pos = p[posprop][:, i]
        Δ = minimum(boxlengths(snapshot)) / 100

        @testset "Particles in a cuboid" begin
            pccuboid = read_particles_in_cuboid(snapshot, typeprops, pos .- Δ, pos .+ Δ; cuboid_kwargs...)
            @test id in pccuboid[type][idprop]
            @test get_units(pccuboid) == (; units=:physical, unitful=false)
            _test_requested_props(pccuboid, typeprops)
            # the positions that select the particles need not be requested
            typeprops_nopos = _without_identifiers(snapshot, typeprops, posprop)
            _test_requested_props(
                read_particles_in_cuboid(snapshot, typeprops_nopos, pos .- Δ, pos .+ Δ; cuboid_kwargs...),
                typeprops_nopos,
            )
        end

        @testset "Cuboid in comoving units" begin
            # the corners and the returned positions are in the requested units
            pccomoving = read_particles(snapshot, typeprops; units=:comoving)
            k = findfirst(==(id), pccomoving[type][idprop])
            poscomoving = pccomoving[type][posprop][:, k]
            Δcomoving = minimum(boxlengths(snapshot; units=:comoving)) / 100
            pccuboid = read_particles_in_cuboid(
                snapshot,
                typeprops,
                poscomoving .- Δcomoving,
                poscomoving .+ Δcomoving;
                units=:comoving,
                cuboid_kwargs...,
            )
            @test get_units(pccuboid) == (; units=:comoving, unitful=false)
            _test_position_of(pccuboid[type], idprop, id, posprop, poscomoving, Δcomoving / 1000)
        end

        @testset "Cuboid with unitful corners" begin
            lengthunit = unit(first(boxlengths(snapshot; unitful=true)))
            pccuboid = read_particles_in_cuboid(
                snapshot,
                typeprops,
                (pos .- Δ) .* lengthunit,
                (pos .+ Δ) .* lengthunit;
                unitful=true,
                cuboid_kwargs...,
            )
            @test get_units(pccuboid) == (; units=:physical, unitful=true)
            _test_position_of(pccuboid[type], idprop, id, posprop, pos .* lengthunit, Δ / 1000 * lengthunit)
        end

        # in periodic boxes, a cuboid around a periodic image of the particle wraps the positions around its center
        if isperiodic(get_simulation(snapshot))
            @testset "Cuboid across the box border" begin
                image = pos .+ boxlengths(snapshot) .* [1; zeros(length(pos) - 1)]
                pccuboid =
                    read_particles_in_cuboid(snapshot, typeprops, image .- Δ, image .+ Δ; cuboid_kwargs...)
                _test_position_of(pccuboid[type], idprop, id, posprop, image, Δ / 1000)
                _test_requested_props(pccuboid, typeprops)
            end
        end

        @testset "Cuboid shifted to its center" begin
            # the reader wraps and shifts the positions under each requested identifier
            for ident in union([posprop], property_identifiers(snapshot, posprop))
                pccuboid = read_particles_in_cuboid(
                    snapshot,
                    _add_prop(typeprops, ident),
                    pos .- Δ,
                    pos .+ Δ;
                    shift_to_center=true,
                    cuboid_kwargs...,
                )
                _test_position_of(pccuboid[type], idprop, id, ident, zero(pos), Δ / 1000)
            end
        end
    end
end

# Tests that the particles `p` contain the particle with the ID `id` at the position `pos` of the property `posprop`.
function _test_position_of(p, idprop, id, posprop, pos, atol)
    @testset "particle $(repr(id)) under $(repr(posprop))" begin
        @test id in p[idprop]
        j = findfirst(==(id), p[idprop])
        isnothing(j) || @test isapprox(p[posprop][:, j], pos; atol)
    end
end

# Tests that `pc` holds the particle types and properties of `typeprops`; readers may return further ones.
# Readers return exactly the requested particle types and at least the requested properties.
function _test_requested_props(pc, typeprops)
    @test issetequal(keys(pc), [type for (type, _) in typeprops])
    for (type, props) in typeprops
        haskey(pc, type) && @test issubset(props, keys(pc[type]))
    end
end

_without_identifiers(snapshot, typeprops, prop) =
    [type => setdiff(props, property_identifiers(snapshot, prop)) for (type, props) in typeprops]

_flatten(a::AbstractArray) = vec(a)
_flatten(a) = [a]

_column(a::AbstractVector, k) = a[k]
_column(a::AbstractMatrix, k) = a[:, k]

# Tests that the halo or subhalo `h` has the properties `props` with the values in `hs`, the result of `read_halos`
# or `read_subhalos`, in which `h` has the ID property `idprop`.
function _test_halo_props(h, hs, props, idprop)
    k = findfirst(==(get_id(h)), hs[idprop])
    @test !isnothing(k)
    isnothing(k) && return nothing
    for prop in props
        @testset "property $(repr(prop))" begin
            @test has_prop(h, prop)
            @test _flatten(_column(hs[prop], k)) ≈ _flatten(read_prop(h, prop))
        end
    end
end

# Tests the position property `posprop` of the halo or subhalo `h`.
function _test_halo_position(h::AbstractHalo, posprop)
    @testset "Position" begin
        H = h isa Halo ? Halo : Subhalo
        snapshot = get_snapshot(h)
        @test has_prop(h, posprop)
        @test length(read_prop(h, posprop)) == 3
        @test read_prop(H(snapshot, get_id(h)), posprop; unitful=true) isa AbstractVector{<:Quantity}
        # the position is converted to the requested units
        physical = read_prop(H(snapshot, get_id(h)), posprop)
        lengthunit = unit(first(boxlengths(snapshot; unitful=true)))
        @test ustrip.(lengthunit, read_prop(H(snapshot, get_id(h)), posprop; unitful=true)) ≈ physical
        if is_cosmological(get_simulation(snapshot))
            @test read_prop(H(snapshot, get_id(h)), posprop; units=:comoving) ./ (1 + redshift(snapshot)) ≈
                  physical
        end
        # the callers can modify the returned arrays, also the ones of values kept in `h.props`
        hnew = H(snapshot, get_id(h))
        for units in (:sim, :physical)
            @test read_prop(hnew, posprop; units) !== read_prop(hnew, posprop; units)
        end
    end
end

function _test_halo(halo::Halo, haloprops, typeprops)
    snapshot = get_snapshot(halo)
    posprop = position_property(snapshot, Halo)
    @testset "Halo" begin
        @testset "Particle IDs" begin
            ids = read_particle_ids(halo)
            @test ids isa AbstractVector
            @test !isempty(ids)
            # the callers modify the returned array
            @test read_particle_ids(halo) !== ids
        end

        _test_halo_position(halo, posprop)

        @testset "read_halos" begin
            props = union(haloprops, [posprop])
            idprop = id_property(snapshot, Halo)
            halos = read_halos(snapshot, props)
            @test halos isa Halos
            @test get_snapshot(halos) == snapshot
            _test_halo_props(halo, halos, props, idprop)
            # the halos with the requested IDs are returned in the order of the IDs
            allids = halos[idprop]
            if length(allids) ≥ 2
                ids = [last(allids), first(allids)]
                @test read_halos(snapshot, [idprop], ids)[idprop] == ids
            end
            # the positions are read in the requested units, and the IDs are unitless
            for (units, unitful) in ((:comoving, false), (:physical, true))
                hu = read_halos(snapshot, [posprop], [get_id(halo)]; units, unitful)
                @test hu[idprop] == [get_id(halo)]
                @test _flatten(hu[posprop]) ≈ _flatten(read_prop(halo, posprop; units, unitful))
            end
            halos = read_halos(snapshot, props, [get_id(halo)])
            @test halos[idprop] == [get_id(halo)]
            @test only(halos) == halo
            _test_halo_props(halo, halos, props, idprop)
        end

        @testset "Subhalos" begin
            subhalos = get_subhalos(halo)
            @test subhalos isa AbstractVector{<:Subhalo}
            main = get_main_subhalo(halo)
            @test isempty(subhalos) == isnothing(main)
            if !isnothing(main)
                @test main in subhalos
                @test is_main_subhalo(main)
                @test get_halo(main) == halo
            end
        end

        _test_halo_particles(halo, typeprops)

        @testset "Particles of the halo" begin
            ids = read_particle_ids(halo)
            idprop = id_property(snapshot)
            # the default identifiers replace those requested in `typeprops`
            h = read_particles!(
                Halo(snapshot, get_id(halo)),
                _add_prop(_without_identifiers(snapshot, typeprops, idprop), idprop),
            )
            @test get_units(h) == (; units=:physical, unitful=false)
            for (type, _) in typeprops
                @testset "particle type $(repr(type))" begin
                    @test issubset(h[type][idprop], ids)
                end
            end
            # the halo center lies within the extent of its particles of the requested types
            particleposprop = position_property(snapshot)
            h = read_particles!(
                Halo(snapshot, get_id(halo)),
                _add_prop(_without_identifiers(snapshot, typeprops, particleposprop), particleposprop);
                shift_to_center=true,
            )
            positions = reduce(hcat, (h[type][particleposprop] for (type, _) in typeprops))
            lower, upper = vec(minimum(positions; dims=2)), vec(maximum(positions; dims=2))
            for d in eachindex(lower, upper)
                @test lower[d] ≤ 0 ≤ upper[d]
            end
        end
    end
end

# Tests that `read_halo_particles` returns the particles of the halo or subhalo `h` with the IDs in the snapshot.
function _test_halo_particles(h::AbstractHalo, typeprops)
    snapshot = get_snapshot(h)
    reads_halo_particles(snapshot) || return nothing
    @testset "read_halo_particles" begin
        idprop = id_property(snapshot)
        tp = _add_prop(_without_identifiers(snapshot, typeprops, idprop), idprop)
        for (units, unitful) in ((:sim, false), (:physical, true))
            pc = read_halo_particles(h, tp; units, unitful)
            @test get_units(pc) == (; units, unitful)
            _test_requested_props(pc, tp)
            pcids = read_particles(snapshot, tp, read_particle_ids(h); units, unitful)
            for (type, _) in typeprops
                @test sort(pc[type][idprop]) == sort(pcids[type][idprop])
            end
        end
    end
end

function _test_subhalo(subhalo::Subhalo, subhaloprops, typeprops)
    snapshot = get_snapshot(subhalo)
    posprop = position_property(snapshot, Subhalo)
    @testset "Subhalo" begin
        @testset "Particle IDs" begin
            @test !isempty(read_particle_ids(subhalo))
            @test read_particle_ids(subhalo) !== read_particle_ids(subhalo)
        end

        _test_halo_position(subhalo, posprop)

        @testset "read_subhalos" begin
            props = union(subhaloprops, [posprop])
            idprop = id_property(snapshot, Subhalo)
            subhalos = read_subhalos(snapshot, props)
            @test subhalos isa Subhalos
            @test get_snapshot(subhalos) == snapshot
            _test_halo_props(subhalo, subhalos, props, idprop)
            # the subhalos with the requested IDs are returned in the order of the IDs
            allids = subhalos[idprop]
            if length(allids) ≥ 2
                ids = [last(allids), first(allids)]
                @test read_subhalos(snapshot, [idprop], ids)[idprop] == ids
            end
            # the positions are read in the requested units, and the IDs are unitless
            for (units, unitful) in ((:comoving, false), (:physical, true))
                hu = read_subhalos(snapshot, [posprop], [get_id(subhalo)]; units, unitful)
                @test hu[idprop] == [get_id(subhalo)]
                @test _flatten(hu[posprop]) ≈ _flatten(read_prop(subhalo, posprop; units, unitful))
            end
            subhalos = read_subhalos(snapshot, props, [get_id(subhalo)])
            @test subhalos[idprop] == [get_id(subhalo)]
            @test only(subhalos) == subhalo
            _test_halo_props(subhalo, subhalos, props, idprop)
        end

        _test_halo_particles(subhalo, typeprops)

        @testset "Halo" begin
            halo = get_halo(subhalo)
            @test halo isa Halo
            @test subhalo in get_subhalos(halo)
            @test get_parent_subhalo(subhalo) isa Union{Nothing,Subhalo}
        end
    end
end

function _test_tree(sim::AbstractCosmoSimulation, subhalo::Subhalo, nodeprops, fof)
    @testset "Merger tree" begin
        tree = get_tree(sim)
        @test tree isa AbstractMergerTree
        @test get_simulation(tree) == sim
        node = get_tree_node(tree, subhalo)
        @test node isa AbstractSimulationMergerTreeNode
        @test get_subhalo(node) == subhalo
        @test get_snapshot(node) == get_snapshot(subhalo)
        @test get_tree(node) == tree

        @testset "Relations" begin
            MergerTreeInterface.test_interface(_related_nodes(node); fof, maxsteps=_MAXSTEPS)
        end

        @testset "Properties" begin
            # the names and values of the node properties can differ from those of the subhalo
            for prop in nodeprops
                @testset "property $(repr(prop))" begin
                    @test has_prop(node, prop)
                    @test read_prop(node, prop) isa Union{Number,AbstractArray}
                    @test read_prop(node, prop; unitful=true) isa Union{Number,AbstractArray}
                end
            end
        end

        @testset "Identification of the subhalo" begin
            @test get_snapshotid(node) == get_snapshotid(get_snapshot(node))
            # snapshot IDs increase with time
            prog, desc = first_progenitor(node), descendant(node)
            isnothing(prog) || @test get_snapshotid(prog) < get_snapshotid(node)
            isnothing(desc) || @test get_snapshotid(desc) > get_snapshotid(node)
            identifiers = CosmoReaderBase.get_tree_subhalo_identifiers(node)
            @test keys(identifiers) == CosmoReaderBase.tree_subhalo_identifier_columns(tree)
            @test CosmoReaderBase.get_tree_subhalo_identifiers(tree, subhalo) == identifiers
            @test get_subhalo(tree, get_snapshot(node), identifiers) == subhalo
        end

        @testset "Conversion by merger tree and snapshot ID" begin
            for prop in nodeprops, (units, unitful) in _UNITS
                @testset "property $(repr(prop)) with units=$(repr(units)), unitful=$unitful" begin
                    val = CosmoReaderBase.convert_halonode_prop(
                        CosmoReaderBase.read_prop_simunits(node, prop),
                        prop,
                        tree,
                        get_snapshotid(node);
                        units,
                        unitful,
                    )
                    @test _approx(val, read_prop(node, prop; units, unitful))
                end
            end
        end

        @testset "Column tree" begin
            # the nodes in the tree are only read if the nodes connected to the node are finitely many
            finite = _finite_tree(node, _MAXSTEPS)
            @test finite
            if finite
                relations = fof ? _RELATIONS_FOF : _RELATIONS
                columns = read_tree(tree, subhalo, nodeprops; ids=true, relations=map(nameof, relations))
                @test columns isa CosmoReaderBase.SimulationColumnTree
                treenodes = collect(typeof(node), nodes_in_tree(node))
                @test length(columns) == length(treenodes)
                cnode = get_tree_node(columns, subhalo)
                @test get_subhalo(cnode) == subhalo
                @test get_snapshot(cnode) == get_snapshot(subhalo)
                @testset "Relations" begin
                    # the nodes and their related nodes, by their snapshot IDs and the values that identify their
                    # subhalos, are those of the merger tree
                    related(nodes) = Dict(_node_key(n) => _related_keys(n, relations) for n in nodes)
                    @test related(columns) == related(treenodes)
                    MergerTreeInterface.test_interface(_related_nodes(cnode); fof, maxsteps=_MAXSTEPS)
                end
                for prop in nodeprops, (units, unitful) in _UNITS
                    @testset "property $(repr(prop)) with units=$(repr(units)), unitful=$unitful" begin
                        @test _approx(
                            read_prop(cnode, prop; units, unitful),
                            read_prop(node, prop; units, unitful),
                        )
                        # the values of several nodes are those of the nodes, of at most 100 nodes to keep the tests
                        # fast
                        somenodes = treenodes[1:min(end, 100)]
                        vals = read_prop(somenodes, prop; units, unitful)
                        @test _approx(
                            _values_by_node(vals),
                            [read_prop(n, prop; units, unitful) for n in somenodes],
                        )
                    end
                end
            end
        end
    end
end

# Whether the values are approximately equal, element by element for arrays, also arrays of arrays of quantities.
_approx(a::AbstractArray, b::AbstractArray) = size(a) == size(b) && all(map(_approx, a, b))
_approx(a, b) = isapprox(a, b)

# Whether the nodes connected to `node` through descendants and progenitors are finitely many: the chains of
# descendants and of progenitor siblings end within `maxsteps` steps, and no node is reached twice.
function _finite_tree(node, maxsteps)
    descs = collect(Iterators.take(descendants_and_self(node), maxsteps + 1))
    length(descs) > maxsteps && return false
    visited = Set{typeof(node)}()
    stack = [last(descs)]
    while !isempty(stack)
        n = pop!(stack)
        n in visited && return false
        push!(visited, n)
        progs = collect(Iterators.take(direct_progenitors(n), maxsteps + 1))
        length(progs) > maxsteps && return false
        append!(stack, progs)
    end
    return true
end

# The values of several nodes as one value per node, from the vector or the matrix with one column per node.
_values_by_node(vals::AbstractVector) = vals
_values_by_node(vals::AbstractMatrix) = collect(eachcol(vals))

# The relations of the merger tree that read_tree reads, without and with the friends-of-friends groups.
const _RELATIONS = (first_progenitor, descendant, next_progenitor_sibling)
const _RELATIONS_FOF = (_RELATIONS..., first_halo_in_fof, next_halo_in_fof)

# The snapshot ID and the values that identify the subhalo of a node, which identify the node across merger trees.
_node_key(::Nothing) = nothing
_node_key(node) = (get_snapshotid(node), CosmoReaderBase.get_tree_subhalo_identifiers(node))

# The keys of the nodes related to a node of a simulation's merger tree by the functions `relations`.
_related_keys(node::AbstractSimulationMergerTreeNode, relations) = map(f -> _node_key(f(node)), relations)

# The units in which the properties of merger tree nodes are compared.
const _UNITS = ((:sim, false), (:physical, false), (:comoving, true))

# The maximum number of steps along a chain of related nodes, beyond which the chain counts as not ending.
const _MAXSTEPS = 10^6

# The nodes of the main branch of `node` within `_NEARBY` steps of it and up to `_NEARBY` direct progenitors of each,
# whose number is independent of the size of the merger tree. MergerTreeInterface.test_interface follows the chains
# of these nodes up to `_MAXSTEPS` steps and reports chains that do not end.
function _related_nodes(node::AbstractSimulationMergerTreeNode)
    progenitors = collect(Iterators.take(first_progenitors(node), _NEARBY))
    branch = [reverse!(progenitors); node; collect(Iterators.take(descendants(node), _NEARBY))]
    return unique!(
        [branch; [prog for n in branch for prog in Iterators.take(direct_progenitors(n), _NEARBY)]],
    )
end

const _NEARBY = 5

end
