module CosmoReaderBaseTestExt

using CosmoParticles: redshift
using CosmoReaderBase
using CosmoReaderBase:
    AbstractCosmoSimulation,
    AbstractMergerTree,
    AbstractMergerTreeNode,
    _add_prop,
    get_id,
    get_name,
    get_units,
    id_property,
    position_property,
    property_identifiers,
    read_particles_in_cuboid,
    simulation_time_isolated
using Cosmology: Cosmology
using Test: @test, @test_throws, @testset
using Unitful: Quantity, Unitful, unit, ustrip

function CosmoReaderBase.test_interface(
    sim::AbstractCosmoSimulation;
    snapid,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    haloid=nothing,
    subhaloid=nothing,
    haloprops::AbstractVector{Symbol}=Symbol[],
    subhaloprops::AbstractVector{Symbol}=Symbol[],
)
    @testset "CosmoReaderBase interface" begin
        snapshot = get_snapshot(sim, snapid)
        _test_simulation(sim, snapshot)
        _test_snapshot(sim, snapshot)
        _test_particles(
            snapshot,
            _add_prop(_add_prop(typeprops, id_property(snapshot)), position_property(snapshot)),
        )
        isnothing(haloid) || _test_halo(Halo(snapshot, haloid), haloprops, typeprops)
        if !isnothing(subhaloid)
            subhalo = Subhalo(snapshot, subhaloid)
            _test_subhalo(subhalo, subhaloprops)
            has_tree(sim) && _test_tree(sim, subhalo, subhaloprops)
        end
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
            @test all(lowerleft .< upperright)
        end
        @test boxlengths(snapshot; unitful=true) isa AbstractVector{<:Quantity}
    end
end

function _test_snapshot(sim::AbstractCosmoSimulation, snapshot::AbstractSnapshot)
    @testset "Snapshots" begin
        @test get_simulation(snapshot) == sim
        @test get_snapshot(sim, get_snapshotid(snapshot)) == snapshot
        firstsnap, lastsnap = get_first_snapshot(sim), get_last_snapshot(sim)
        @test first(snapshots(sim)) == firstsnap
        @test first(snapshots(sim; rev=true)) == lastsnap
        # the snapshots are in chronological order
        times = [simulation_time(s) for s in snapshots(sim)]
        @test all(diff(times) .> 0)
        @test collect(snapshots(sim; rev=true)) == reverse(collect(snapshots(sim)))
        @test isnothing(prev_snapshot(firstsnap))
        @test isnothing(next_snapshot(lastsnap))
        prev, next = prev_snapshot(snapshot), next_snapshot(snapshot)
        isnothing(prev) || @test next_snapshot(prev) == snapshot
        isnothing(next) || @test prev_snapshot(next) == snapshot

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

function _test_particles(snapshot::AbstractSnapshot, typeprops::AbstractVector)
    @testset "Particles" begin
        @test hasmethod(read_particles, Tuple{typeof(snapshot)})
        @test hasmethod(read_particles, Tuple{typeof(snapshot),Symbol})

        pc = read_particles(snapshot, typeprops)
        @test pc isa AbstractSimulationParticleCollection
        @test get_snapshot(pc) == snapshot
        @test get_units(pc) == (; units=:physical, unitful=false)
        _test_requested_props(pc, typeprops)
        for (units, unitful) in ((:sim, false), (:physical, true), (:comoving, false), (:comoving, true))
            @test get_units(read_particles(snapshot, typeprops; units, unitful)) == (; units, unitful)
        end

        type = first(first(typeprops))
        p = pc[type]
        @test !isempty(p)
        idprop = id_property(snapshot)
        posprop = position_property(snapshot)

        # the positions are converted to the requested units
        pcunitful = read_particles(snapshot, typeprops; unitful=true)
        lengthunit = unit(first(boxlengths(snapshot; unitful=true)))
        @test pcunitful[type][posprop] isa AbstractArray{<:Quantity}
        @test ustrip.(lengthunit, pcunitful[type][posprop]) ≈ p[posprop]
        pccomoving = read_particles(snapshot, typeprops; units=:comoving)
        if is_cosmological(get_simulation(snapshot))
            @test pccomoving[type][posprop] ./ (1 + redshift(snapshot)) ≈ p[posprop]
        end
        ids = p[idprop][begin:min(begin + 2, end)]
        pcids = read_particles(snapshot, typeprops, ids)
        @test issetequal(pcids[type][idprop], ids)
        @test get_units(pcids) == (; units=:physical, unitful=false)
        _test_requested_props(pcids, typeprops)
        # the IDs that select the particles need not be requested
        typeprops_noids = _without_identifiers(snapshot, typeprops, idprop)
        _test_requested_props(read_particles(snapshot, typeprops_noids, ids), typeprops_noids)

        # cuboid around the first particle of the first particle type
        i = firstindex(p[idprop])
        pos = p[posprop][:, i]
        Δ = minimum(boxlengths(snapshot)) / 100
        pccuboid = read_particles_in_cuboid(snapshot, typeprops, pos .- Δ, pos .+ Δ)
        @test p[idprop][i] in pccuboid[type][idprop]
        @test get_units(pccuboid) == (; units=:physical, unitful=false)
        # the corners and the returned positions are in the requested units
        k = findfirst(==(p[idprop][i]), pccomoving[type][idprop])
        poscomoving = pccomoving[type][posprop][:, k]
        Δcomoving = minimum(boxlengths(snapshot; units=:comoving)) / 100
        pccuboid = read_particles_in_cuboid(
            snapshot,
            typeprops,
            poscomoving .- Δcomoving,
            poscomoving .+ Δcomoving;
            units=:comoving,
        )
        @test get_units(pccuboid) == (; units=:comoving, unitful=false)
        _test_position_of(pccuboid[type], idprop, p[idprop][i], posprop, poscomoving, Δcomoving / 1000)
        # in periodic boxes, a cuboid around a periodic image of the particle wraps the positions around its center
        if isperiodic(get_simulation(snapshot))
            image = pos .+ boxlengths(snapshot) .* [1; zeros(length(pos) - 1)]
            pccuboid = read_particles_in_cuboid(snapshot, typeprops, image .- Δ, image .+ Δ)
            _test_position_of(pccuboid[type], idprop, p[idprop][i], posprop, image, Δ / 1000)
        end
        _test_requested_props(pccuboid, typeprops)
        # the positions that select the particles need not be requested
        typeprops_nopos = _without_identifiers(snapshot, typeprops, posprop)
        _test_requested_props(
            read_particles_in_cuboid(snapshot, typeprops_nopos, pos .- Δ, pos .+ Δ),
            typeprops_nopos,
        )
        pccuboid = read_particles_in_cuboid(snapshot, typeprops, pos .- Δ, pos .+ Δ; shift_to_center=true)
        j = findfirst(==(p[idprop][i]), pccuboid[type][idprop])
        @test !isnothing(j)
        isnothing(j) || @test isapprox(pccuboid[type][posprop][:, j], zero(pos); atol=Δ / 1000)
        # the reader wraps and shifts the positions under each requested identifier
        for ident in property_identifiers(snapshot, posprop)
            pccuboid = read_particles_in_cuboid(
                snapshot,
                _add_prop(typeprops, ident),
                pos .- Δ,
                pos .+ Δ;
                shift_to_center=true,
            )
            j = findfirst(==(p[idprop][i]), pccuboid[type][idprop])
            @test !isnothing(j)
            isnothing(j) || @test isapprox(pccuboid[type][ident][:, j], zero(pos); atol=Δ / 1000)
        end
    end
end

# Tests that the particles `p` contain the particle with the ID `id` at the position `pos`.
function _test_position_of(p, idprop, id, posprop, pos, atol)
    j = findfirst(==(id), p[idprop])
    @test !isnothing(j)
    isnothing(j) || @test isapprox(p[posprop][:, j], pos; atol)
end

# Tests that `pc` holds the particle types and properties of `typeprops`; readers may return further ones.
function _test_requested_props(pc, typeprops)
    @test issubset([type for (type, _) in typeprops], keys(pc))
    for (type, props) in typeprops
        haskey(pc, type) && @test issubset(props, keys(pc[type]))
    end
end

_without_identifiers(snapshot, typeprops, prop) =
    [type => setdiff(props, property_identifiers(snapshot, prop)) for (type, props) in typeprops]

_flatten(a::AbstractArray) = vec(a)
_flatten(a) = [a]

function _test_halo(halo::Halo, haloprops, typeprops)
    snapshot = get_snapshot(halo)
    @testset "Halo" begin
        ids = read_particle_ids(halo)
        @test ids isa AbstractVector
        @test !isempty(ids)
        # the callers modify the returned array
        @test read_particle_ids(halo) !== ids
        posprop = position_property(snapshot, Halo)
        @test has_prop(halo, posprop)
        @test length(read_prop(halo, posprop)) == 3
        @test read_prop(Halo(snapshot, get_id(halo)), posprop; unitful=true) isa AbstractVector{<:Quantity}
        # the callers can modify the returned arrays, also the ones of values kept in `halo.props`
        h = Halo(snapshot, get_id(halo))
        for units in (:sim, :physical)
            @test read_prop(h, posprop; units) !== read_prop(h, posprop; units)
        end

        haloprops = union(haloprops, [posprop])
        halos = read_halos(snapshot, haloprops)
        @test halos isa Halos
        @test get_snapshot(halos) == snapshot
        @test get_id(halo) in halos[id_property(snapshot, Halo)]
        halos = read_halos(snapshot, haloprops, [get_id(halo)])
        @test halos[id_property(snapshot, Halo)] == [get_id(halo)]
        @test only(halos) == halo
        for prop in haloprops
            @test has_prop(halo, prop)
            @test _flatten(halos[prop]) ≈ _flatten(read_prop(halo, prop))
        end

        subhalos = get_subhalos(halo)
        @test subhalos isa AbstractVector{<:Subhalo}
        main = get_main_subhalo(halo)
        @test isempty(subhalos) == isnothing(main)
        if !isnothing(main)
            @test main in subhalos
            @test is_main_subhalo(main)
            @test get_halo(main) == halo
        end

        idprop = id_property(snapshot)
        h = read_particles!(Halo(snapshot, get_id(halo)), _add_prop(typeprops, idprop))
        @test get_units(h) == (; units=:physical, unitful=false)
        for p in values(h)
            @test issubset(p[idprop], ids)
        end
        # the halo center lies within the extent of its particles
        particleposprop = position_property(snapshot)
        h = read_particles!(
            Halo(snapshot, get_id(halo)),
            _add_prop(typeprops, particleposprop);
            shift_to_center=true,
        )
        positions = reduce(hcat, (p[particleposprop] for p in values(h) if !isempty(p)))
        @test all(minimum(positions; dims=2) .≤ 0 .≤ maximum(positions; dims=2))
    end
end

function _test_subhalo(subhalo::Subhalo, subhaloprops)
    snapshot = get_snapshot(subhalo)
    @testset "Subhalo" begin
        @test !isempty(read_particle_ids(subhalo))
        @test read_particle_ids(subhalo) !== read_particle_ids(subhalo)
        posprop = position_property(snapshot, Subhalo)
        @test has_prop(subhalo, posprop)
        @test length(read_prop(subhalo, posprop)) == 3

        subhaloprops = union(subhaloprops, [posprop])
        subhalos = read_subhalos(snapshot, subhaloprops, [get_id(subhalo)])
        @test subhalos isa Subhalos
        @test subhalos[id_property(snapshot, Subhalo)] == [get_id(subhalo)]
        @test only(subhalos) == subhalo
        for prop in subhaloprops
            @test has_prop(subhalo, prop)
            @test _flatten(subhalos[prop]) ≈ _flatten(read_prop(subhalo, prop))
        end

        halo = get_halo(subhalo)
        @test halo isa Halo
        @test subhalo in get_subhalos(halo)
        @test get_parent_subhalo(subhalo) isa Union{Nothing,Subhalo}
    end
end

function _test_tree(sim::AbstractCosmoSimulation, subhalo::Subhalo, subhaloprops)
    @testset "Merger tree" begin
        tree = get_tree(sim)
        @test tree isa AbstractMergerTree
        @test get_simulation(tree) == sim
        node = get_tree_node(tree, subhalo)
        @test node isa AbstractMergerTreeNode
        @test get_subhalo(node) == subhalo
        @test get_snapshot(node) == get_snapshot(subhalo)
        @test get_tree(node) == tree

        progenitor = first_progenitor(node)
        isnothing(progenitor) || @test descendant(progenitor) == node
        desc = descendant(node)
        isnothing(desc) || @test node in direct_progenitors(desc)
        sibling = next_progenitor_sibling(node)
        isnothing(sibling) || @test descendant(sibling) == desc
        @test has_prop(node, position_property(get_snapshot(subhalo), Subhalo)) isa Bool
        # the properties of the node are those of the subhalo
        for prop in union(subhaloprops, [position_property(get_snapshot(subhalo), Subhalo)])
            has_prop(node, prop) || continue
            @test _flatten(read_prop(node, prop)) ≈ _flatten(read_prop(subhalo, prop))
            @test _flatten(read_prop(node, prop; unitful=true)) ≈
                  _flatten(read_prop(subhalo, prop; unitful=true))
        end
    end
end

end
