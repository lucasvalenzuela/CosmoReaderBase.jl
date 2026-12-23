using CosmoReaderBase
using CosmoReaderBase.ConfigManager
using Test
using Aqua
using CosmoParticles
using Cosmology: Cosmology
using ExplicitImports
using JET
using MergerTreeInterface: MergerTreeInterface
using OffsetArrays: OffsetArray, OffsetVector
using StaticArraysCore: SVector
using Unitful
using UnitfulAstro

const CRB = CosmoReaderBase

include("mocksims.jl")
using .MockSims

# test set that collects the results of nested test sets without reporting failures
struct CollectingTestSet <: Test.AbstractTestSet
    description::String
    results::Vector{Any}
end
CollectingTestSet(description; kwargs...) = CollectingTestSet(description, [])
Test.record(ts::CollectingTestSet, result) = (push!(ts.results, result); result)
function Test.finish(ts::CollectingTestSet)
    Test.get_testset_depth() > 0 &&
        Test.get_testset() isa CollectingTestSet &&
        Test.record(Test.get_testset(), ts)
    return ts
end
results(ts::CollectingTestSet) = reduce(vcat, (results(r) for r in ts.results); init=[])
results(result) = [result]
# paths of the test sets below `ts`, such as "Halo/Position", that directly hold failed or erroring tests
function failing_testsets(ts::CollectingTestSet, path=String[])
    names = String[]
    for r in ts.results
        r isa CollectingTestSet && append!(names, failing_testsets(r, [path; r.description]))
        r isa Union{Test.Fail,Test.Error} && push!(names, join(path, "/"))
    end
    return unique!(names)
end

# sorting algorithm that counts how often it is used
struct CountingSort <: Base.Sort.Algorithm
    calls::Base.RefValue{Int}
end
function Base.sort!(v::AbstractVector, lo::Integer, hi::Integer, a::CountingSort, o::Base.Order.Ordering)
    a.calls[] += 1
    sort!(view(v, lo:hi); order=o)
    return v
end

@testset "CosmoReaderBase.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(CosmoReaderBase)
        @test check_no_stale_explicit_imports(CosmoReaderBase) === nothing
        @test check_no_self_qualified_accesses(CosmoReaderBase) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(CosmoReaderBase; target_modules=(CosmoReaderBase,))
            # the package analysis does not include the extensions
            testext = Base.get_extension(CosmoReaderBase, :CosmoReaderBaseTestExt)
            JET.test_package(testext; target_modules=(testext,))
        end
    end

    @testset "Conversion" begin
        s = rand()
        a = rand(3)
        su = s * u"m"
        au = a * u"m"
        f = rand()
        u = u"mm"

        @test CRB.convert_by_factor(s, f, u) == s * f * u
        @test CRB.convert_by_factor(s, nothing, u) == s * u
        @test CRB.convert_by_factor(s, f, nothing) == s * f
        @test CRB.convert_by_factor(s, nothing, nothing) == s

        # integer arrays are converted to floating-point arrays, like integer scalars
        params = CRB.SnapParams(2.0, 1.0)
        simunits = Dict(:pos => (p -> 1 / p.h0, u"kpc"))
        @test CRB.convert_sim_to([1, 3], :pos, simunits, params; units=:comoving) == [0.5, 1.5]
        @test CRB.convert_sim_to([1, 3], :pos, simunits, params; units=:comoving, unitful=true) ==
              [0.5, 1.5]u"kpc"
        @test eltype(CRB.convert_to_sim([1, 3]u"kpc", :pos, simunits, params; units=:comoving)) == Float64
        @test CRB.convert_to_sim([1, 3]u"kpc", :pos, simunits, params; units=:comoving) == [2.0, 6.0]
        @test CRB.convert_sim_to(Float32[1, 3], :pos, simunits, params; units=:comoving) isa Vector{Float32}
        # scalars keep their floating-point type like arrays
        @test CRB.convert_sim_to(1.0f0, :pos, simunits, params; units=:comoving) === 0.5f0
        @test CRB.convert_sim_to(1.0f0, :pos, simunits, params; units=:comoving, unitful=true) === 0.5f0u"kpc"
        @test CRB.convert_to_sim(1.0f0u"Mpc", :pos, simunits, params; units=:comoving) === 2000.0f0
        @test CRB.convert_sim_to(1, :pos, simunits, params; units=:comoving) === 0.5
        # properties without simulation units are returned as they are stored, without units
        @test CRB.convert_sim_to([3.0], :raw, simunits, params; unitful=true) == [3.0]
        @test CRB.convert_sim_to([3.0], :raw, simunits, params; units=:comoving, unitful=true) == [3.0]
        @test CRB.convert_to_sim([3.0], :raw, simunits, params) == [3.0]
        # the center of a sphere is a static array, whose unit is another one if the radius has a different unit
        for sphere in
            (CosmoSphere([1.0, 2.0, 3.0]u"kpc", 0.5u"Mpc"), CosmoSphere([1.0, 2.0, 3.0]u"kpc", 500.0u"kpc"))
            center = sphere.center
            @test CRB.convert_to_sim(center, :pos, simunits, params; units=:comoving) ≈ [2, 4, 6]
            @test center ≈ [1.0, 2.0, 3.0]u"kpc"
        end
        # factors outside the range of Float32 give Float64 arrays, or throw for in-place conversions
        bigunits = Dict(:mass => (p -> 1e45, u"g"))
        a32 = Float32[1, 2]
        @test CRB.convert_sim_to(a32, :mass, bigunits, params; units=:comoving) == [1e45, 2e45]
        @test eltype(CRB.convert_sim_to(a32, :mass, bigunits, params; units=:comoving)) == Float64
        @test CRB.convert_sim_to(a32, :mass, bigunits, params; units=:comoving, unitful=true) ==
              [1e45, 2e45]u"g"
        @test CRB.convert_to_sim(Float32[1e30, 2e30], :mass, bigunits, params; units=:comoving) ≈
              [1e-15, 2e-15] rtol = 1e-6
        @test eltype(
            CRB.convert_to_sim(Float32[1, 2]u"Gpc", :pos, Dict(:pos => (p -> 1.0, u"fm")), params),
        ) == Float64
        msg = "the conversion factor 1.0e45 is outside the range of Float32, so the values cannot be converted in place"
        @test_throws msg CRB.convert_sim_to!(copy(a32), :mass, bigunits, params; units=:comoving)
        @test_throws msg CRB.convert_sim_to!(
            copy(a32),
            :mass,
            bigunits,
            params;
            units=:comoving,
            unitful=true,
        )
        @test_throws "the conversion factor" CRB.convert_to_sim!(
            Float32[1, 2]u"Gpc",
            :pos,
            Dict(:pos => (p -> 1.0, u"fm")),
            params,
        )
        @test eltype(
            CRB.convert_sim_to(a32, :mass, Dict(:mass => (p -> 2.0, u"g")), params; units=:comoving),
        ) == Float32

        # any dictionary type holds the units
        immutableunits = Base.ImmutableDict(:pos => (p -> 1 / p.h0, u"kpc"))
        @test CRB.convert_sim_to(10.0, :pos, immutableunits, CRB.SnapParams(0.5, 1.0); units=:comoving) ==
              20.0

        # values of properties without a unit cannot be unitful
        msg = "the property :mass has no unit, so its values cannot be unitful"
        @test_throws msg CRB.convert_to_sim(2.0u"kpc", :mass, simunits, params)
        @test_throws msg CRB.convert_to_sim([2.0]u"kpc", :mass, simunits, params)
        @test_throws msg CRB.convert_to_sim!([2.0]u"kpc", :mass, simunits, params)

        @test CRB.convert_by_factor(a, f, u) == a * f * u
        @test CRB.convert_by_factor(a, nothing, u) == a * u
        @test CRB.convert_by_factor(a, f, nothing) == a * f
        @test CRB.convert_by_factor(a, nothing, nothing) == a

        @test CRB.convert_by_factor(su, f, u) ≈ ustrip(u, su * f)
        @test CRB.convert_by_factor(su, nothing, u) == ustrip(u, su)
        @test_throws MethodError CRB.convert_by_factor(su, f, nothing)
        @test_throws MethodError CRB.convert_by_factor(su, nothing, nothing)

        @test CRB.convert_by_factor(au, f, u) ≈ ustrip.(u, au * f)
        @test CRB.convert_by_factor(au, nothing, u) == ustrip.(u, au)
        @test_throws MethodError CRB.convert_by_factor(au, f, nothing)
        @test_throws MethodError CRB.convert_by_factor(au, nothing, nothing)

        ac = copy(a)
        @test CRB.convert_by_factor!(ac, f, u) == a * f * u
        @test ac == ustrip.(a * f * u)

        ac = copy(a)
        @test CRB.convert_by_factor!(ac, nothing, u) == a * u
        @test ac == ustrip.(a * u)

        ac = copy(a)
        @test CRB.convert_by_factor!(ac, f, nothing) == a * f
        @test ac == a * f

        ac = copy(a)
        @test CRB.convert_by_factor!(ac, nothing, nothing) == a
        @test ac == a


        auc = copy(au)
        @test CRB.convert_by_factor!(auc, f, u) == ustrip.(u, au * f)
        @test ustrip.(auc) == ustrip.(uconvert.(u, au * f))

        auc = copy(au)
        @test CRB.convert_by_factor!(auc, nothing, u) == ustrip.(u, au)
        @test ustrip.(auc) == ustrip.(uconvert.(u, au))

        @test_throws MethodError CRB.convert_by_factor!(au, f, nothing)
        @test_throws MethodError CRB.convert_by_factor!(au, nothing, nothing)


        ffunc = par -> 1 / par.h0
        simunits = Dict(
            :a => (nothing, nothing),
            :b => (ffunc, nothing),
            :c => (ffunc, u"mm"),
            :d => (nothing, u"mm"),
        )
        propexp = Dict(:a => 1, :b => -3, :c => 1, :d => -3)
        params = CRB.SnapParams(0.7, 2.5)
        scale = 1 / (1 + params.z)

        @test CRB.convert_sim_to(a, :a, simunits, params; units=:sim, unitful=true) == a

        msg = "values in simulation units cannot be unitful"
        for units in (:physical, :comoving, :sim)
            @test_throws msg CRB.convert_sim_to(su, :c, simunits, params; units, unitful=true)
            @test_throws msg CRB.convert_sim_to(au, :c, simunits, params; units)
            @test_throws msg CRB.convert_sim_to!(copy(au), :c, simunits, params; units, unitful=true)
        end
        @test_throws msg CRB.convert_to_sim(su, :c, simunits, params; units=:sim)
        @test_throws msg CRB.convert_to_sim(au, :c, simunits, params; units=:sim)
        @test_throws msg CRB.convert_to_sim!(copy(au), :c, simunits, params; units=:sim)

        ac = copy(a)
        CRB.convert_sim_to!(ac, :a, simunits, params; units=:sim, unitful=true)
        @test ac == a

        factor = ffunc(params)
        @test CRB.convert_sim_to(a, :a, simunits, params; units=:comoving, unitful=true) == a
        @test CRB.convert_sim_to(a, :b, simunits, params; units=:comoving, unitful=true) == a * factor
        @test CRB.convert_sim_to(a, :c, simunits, params; units=:comoving, unitful=true) == a * factor * u"mm"
        @test CRB.convert_sim_to(a, :d, simunits, params; units=:comoving, unitful=true) == a * u"mm"
        @test CRB.convert_sim_to(a, :a, simunits, params; units=:comoving) == a
        @test CRB.convert_sim_to(a, :c, simunits, params; units=:comoving) == a * factor
        @test CRB.convert_sim_to(a, :d, simunits, params; units=:comoving) == a
        @test CRB.convert_sim_to(a, :e, simunits, params; units=:comoving) == a

        @test CRB.convert_sim_to(a[1], :a, simunits, params; units=:comoving, unitful=true) == a[1]
        @test CRB.convert_sim_to(a[1], :b, simunits, params; units=:comoving, unitful=true) == a[1] * factor
        @test CRB.convert_sim_to(a[1], :c, simunits, params; units=:comoving, unitful=true) ==
              a[1] * factor * u"mm"
        @test CRB.convert_sim_to(a[1], :d, simunits, params; units=:comoving, unitful=true) == a[1] * u"mm"
        @test CRB.convert_sim_to(a[1], :a, simunits, params; units=:comoving) == a[1]
        @test CRB.convert_sim_to(a[1], :c, simunits, params; units=:comoving) == a[1] * factor
        @test CRB.convert_sim_to(a[1], :d, simunits, params; units=:comoving) == a[1]
        @test CRB.convert_sim_to(a[1], :e, simunits, params; units=:comoving) == a[1]

        for (prop, comov_to_phys) in zip([:a, :b, :c, :d, :e], [scale, scale^-3, scale, scale^-3, 1])
            for unitful in [false, true]
                comov = CRB.convert_sim_to(a, prop, simunits, params; units=:comoving, unitful, propexp)
                phys = CRB.convert_sim_to(a, prop, simunits, params; units=:physical, unitful, propexp)
                @test phys ≈ comov * comov_to_phys

                comov = CRB.convert_sim_to(a[1], prop, simunits, params; units=:comoving, unitful, propexp)
                phys = CRB.convert_sim_to(a[1], prop, simunits, params; units=:physical, unitful, propexp)
                @test phys ≈ comov * comov_to_phys

                ac = copy(a)
                comov = CRB.convert_sim_to!(ac, prop, simunits, params; units=:comoving, unitful, propexp)
                @test comov === ac || reinterpret(Float64, comov) === ac

                ac = copy(a)
                phys = CRB.convert_sim_to!(ac, prop, simunits, params; units=:physical, unitful, propexp)
                @test phys === ac || reinterpret(Float64, phys) === ac

                @test phys ≈ comov * comov_to_phys
            end
        end

        for prop in [:a, :b, :c, :d, :e]
            for units in [:physical, :comoving, :sim]
                for unitful in [false, true]
                    val_units = CRB.convert_sim_to(a[1], prop, simunits, params; units, unitful, propexp)
                    val_sim = CRB.convert_to_sim(val_units, prop, simunits, params; units, propexp)
                    @test val_sim ≈ a[1]

                    val_units = CRB.convert_sim_to(a, prop, simunits, params; units, unitful, propexp)
                    val_sim = CRB.convert_to_sim(val_units, prop, simunits, params; units, propexp)
                    @test val_sim ≈ a

                    ac = copy(a)
                    val_units = CRB.convert_sim_to!(ac, prop, simunits, params; units, unitful, propexp)
                    val_sim = CRB.convert_to_sim!(val_units, prop, simunits, params; units, propexp)
                    @test val_sim ≈ a
                    @test val_sim === ac

                    if unitful && units !== :sim && !isnothing(get(simunits, prop, (nothing, nothing))[2])
                        val_units = CRB.convert_sim_to(a[1], prop, simunits, params; units, unitful, propexp)
                        val_units = uconvert.(u"m", val_units)
                        val_sim = CRB.convert_to_sim(val_units, prop, simunits, params; units, propexp)
                        @test val_sim ≈ a[1]

                        val_units = CRB.convert_sim_to(a, prop, simunits, params; units, unitful, propexp)
                        val_units = uconvert.(u"m", val_units)
                        val_sim = CRB.convert_to_sim(val_units, prop, simunits, params; units, propexp)
                        @test val_sim ≈ a

                        ac = copy(a)
                        val_units = CRB.convert_sim_to!(ac, prop, simunits, params; units, unitful, propexp)
                        val_units = uconvert.(u"m", val_units)
                        val_sim = CRB.convert_to_sim!(val_units, prop, simunits, params; units, propexp)
                        @test val_sim ≈ a
                    end
                end
            end
        end
    end

    @testset "SimulationParticleCollection" begin
        s = get_snapshot(mocksim(), 3)
        pc = read_particles(s)

        @testset "copy" begin
            pc2 = copy(pc)
            @test pc2 == pc
            @test pc2 !== pc
            @test pc2.snapshot === pc.snapshot
            @test pc2.dm === pc.dm
        end

        @testset "Halo constructors" begin
            for H in (Halo, Subhalo)
                h = H(s, 2, Particles(:dm), Particles(:gas))
                @test h.id == 2
                @test collect(keys(h)) == [:dm, :gas]
                @test H(s, 2, Dict(:mvir => 1.0), Particles(:dm)).props[:mvir] == 1.0
                @test collect(keys(H(s, 2, :dm => Particles(:dm)))) == [:dm]
                msg = "the ID of a $(nameof(H)) cannot be a Particles; the ID follows the snapshot, e.g., $(nameof(H))(snapshot, id, particles...)"
                @test_throws msg H(s, Particles(:dm))
                @test_throws msg H(s, Particles(:dm), Particles(:gas))
                @test_throws msg H(Particles, s, Particles(:dm))
                @test_throws "the ID of a $(nameof(H)) cannot be a Pair" H(s, :dm => Particles(:dm))
                @test_throws "the ID of a $(nameof(H)) cannot be a Pair" H(
                    s,
                    :dm => Particles(:dm),
                    :gas => Particles(:gas),
                )
            end
        end

        @testset "Transformations" begin
            @test translate(pc, [1.0, 0.0, 0.0]).dm.pos == pc.dm.pos .+ [1.0, 0.0, 0.0]
            @test rotate(pc, [0 1 0; -1 0 0; 0 0 1]).gas.pos_x == pc.gas.pos_y
            @test get_snapshot(translate(pc, [1.0, 0.0, 0.0])) === s
        end

        @testset "Order of particle types" begin
            types = [:stars, :gas, :dm, :bh, :tracers]
            ps = [Particles(type) for type in types]
            @test collect(keys(SimulationParticleCollection(s, ps...))) == types
            @test collect(keys(SimulationParticleCollection(s, (types .=> ps)...))) == types
            @test collect(keys(Halo(s, 1, ps...))) == types
            @test collect(keys(Halo(s, 1, (types .=> ps)...))) == types
            @test collect(keys(Subhalo(s, 1, Dict{Symbol,Any}(), (types .=> ps)...))) == types
        end

        @testset "Properties" begin
            dm = Particles(:dm, :id => [1])
            for props in (Dict(:a => 1), Base.ImmutableDict(:a => 1))
                @test SimulationParticleCollection(s, props).props == Dict{Symbol,Any}(:a => 1)
                @test SimulationParticleCollection(Particles, s, props).props == Dict{Symbol,Any}(:a => 1)
                @test SimulationParticleCollection(s, props, :dm => dm).props == Dict{Symbol,Any}(:a => 1)
                pc = SimulationParticleCollection(s, props, dm)
                @test pc.props == Dict{Symbol,Any}(:a => 1)
                @test pc.dm === dm
            end
            @test SimulationParticleCollection(s).props == Dict{Symbol,Any}()
            # the constructors copy the properties
            props = Dict{Symbol,Any}(:a => 1)
            @test SimulationParticleCollection(s, props).props !== props
            @test SimulationParticleCollection(s, props, :dm => dm).props !== props
            @test SimulationParticleCollection(s, props, dm).props !== props

            # copies, empty collections and filtered collections keep the properties
            pc = SimulationParticleCollection(s, Dict(:a => 1), dm)
            for pc2 in (copy(pc), empty(pc), filter(pc; ids=[1]))
                @test pc2.props == pc.props
                @test pc2.props !== pc.props
            end
            @test pc == SimulationParticleCollection(s, dm)
            h = Halo(s, 1, Dict(:mvir => 1.0), dm)
            for h2 in (copy(h), empty(h), filter(h; ids=[1]))
                @test h2.props == h.props
                @test h2.props !== h.props
            end

            for H in (Halo, Subhalo), props in (Dict(:mvir => 1.0), Base.ImmutableDict(:mvir => 1.0))
                @test H(s, 1, props).props == Dict{Symbol,Any}(:mvir => 1.0)
                @test H(Particles, s, 1, props).props == Dict{Symbol,Any}(:mvir => 1.0)
                @test H(s, 1, props, :dm => dm).props == Dict{Symbol,Any}(:mvir => 1.0)
                h = H(s, 1, props, dm)
                @test h.props == Dict{Symbol,Any}(:mvir => 1.0)
                @test h.dm === dm
            end
            # the constructors copy the properties
            props = Dict{Symbol,Any}(:mvir => 1.0)
            for H in (Halo, Subhalo)
                @test H(s, 1, props).props !== props
                @test H(Particles, s, 1, props).props !== props
                @test H(s, 1, props, :dm => dm).props !== props
                @test H(s, 1, props, dm).props !== props
            end
        end

        @testset "Repeated particle types" begin
            dm1, dm2 = Particles(:dm, :id => [1]), Particles(:dm, :id => [2])
            msg = "the particle type :dm is given more than once"
            @test_throws msg SimulationParticleCollection(s, dm1, dm2)
            @test_throws msg SimulationParticleCollection(s, :dm => dm1, :dm => dm2)
            for H in (Halo, Subhalo)
                @test_throws msg H(s, 1, dm1, dm2)
                @test_throws msg H(s, 1, :dm => dm1, :dm => dm2)
                @test_throws msg H(s, 1, Dict{Symbol,Any}(), dm1, dm2)
                @test_throws msg H(s, 1, Dict{Symbol,Any}(), :dm => dm1, :dm => dm2)
            end
        end
    end

    @testset "propertynames" begin
        s = get_snapshot(mocksim(), 3)
        dm, gas = Particles(:dm, :id => [1]), Particles(:gas, :id => [2])

        pc = SimulationParticleCollection(s, dm, gas)
        @test propertynames(pc) == [:snapshot, :props, :all, :dm, :gas]
        @test propertynames(pc, true) == [:snapshot, :props, :particles, :all, :dm, :gas]

        for H in (Halo, Subhalo)
            h = H(s, 1, dm, gas)
            @test propertynames(h) == [:snapshot, :id, :props, :all, :dm, :gas]
            @test propertynames(h, true) == [:snapshot, :id, :props, :particles, :all, :dm, :gas]
        end

        for H in (Halos, Subhalos)
            h = H(s, :id => [1, 2], :mvir => [1.0, 2.0])
            # the order of the properties is that of their Dict
            @test propertynames(h)[1] == :snapshot
            @test issetequal(propertynames(h), [:snapshot, :id, :mvir])
            @test propertynames(h, true)[1:2] == [:snapshot, :props]
            @test issetequal(propertynames(h, true), [:snapshot, :props, :id, :mvir])
        end
    end

    @testset "Halos" begin
        s = get_snapshot(mocksim(), 3)

        @testset "Construction" begin
            for H in (Halos, Subhalos)
                h = H(s, :id => [1, 2], :mvir => 2.0)
                @test h.mvir == [2.0, 2.0]

                # the property arrays have 1-based indexing
                msg = "offset arrays are not supported"
                @test_throws msg H(s, :id => OffsetVector([1, 2], 0:1))
                @test_throws msg H(s, Dict{Symbol,Any}(:id => OffsetVector([1, 2], 0:1)))
                h1 = H(s, :id => [1, 2])
                @test_throws msg h1.pos = OffsetArray([1.0 2.0; 3.0 4.0; 5.0 6.0], 1:3, 0:1)
                @test !haskey(h1, :pos)
                @test H(s, :id => view([1, 2, 3], 2:3)).id == [2, 3]
                @test h.mvir isa AbstractVector
                @test_throws DimensionMismatch("property :mvir has 3 particles, but the particles have 2") H(
                    s,
                    :id => [1, 2],
                    :mvir => [1.0, 2.0, 3.0],
                )
                @test isempty(H(s))
            end
        end

        @testset "copy" begin
            for H in (Halos, Subhalos)
                h = H(s, :id => [1, 2], :mvir => [1.0, 2.0])
                h2 = copy(h)
                @test h2 == h
                @test h2.mvir === h.mvir
                h2.rvir = [3.0, 4.0]
                @test !haskey(h, :rvir)

                e = empty(h)
                @test e isa H
                @test e.snapshot === s
                @test isempty(e)
                @test h.mvir == [1.0, 2.0]
            end
        end

        @testset "Indexing and iteration" begin
            for (H, T) in ((Halos, Halo), (Subhalos, Subhalo))
                h = H(s, :mvir => [1.0, 2.0])
                @test length(h) == 2
                @test lastindex(h) == 2
                @test length(H(s)) == 0
                @test collect(H(s)) == T[]
                @test_throws "creating a $T requires one of the properties :HaloID, :id" h[1]
                @test_throws "creating a $T requires one of the properties :HaloID, :id" collect(h)
                @test_throws "creating a $T requires the property :id" H(
                    BareSnapshot(baresim(), 1),
                    :mvir => [1.0],
                )[1]

                h.id = [3, 4]
                @test firstindex(h) == 1
                @test h[begin] == T(s, 3)
                @test h[end] == T(s, 4)
                @test sort(collect(eachindex(h))) == [:id, :mvir]
                @test_throws BoundsError h[3]
                @test collect(h) isa Vector{<:T}
                @test eltype(H(s)) == T
                # the IDs are looked up once and passed on in the state, so the steps after the first are inferred
                N = typeof(T(s, 3))
                @test Base.infer_return_type(iterate, (typeof(h), Tuple{typeof(h.id),Int})) ==
                      Union{Nothing,Tuple{N,Tuple{typeof(h.id),Int}}}
                @test collect(H(s, :HaloID => [5, 6])) == [T(s, 5), T(s, 6)]
                @test H(s, :HaloID => [5, 6])[2] == T(s, 6)
                @test CosmoParticles.particle_name(h) == String(nameof(H))
            end
        end
    end

    @testset "Equality and hash" begin
        s = get_snapshot(mocksim(), 3)
        dm, gas = Particles(:dm, :id => [1]), Particles(:gas, :id => [2])
        objects = [
            SimulationParticleCollection(s, dm, gas),
            Halo(s, 1, dm, gas),
            Subhalo(s, 1, dm, gas),
            Halos(s, :id => [1, 2], :mvir => [1.0, 2.0]),
            Subhalos(s, :id => [1, 2], :msub => [1.0, 2.0]),
        ]
        for x in objects
            @test copy(x) == x
            @test hash(copy(x)) == hash(x)
            @test copy(x) in Set(objects)
        end
        @test hash(Halo(s, 1, dm, gas)) != hash(Halo(s, 2, dm, gas))
        @test hash(Halo(s, 1, dm, gas)) != hash(Subhalo(s, 1, dm, gas))

        # objects that differ in one part are not equal
        s2 = get_snapshot(mocksim(), 2)
        dm2 = Particles(:dm, :id => [3])
        for H in (Halo, Subhalo)
            @test H(s, 1, dm, gas) != H(s, 2, dm, gas)
            @test H(s, 1, dm, gas) != H(s2, 1, dm, gas)
            @test H(s, 1, dm, gas) != H(s, 1, dm2, gas)
            @test H(s, 1, dm, gas) != H(s, 1, dm)
        end
        @test Halo(s, 1, dm, gas) != Subhalo(s, 1, dm, gas)
        @test SimulationParticleCollection(s, dm, gas) != SimulationParticleCollection(s2, dm, gas)
        @test SimulationParticleCollection(s, dm, gas) != SimulationParticleCollection(s, dm2, gas)
        @test SimulationParticleCollection(s, dm, gas) != SimulationParticleCollection(s, dm)
        @test Halos(s, :id => [1, 2]) != Halos(s2, :id => [1, 2])
        @test Halos(s, :id => [1, 2]) != Halos(s, :id => [2, 1])
        @test Halos(s, :id => [1, 2]) != Halos(s, :id => [1, 2], :mvir => [1.0, 2.0])
        @test Halos(s, :id => [1, 2]) != Subhalos(s, :id => [1, 2])
    end

    @testset "boxcorners and boxlengths" begin
        s = get_snapshot(mocksim(), 2)
        a = 1 / (1 + REDSHIFTS[2])
        L = BOX / H0
        @test boxcorners(s) == (zeros(3), fill(a * L, 3))
        @test boxcorners(s; units=:comoving) == (zeros(3), fill(L, 3))
        @test boxcorners(s; units=:sim) == (zeros(3), fill(BOX, 3))
        msg = "invalid units :Physical, which have to be :physical, :comoving, or :sim"
        @test_throws msg boxcorners(s; units=:Physical)
        @test_throws msg boxlengths(s; units=:Physical)
        @test boxlengths(s) == fill(a * L, 3)
        @test boxlengths(s; units=:comoving, unitful=true) == fill(L, 3) * u"kpc"
        @test boxlengths(s; units=:sim) == fill(BOX, 3)
        # the conversion to physical units keeps the floating-point type of the box
        s32 = get_snapshot(mocksim(; float32box=true), 2)
        @test boxcorners(s32)[2] isa Vector{Float32}
        @test boxlengths(s32) isa Vector{Float32}
        @test boxlengths(s32; unitful=true) isa Vector{<:Quantity{Float32}}

        # physical and comoving units are the same without a redshift
        s = get_snapshot(mocksim(; cosmological=false), 2)
        @test boxcorners(s) == (zeros(3), fill(L, 3))
        @test boxlengths(s) == fill(L, 3)
        @test boxlengths(s; unitful=true) == fill(L, 3) * u"kpc"
        @test boxlengths(s; units=:sim) == fill(BOX, 3)

        # a non-cosmological simulation accepts physical units, a cosmological one does not
        sim = mocksim(; cosmological=false)
        @test boxcorners(sim; units=:physical) == boxcorners(sim; units=:comoving)
        @test boxlengths(sim; units=:physical, unitful=true) == fill(L, 3) * u"kpc"
        @test_throws "units must be :sim or :comoving" boxcorners(mocksim(); units=:physical)
    end

    @testset "Type parameters" begin
        @test_throws TypeError AbstractSnapshot{Int}
        @test_throws TypeError Halos{Int}
        @test_throws TypeError Subhalos{Int}
    end

    @testset "Interface functions without implementation" begin
        sim = baresim()
        s = BareSnapshot(sim, 1)
        h, sh = Halo(s, 1), Subhalo(s, 1)
        node = BareNode()

        @test has_tree(sim) == false
        @test_throws "the simulation has no merger tree: get_tree is not implemented for $(typeof(sim))" get_tree(
            sim,
        )

        for f in (particle_types, particle_properties, halo_properties, subhalo_properties)
            @test_throws "$f is not implemented for $(typeof(sim.config))" f(sim)
            @test_throws "$f is not implemented for $(typeof(sim.config))" f(s)
        end
        for f in (
            get_first_snapshot,
            get_last_snapshot,
            snapshots,
            cosmology,
            isperiodic,
            boxcorners,
            boxlengths,
            is_cosmological,
            CRB.get_name,
        )
            @test_throws MethodError f(sim)
        end
        @test_throws MethodError get_snapshot(sim, 1)
        @test_throws MethodError get_nearest_snapshot(sim, 0.5)

        for f in (
            prev_snapshot,
            next_snapshot,
            has_snapdata,
            has_subdata,
            redshift,
            CRB.simulation_time_isolated,
            read_particles,
        )
            @test_throws MethodError f(s)
        end
        @test_throws MethodError read_particles(s, [:dm => [:id]])
        @test_throws MethodError read_particles(s, [:dm => [:id]], [1])
        @test_throws MethodError CRB.read_particles_in_cuboid(s, [:dm => [:id]], zeros(3), ones(3))
        @test_throws MethodError read_halos(s, [:mvir])
        @test_throws MethodError read_subhalos(s, [:msub], [1])

        @test_throws MethodError get_subhalos(h)
        @test_throws MethodError get_main_subhalo(h)
        @test_throws MethodError get_halo(sh)
        @test_throws MethodError get_parent_subhalo(sh)
        @test_throws MethodError read_particle_ids(h)
        @test_throws MethodError CRB.read_halo_particles(h, [:dm => [:id]]; units=:sim, unitful=false)
        @test_throws MethodError has_prop(h, :mvir)
        @test_throws "read_prop_simunits is not implemented for $(typeof(h))" read_prop(h, :mvir)

        for f in (get_subhalo, first_progenitor, descendant, next_progenitor_sibling)
            @test_throws MethodError f(node)
        end
        @test_throws MethodError has_prop(node, :msub)
        @test_throws MethodError get_snapshotid(node)
        @test_throws MethodError get_snapshot(node)
        @test_throws MethodError get_subhalo(node)
        @test_throws MethodError read_prop(node, :msub)
    end

    @testset "Invalid arguments" begin
        @test_throws "invalid units :kpc" CRB.assert_unit_type(:kpc)
        msg = "the position and radius have to be unitful lengths such as 10u\"kpc\" with unitful=true"
        @test_throws msg CRB.assert_pos_of_unit_type([1.0, 2.0], :physical, true)
        msg = "the position and radius cannot be unitful with unitful=false or units=:sim, pass real values such as 10 instead"
        @test_throws msg CRB.assert_pos_of_unit_type([1.0, 2.0]u"km", :physical, false)
        @test_throws msg CRB.assert_pos_of_unit_type(1.0u"km", :sim, true)
        @test_throws "invalid units :foo" CRB.assert_pos_of_unit_type([1.0u"kpc"], :foo, true)
        @test_throws "invalid units :foo" CRB.assert_pos_of_unit_type(1.0, :foo, false)
        # the elements of tuples are checked
        @test CRB.assert_pos_of_unit_type((1.0, 2.0), :physical, false)
        @test CRB.assert_pos_of_unit_type((1.0u"kpc", 2.0u"kpc"), :physical, true)
        @test_throws msg CRB.assert_pos_of_unit_type((1.0u"kpc", 2.0u"kpc"), :sim, false)
        # the positions and radii passed to reading functions are checked
        s = get_snapshot(mocksim(), 2)
        msgunitful = "the position and radius have to be unitful lengths such as 10u\"kpc\" with unitful=true"
        @test_throws msgunitful read_particles(s, [:dm => [:mass]], [1], [1.0, 50, 50], 5.0; unitful=true)
        @test_throws msgunitful read_particles(
            s,
            [:dm => [:mass]],
            CosmoSphere([1.0, 50, 50], 5.0);
            unitful=true,
        )
        @test_throws msgunitful read_particles(
            s,
            [:dm => [:mass]],
            CosmoCuboid([0.0, 45, 45], [2.0, 55, 55]);
            unitful=true,
        )
        @test_throws msg read_particles(s, [:dm => [:mass]], [1], [1.0, 50, 50]u"kpc", 5.0u"kpc")

        c = PropertyConfig()
        add_property!(c, "POS", (nothing, u"km"), 1, :pos)
        msg = "the property \"MASS\" is not in the configuration"
        @test_throws "row names must be Symbols" add_property!(
            c,
            "ZS",
            (nothing, nothing),
            nothing,
            ("H", "He"),
            :zs,
        )
        @test_throws msg add_identifier!(c, "MASS", :m)
        @test_throws msg set_units!(c, "MASS", (nothing, u"kg"))
        @test_throws "the property :mass is not in the configuration" set_units!(c, :mass, (nothing, u"kg"))
        @test_throws msg set_rownames!(c, "MASS", (:a,))
        @test_throws "the property :mass is not in the configuration" set_rownames!(c, :mass, (:a,))
    end

    @testset "Simulations and snapshots" begin
        sim = mocksim()
        s = get_snapshot(sim, 2)
        c = cosmology(sim)
        @test CRB.get_config(sim) === sim.config
        for f in (particle_types, particle_properties, halo_properties, subhalo_properties)
            @test f(sim) == f(s) == f(sim.config)
        end
        @test sort(
            only(row for row in particle_properties(mocksim(; posprop=:x)) if row.prop == "pos").identifiers,
        ) == [:Coordinates, :x]
        @test CRB.get_dir(sim) == "path/to/simulation"
        @test CRB.get_config(s) === sim.config
        @test get_simulation(s) === sim
        @test get_snapshotid(s) == 2
        @test cosmology(s) === c
        @test boxlengths(sim) == fill(BOX / H0, 3)
        @test boxlengths(sim; units=:sim) == fill(BOX, 3)
        @test Base.broadcastable(sim.config)[] === sim.config
        @test get_snapshotid.(s) == 2
        @test is_cosmological.(get_simulation.(s))

        @test lookback_time(s) ≈ ustrip(lookback_time(u"Gyr", c, REDSHIFTS[2]))
        @test lookback_time(s; unitful=true) ≈ lookback_time(u"Gyr", c, REDSHIFTS[2])
        @test simulation_time(s) ≈ ustrip(Cosmology.age(u"Gyr", c, REDSHIFTS[2]))
        @test simulation_time(s; unitful=true) ≈ Cosmology.age(u"Gyr", c, REDSHIFTS[2])

        iso = get_snapshot(mocksim(; cosmological=false), 2)
        @test lookback_time(iso) == 0
        @test simulation_time(iso) == 2.0
        @test simulation_time(iso; unitful=true) == 2.0u"Myr"

        msg = "invalid units :foo"
        @test_throws msg lookback_time(s; units=:foo)
        @test_throws msg simulation_time(s; units=:foo)
        @test_throws msg lookback_time(iso; units=:foo)
        @test_throws msg simulation_time(iso; units=:foo)

        # times of cosmological simulations are computed from the redshift
        @test lookback_time(s; units=:sim) == lookback_time(s)
        @test simulation_time(s; units=:sim) == simulation_time(s)
        @test simulation_time(s; units=:sim, unitful=true) == simulation_time(s)
        @test lookback_time(iso; units=:sim) == 0
        @test simulation_time(iso; units=:sim) == 2.0
        @test simulation_time(iso; units=:sim, unitful=true) == 2.0

        isosim = get_simulation(iso)
        @test get_snapshotid(get_nearest_snapshot(isosim; time=2.4)) == 2
        @test_throws "a non-cosmological simulation has no redshifts" get_nearest_snapshot(isosim, 0.5)
        @test get_snapshotid(get_nearest_snapshot(isosim; time=2.6)) == 3
        @test get_snapshotid(get_nearest_snapshot(isosim; time=-1.0)) == 1
        @test get_snapshotid(get_nearest_snapshot(isosim; time=1.4u"Myr")) == 1
        @test get_snapshotid(get_nearest_snapshot(isosim; time=0.0018u"Gyr")) == 2
        @test get_snapshotid(get_nearest_snapshot(isosim; time=2.6, units=:sim)) == 3
        # further keyword arguments are passed on to snapshots
        @test get_snapshotid(get_nearest_snapshot(isosim; time=2.6, rev=true)) == 3
        @test_throws MethodError get_nearest_snapshot(isosim; time=2.6, foo=1)
        @test_throws "values in simulation units cannot be unitful" get_nearest_snapshot(
            isosim;
            time=2.6u"Myr",
            units=:sim,
        )
        @test_throws "invalid units :foo" get_nearest_snapshot(isosim; time=2.0, units=:foo)
        cosmosim = get_simulation(s)
        @test nsnapshots(cosmosim) == 3
        @test nsnapshots(cosmosim; rev=true) == 3
        @test_throws MethodError nsnapshots(cosmosim; foo=1)
        ages = [simulation_time(t) for t in snapshots(cosmosim)]
        @test get_snapshotid(get_nearest_snapshot(cosmosim; time=ages[2] + 0.1)) == 2
        # redshifts 2, 1, 0 have the scale factors 1/3, 1/2, 1
        @test get_snapshotid(get_nearest_snapshot(cosmosim, 0.8)) == 2
        @test get_snapshotid(get_nearest_snapshot(cosmosim, 0.3)) == 3
        for z in (-1.0, -2.0, NaN)
            @test_throws "the redshift has to be greater than -1, but is $z" get_nearest_snapshot(cosmosim, z)
        end
        @test_throws "the time cannot be NaN" get_nearest_snapshot(cosmosim; time=NaN)
        # nearer to z = 0 in redshift, but nearer to z = 1 in scale factor
        @test get_snapshotid(get_nearest_snapshot(cosmosim, 0.4)) == 2
        @test get_snapshotid(get_nearest_snapshot(cosmosim, 1.8)) == 1
        @test get_snapshotid(get_nearest_snapshot(cosmosim, 10.0)) == 1
        @test get_snapshotid(get_nearest_snapshot(cosmosim, 0.8; rev=true)) == 2
        @test get_snapshotid(get_nearest_snapshot(cosmosim, -0.5)) == 3
        @test get_snapshotid(get_nearest_snapshot(isosim; time=100.0)) == 3
        # of two snapshots at the same distance, the earlier one is returned
        @test get_snapshotid(get_nearest_snapshot(isosim; time=1.5)) == 1
        @test get_snapshotid(get_nearest_snapshot(isosim; time=2.5, rev=true)) == 2

        # the binary search evaluates the key for few elements
        for n in (1, 2, 3, 100, 1000), x in (-5.0, 0.0, 1.3, n / 2 + 0.2, n - 0.6, n + 5.0)
            calls = Ref(0)
            key(i) = (calls[] += 1; float(i))
            v = collect(1:n)
            @test CRB._nearest_sorted(key, v, x) == argmin(i -> abs(i - x), v)
            @test calls[] ≤ ceil(Int, log2(n)) + 2
        end
        @test CRB._nearest_sorted(identity, [1.0, 2.0, 4.0], 3.0) == 2.0
        @test_throws "the simulation has no snapshots" CRB._nearest_sorted(identity, Float64[], 1.0)
        # the key of each element is computed at most once
        for n in 1:9, x in 0:(n + 1)
            computed = Int[]
            key(i) = (push!(computed, i); i)
            nearest = CRB._nearest_sorted(key, collect(1:n), x)
            @test nearest == clamp(x, 1, n)
            @test allunique(computed)
        end
        @test_throws MethodError get_nearest_snapshot(cosmosim, 0.8; foo=1)
        @test get_snapshotid(get_nearest_snapshot(cosmosim; time=ages[3] * u"Gyr")) == 3
        @test get_snapshotid(get_nearest_snapshot(cosmosim; time=ages[2] + 0.1, units=:sim)) == 2
    end

    @testset "Periodic translations" begin
        s = get_snapshot(mocksim(), 3)
        pc = read_particles(s)
        center = [2.0, 100.0, 100.0]
        x = [-2.0, -40.0, 4.0, 100.0, 6.0, 100.0]

        # the selection by distances to the closest periodic images equals the selection after wrapping
        pos = reduce(hcat, [[x, y, z] for x in 0.5:10:200, y in 0.5:10:200, z in 0.5:10:200])
        for (T, unit) in ((Float64, 1), (Float32, 1), (Float64, u"kpc"))
            p = T.(pos) .* unit
            for c in ([2.0, 100.0, 100.0], [195.0, 3.0, 50.0])
                period = fill(200.0, 3) .* unit
                wrapped = CosmoParticles.translate_periodic(Particles(:dm, :pos => p), c .* unit, period).pos
                expected = CosmoParticles.mask_in(wrapped, CosmoHypersphere(c .* unit, 30.0 * unit))
                @test CRB._periodic_mask_in(p, c .* unit, 30.0 * unit, period) == expected
                @test any(expected) && !all(expected)
            end
        end

        # with few halo IDs compared with sorted particle IDs, the IDs are found first and only the particles found are
        # tested for the sphere, which gives the same particles as testing all positions first
        n = size(pos, 2)
        sortalg = Base.Sort.DEFAULT_UNSTABLE
        for (T, unit) in ((Float64, 1), (Float32, 1), (Float64, u"kpc"))
            for period in (nothing, fill(200.0, 3) .* unit), c in ([2.0, 100.0, 100.0], [100.5, 100.5, 100.5])
                sphere = CosmoHypersphere(c .* unit, 60.0 * unit)
                p = Particles(:dm, :pos => T.(pos) .* unit, :id => collect(1:n))
                insphere =
                    isnothing(period) ? CosmoParticles.mask_in(p.pos, sphere) :
                    CRB._periodic_mask_in(p.pos, sphere.center, sphere.radius, period)
                # IDs inside and outside of the sphere, and one of no particle
                haloids = [findall(insphere)[1:7:35]; findall(!, insphere)[1:3]; 10n]
                expected = insphere .& in.(1:n, (Set(haloids),))
                @test count(expected) == 5
                for sorted_ids in (false, true)
                    @test CRB._halo_mask(p, sphere, :pos, haloids, :id, period, sortalg, sorted_ids) ==
                          expected
                end
                # the same particles with unsorted IDs are selected by testing all positions first
                perm = reverse(1:n)
                q = Particles(:dm, :pos => p.pos[:, perm], :id => p.id[perm])
                @test CRB._halo_mask(q, sphere, :pos, haloids, :id, period, sortalg, false) == expected[perm]
            end
        end

        # positions of integers are compared with the sphere as it is
        @test CRB._mask_in_sphere([1 2; 0 0; 0 0], [1, 2], 2, CosmoSphere([0.5, 0.0, 0.0], 0.5), nothing) ==
              [true, false]

        # the IDs of the particles in the mask are looked up in sorted or unsorted IDs of particles and halos
        mask = BitVector(isodd.(1:20))
        for pids in (collect(11:30), reverse(11:30)), ids in ([30, 13, 14, 25, 99], [13, 14, 25, 30, 99])
            expected = mask .& in.(pids, (Set(ids),))
            idscopy = copy(ids)
            @test CRB._mask_ids!(copy(mask), pids, ids, Base.Sort.DEFAULT_UNSTABLE) == expected
            @test ids == idscopy
            @test CRB._mask_ids!(copy(mask), OffsetArray(pids, -1), ids, Base.Sort.DEFAULT_UNSTABLE) ==
                  expected
        end

        @test translate_periodic(pc, center).dm.pos_x == x
        @test translate_periodic_to_center(pc, center).dm.pos_x == x .- 2
        @test translate_periodic!(read_particles(s), center).dm.pos_x == x
        @test translate_periodic_to_center!(read_particles(s), center).dm.pos_y ==
              [0.0, -60.0, 0.0, 4.0, 0.0, 0.0]

        pc = read_particles(s; units=:sim)
        @test translate_periodic(pc, center / 2; units=:sim).dm.pos_x == x / 2

        # a third argument that is not a property name is the period
        @test translate_periodic(read_particles(s), center, 2BOX).dm.pos_x == x
        @test translate_periodic!(read_particles(s), center, 2BOX).dm.pos_x == x
        @test translate_periodic_to_center(read_particles(s), center, 2BOX).dm.pos_x == x .- 2
        @test translate_periodic_to_center(read_particles(s), center, 2BOX).props[:_origin] == center
        @test translate_periodic_to_center!(read_particles(s), center, 2BOX).props[:_origin] == center
        @test translate_periodic_to_center(read_particles(s), center, 2BOX, :pos).props[:_origin] == center
        @test translate_periodic_to_center!(read_particles(s), center, 2BOX, :pos).props[:_origin] == center
        pcmass = read_particles(s, [:dm => [:mass]])
        @test !haskey(translate_periodic_to_center(pcmass, center, 2BOX).props, :_origin)
        @test translate_periodic_to_center!(pcmass, center, 2BOX) === pcmass
        @test_throws "the period [100.0, 100.0, 100.0] is not the box lengths [200.0, 200.0, 200.0] in the units of the particles" translate_periodic_to_center(
            read_particles(s),
            center,
            fill(BOX, 3),
        )
        @test_throws "the simulation box is not periodic, so the particles cannot be translated periodically" translate_periodic_to_center(
            read_particles(get_snapshot(mocksim(; periodic=false), 3)),
            center,
            2BOX,
        )
        # the halo is found in a collection shifted with a period
        pcshifted = translate_periodic_to_center(read_particles(s), [100.0, 102.0, 100.0], 2BOX)
        @test read_particles!(Halo(s, 2), pcshifted, :rvir).dm.id == [5]

        nonperiodic = get_snapshot(mocksim(; periodic=false), 3)
        x_box = read_particles(nonperiodic).dm.pos_x
        @test translate_periodic(read_particles(nonperiodic), center).dm.pos_x == x_box
        pc = read_particles(nonperiodic)
        pc_translated = translate_periodic(pc, center)
        @test pc_translated !== pc
        @test pc_translated.dm.mass === pc.dm.mass
        pc_translated.dm.pos[1] = -1.0
        @test pc.dm.pos_x == x_box
        @test translate_periodic!(read_particles(nonperiodic), center).dm.pos_x == x_box
        @test translate_periodic_to_center!(read_particles(nonperiodic), center).dm.pos_x == x_box .- 2
        h = read_particles!(Halo(nonperiodic, 1), [:dm => [:id, :pos]])
        @test h.dm.pos_x == x_box[[1, 3]]
        # a volume across the border of an open box does not wrap the particles
        cuboid = CosmoCuboid([-10.0, 90.0, 90.0], [10.0, 110.0, 110.0])
        @test sort(read_particles(s, [:dm => [:id]], cuboid).dm.id) == [1, 2, 3]
        @test sort(read_particles(nonperiodic, [:dm => [:id]], cuboid).dm.id) == [1, 3]
        pcmass = read_particles(nonperiodic, [:dm => [:mass]])
        @test translate_periodic(pcmass, center) == pcmass
        @test translate_periodic(pcmass, center).dm.mass === pcmass.dm.mass
    end

    @testset "read_particles" begin
        s = get_snapshot(mocksim(), 3)
        typeprops = [:dm => [:id, :pos]]
        center = [2.0, 100.0, 100.0]

        pc = read_particles(s, typeprops, CosmoSphere(center, 5.0))
        @test pc.dm.id == [2, 1, 3]
        @test pc.dm.pos_x == [-2.0, 4.0, 6.0]
        pc = read_particles(s, typeprops, CosmoSphere(center, 5.0); shift_to_center=true)
        @test pc.dm.pos_x == [-4.0, 2.0, 4.0]
        cuboid = CosmoCuboid([0.0, 95.0, 95.0], [5.0, 105.0, 105.0])
        @test read_particles(s, typeprops, cuboid).dm.id == [1]
        pc = read_particles(s, typeprops, cuboid; shift_to_center=true)
        @test pc.dm.id == [1]
        @test pc.dm.pos == [1.5; 0.0; 0.0;;]
        msg = "shift_to_center=true requires the position property :pos, but no particle type has it"
        for geo in (CosmoSphere(center, 5.0), cuboid)
            @test_throws msg read_particles(s, [:dm => [:id, :mass]], geo; shift_to_center=true)
        end
        @test_throws msg read_particles(s, [:dm => [:id, :mass]], cuboid; exact=true, shift_to_center=true)
        pc = read_particles(s, typeprops, cuboid; exact=true, shift_to_center=true)
        @test pc.dm.id == [1]
        @test pc.dm.pos == [1.5; 0.0; 0.0;;]
        @test pc.props[:_origin] == [2.5, 100.0, 100.0]

        # positions are read for the selection, but returned only if requested
        pc = read_particles(s, [:dm => [:mass], :gas => [:pos]], CosmoSphere(center, 5.0))
        @test collect(keys(pc.dm)) == [:mass]
        @test pc.dm.mass == [2.0, 2.0, 2.0]
        @test pc.gas.pos_x == [1.0]
        pc = read_particles(s, [:dm => [:id]], cuboid; exact=true)
        @test collect(keys(pc.dm)) == [:id]
        @test pc.dm.id == [1]

        pc = read_particles(s, [:dm => [:pos]], [2, 4], center, 5.0)
        @test collect(keys(pc.dm)) == [:pos]
        @test pc.dm.pos_x == [-2.0]
        @test read_particles(s, [:dm => [:id, :pos]], [2, 4], center, 5.0).dm.id == [2]

        @test read_particles(s, :gas, :mass).gas.mass == [1.0, 1.0, 1.0]
        @test collect(keys(read_particles(s, :dm, [:id, :mass]).dm)) == [:id, :mass]
    end

    @testset "read_particles!" begin
        s = get_snapshot(mocksim(), 3)
        typeprops = [:dm => [:id, :pos], :gas => [:id, :pos]]
        pc = read_particles(s)

        @testset "From the snapshot" begin
            h = read_particles!(Halo(s, 1), typeprops, :rvir)
            @test h.dm.id == [2, 1]
            @test h.gas.id == [7]
            h = read_particles!(Halo(s, 1), typeprops, :rvir; readall=true)
            @test h.dm.id == [2, 1, 3]
            @test h.gas.id == [9, 7]
            h = read_particles!(Halo(s, 1), typeprops, 10.0; shift_to_center=true)
            @test h.dm.pos_x == [-4.0, 2.0]
            h = read_particles!(Halo(s, 1), typeprops, CosmoSphere(3.0))
            @test h.dm.id == [1]
            @test h.gas.id == [7]
            h = read_particles!(Halo(s, 1), [:dm => [:mass]], CosmoSphere(3.0))
            @test collect(keys(h.dm)) == [:mass]
            @test h.dm.mass == [2.0]
            @test collect(keys(read_particles!(Halo(s, 1), [:dm => [:mass]], :rvir).dm)) == [:mass]
            @test collect(keys(read_particles!(Halo(s, 1), [:dm => [:mass]], :rvir; readall=true).dm)) ==
                  [:mass]
            h = read_particles!(Halo(s, 1), typeprops; shift_to_center=true)
            @test h.dm.pos_x == [-4.0, 2.0]
            @test h.props[:_origin] == [2.0, 100.0, 100.0]

            # without positions
            h = read_particles!(Halo(s, 1), [:dm => [:mass]])
            @test collect(keys(h.dm)) == [:mass]
            @test h.dm.mass == [2.0, 2.0]
            msg = "shift_to_center=true requires the position property :pos, but no particle type has it"
            @test_throws msg read_particles!(Halo(s, 1), [:dm => [:mass]]; shift_to_center=true)
        end

        @testset "From a particle collection" begin
            h = read_particles!(Halo(s, 1), pc)
            @test h.dm.id == [2, 1]
            @test h.dm.pos_x == [-2.0, 4.0]
            h = read_particles!(Halo(s, 1), pc; shift_to_center=true)
            @test h.dm.pos_x == [-4.0, 2.0]
            h = read_particles!(Halo(s, 1), pc, [:dm => [:id, :mass]])
            @test collect(keys(h)) == [:dm]
            @test collect(keys(h.dm)) == [:id, :mass]
            @test h.dm.mass == [2.0, 2.0]
            h = read_particles!(Halo(s, 1), pc, [:dm => [:mass]])
            @test collect(keys(h)) == [:dm]
            @test collect(keys(h.dm)) == [:mass]
            @test h.dm.mass == [2.0, 2.0]

            # collections without a snapshot
            plain = ParticleCollection(pc.dm, pc.gas)
            h = read_particles!(Halo(s, 1), plain)
            @test h.dm.id == [2, 1]
            @test h.dm.pos_x == [-2.0, 4.0]
            @test read_particles!(Halo(s, 1), plain; shift_to_center=true).dm.pos_x == [-4.0, 2.0]
            h = read_particles!(Halo(s, 1), plain, [:gas => [:mass]])
            @test collect(keys(h)) == [:gas]
            @test collect(keys(h.gas)) == [:mass]
            h = read_particles!(Halo(s, 1), read_particles(s, [:dm => [:id, :mass]]))
            @test h.dm.mass == [2.0, 2.0]
            msg = "shift_to_center=true requires the position property :pos, but no particle type has it"
            @test_throws msg read_particles!(
                Halo(s, 1),
                read_particles(s, [:dm => [:id, :mass]]);
                shift_to_center=true,
            )
            h = read_particles!(Halo(s, 1), pc, nothing, :rvir)
            @test h.dm.id == [2, 1]
            h = read_particles!(Halo(s, 1), pc, :rvir; readall=true)
            @test h.dm.id == [2, 1, 3]
            @test h.gas.id == [9, 7]
            h = read_particles!(Halo(s, 1), pc, nothing, CosmoSphere(3.0); shift_to_center=true)
            @test h.dm.id == [1]
            @test h.dm.pos_x == [2.0]
            h = read_particles!(Halo(s, 1), pc, nothing, CosmoSphere(3.0))
            @test h.dm.id == [1]
            @test h.dm.pos == [4.0; 100.0; 100.0;;]

            # halo 2 lies far from the border of the box
            h = read_particles!(Halo(s, 2), pc, nothing, :rvir; shift_to_center=true)
            @test h.dm.id == [5]
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            @test h.gas.pos == [0.0; 0.0; 0.0;;]
            nonperiodic = get_snapshot(mocksim(; periodic=false), 3)
            h = read_particles!(
                Halo(nonperiodic, 2),
                read_particles(nonperiodic),
                nothing,
                :rvir;
                shift_to_center=true,
            )
            @test h.dm.id == [5]
            @test h.dm.pos == [0.0; 2.0; 0.0;;]

            pcunitful = read_particles(s; unitful=true)
            h = read_particles!(Halo(s, 2), pcunitful, nothing, :rvir; shift_to_center=true, unitful=true)
            @test h.dm.pos == [0.0; 2.0; 0.0;;] * u"kpc"
            h = read_particles!(Halo(s, 1), pcunitful, nothing, 3.0u"kpc"; shift_to_center=true, unitful=true)
            @test h.dm.pos == [2.0; 0.0; 0.0;;] * u"kpc"

            # at z = 2, subhalo 2 reaches across the border of the box in physical units
            s1 = get_snapshot(mocksim(), 1)
            sh = read_particles!(Subhalo(s1, 2), read_particles(s1), nothing, 2.5; readall=true)
            @test sort(sh.dm.id) == [1, 2]

            pcmass = read_particles(s, [:dm => [:id, :mass]])
            msg = "selecting the particles within a radius requires the property :pos, but particle type :dm does not have it"
            @test_throws msg read_particles!(Halo(s, 1), pcmass, nothing, 5.0)
            @test_throws msg read_particles!(Halo(s, 2), pcmass, nothing, CosmoSphere(3.0))
            @test_throws msg read_particles!(Subhalo(s, 1), read_particles!(Halo(s, 1), pcmass), nothing, 3.0)

            # the result has exactly the requested properties
            pcall = read_particles(s, [:dm => [:id, :pos, :mass], :gas => [:id, :pos, :mass]])
            for args in ((:rvir,), (CosmoSphere(3.0),))
                h = read_particles!(Halo(s, 2), pcall, [:dm => [:pos, :mass]], args...)
                @test collect(keys(h)) == [:dm]
                @test collect(keys(h.dm)) == [:pos, :mass]
                @test h.dm.pos == [100.0; 104.0; 100.0;;]
                @test_throws "shift_to_center=true requires the position property :pos, but no particle type has it" read_particles!(
                    Halo(s, 2),
                    pcall,
                    [:dm => [:mass]],
                    args...;
                    shift_to_center=true,
                )
            end
            # shifting requires positions also in the reads from the snapshot within a radius
            shiftmsg = "shift_to_center=true requires the position property :pos, but no particle type has it"
            for args in ((:rvir,), (CosmoSphere(3.0),))
                @test_throws shiftmsg read_particles!(
                    Halo(s, 2),
                    [:dm => [:mass]],
                    args...;
                    shift_to_center=true,
                )
                @test_throws shiftmsg read_particles!(
                    Halo(s, 2),
                    [:dm => [:mass]],
                    args...;
                    readall=true,
                    shift_to_center=true,
                )
            end
            @test_throws shiftmsg read_particles(
                s,
                [:dm => [:id, :mass]],
                [5],
                [100.0, 102.0, 100.0],
                5.0;
                shift_to_center=true,
            )
            @test collect(keys(read_particles!(Halo(s, 2), pcall, [:dm => [:mass]]).dm)) == [:mass]
            @test collect(
                keys(read_particles!(Halo(s, 2), pcall, [:dm => [:mass]], :rvir; readall=true).dm),
            ) == [:mass]
            msg = "selecting the particles of the halo by their IDs requires the property :id, but particle type :dm does not have it"
            pcnoid = read_particles(s, [:dm => [:pos, :mass]])
            @test_throws msg read_particles!(Halo(s, 2), pcnoid)
            @test_throws msg read_particles!(Halo(s, 2), pcnoid, :rvir)
            @test read_particles!(Halo(s, 2), pcnoid, :rvir; readall=true).dm.mass == [2.0, 2.0]

            msg = "the particle collection belongs to a different snapshot than the halo"
            s2 = get_snapshot(mocksim(), 2)
            @test_throws msg read_particles!(Halo(s2, 2), pc)
            @test_throws msg read_particles!(Halo(s2, 2), pc, nothing, 5.0)
            @test_throws msg read_particles!(Halo(s2, 2), pc, nothing, CosmoSphere(5.0))
            h = read_particles!(Halo(s, 1), typeprops, :rvir)
            @test_throws msg read_particles!(Subhalo(s2, 1), h)
            @test_throws msg read_particles!(Subhalo(s2, 1), h, nothing, 3.0)

            # the collection has to hold the requested particle types and properties
            pcidpos = read_particles(s, [:dm => [:id, :pos]])
            for args in ((), (:rvir,), (CosmoSphere(3.0),))
                @test_throws "particle type :dm of the particle collection has no property :mass" read_particles!(
                    Halo(s, 1),
                    pcidpos,
                    [:dm => [:pos, :mass]],
                    args...,
                )
                @test_throws "the particle collection has no particle type :stars" read_particles!(
                    Halo(s, 1),
                    pcidpos,
                    [:stars => [:id, :pos]],
                    args...,
                )
            end

            # the halo is left unchanged if reading its particles throws
            for f in (
                h -> read_particles!(h, [:dm => [:id, :mass]]; shift_to_center=true),
                h -> read_particles!(h, read_particles(s, [:dm => [:id, :mass]]); shift_to_center=true),
                h -> read_particles!(h, pc, [:dm => [:id, :mass]]; shift_to_center=true),
            )
                h = Halo(s, 1)
                @test_throws "shift_to_center=true requires the position property :pos" f(h)
                @test isempty(h) && isempty(h.props)
            end
        end

        @testset "From a halo" begin
            h = read_particles!(Halo(s, 1), typeprops, :rvir; readall=true)
            sh = read_particles!(Subhalo(s, 2), h)
            @test sh.dm.id == [2]
            @test sh.dm.pos_x == [-2.0]
            sh = read_particles!(Subhalo(s, 1), h; shift_to_center=true)
            @test sh.dm.pos_x == [-4.0, 2.0]
            sh = read_particles!(Subhalo(s, 1), h, nothing, 3.0)
            @test sh.dm.id == [1]
            @test sh.gas.id == [7]
            sh = read_particles!(Subhalo(s, 1), h, nothing, CosmoSphere(3.0))
            @test sh.dm.id == [1]
            @test sh.gas.id == [7]

            msg = "the sphere must be centered at the origin, since it is placed at the center of the halo"
            sphere = CosmoSphere([1.0, 0.0, 0.0], 3.0)
            @test_throws msg read_particles!(Halo(s, 1), typeprops, sphere)
            @test_throws msg read_particles!(Halo(s, 1), pc, nothing, sphere)
            @test_throws msg read_particles!(Subhalo(s, 1), h, nothing, sphere)
            msg = "the keyword argument rscale cannot be used with a CosmoSphere, whose radius is exact"
            @test_throws msg read_particles!(Halo(s, 1), typeprops, CosmoSphere(3.0); rscale=2)
            @test_throws msg read_particles!(Halo(s, 1), pc, nothing, CosmoSphere(3.0); rscale=2)
            @test_throws msg read_particles!(Subhalo(s, 1), h, nothing, CosmoSphere(3.0); rscale=2)

            # subhalo 2 lies at x = 198, the periodic image of x = -2 next to halo 1
            @test read_particles!(Subhalo(s, 2), h; shift_to_center=true).dm.pos_x == [0.0]
            sh = read_particles!(Subhalo(s, 2), h, nothing, 2.5; readall=true)
            @test sh.dm.id == [2]
            @test sh.gas.id == [9]
            sh = read_particles!(Subhalo(s, 2), h, nothing, 2.5; shift_to_center=true)
            @test sh.dm.pos_x == [0.0]

            hshift = read_particles!(Halo(s, 1), typeprops, :rvir; readall=true, shift_to_center=true)
            @test read_particles!(Subhalo(s, 2), hshift).dm.pos_x == [-4.0]
            @test read_particles!(Subhalo(s, 2), hshift; shift_to_center=true).dm.pos_x == [0.0]
            @test read_particles!(Subhalo(s, 2), hshift, nothing, 2.5; readall=true).dm.id == [2]
            @test read_particles!(Subhalo(s, 2), hshift, nothing, 2.5; shift_to_center=true).dm.pos_x == [0.0]

            # positions relative to the center of halo 1, read without shifting
            @test isnothing(h.props[:_origin])
            @test hshift.props[:_origin] == [2.0, 100.0, 100.0]
            sh = read_particles!(Subhalo(s, 2), hshift)
            @test sh.props[:_origin] == [2.0, 100.0, 100.0]
            @test read_particles!(Subhalo(s, 2), sh; shift_to_center=true).dm.pos_x == [0.0]
            @test read_particles!(Subhalo(s, 2), sh, nothing, 2.5; readall=true).dm.id == [2]
        end

        @testset "Position property" begin
            function renamepos(pc)
                pc = deepcopy(pc)
                for p in values(pc)
                    p[:x] = p[:pos]
                    delete!(p, :pos)
                end
                haskey(pc.props, :_posprop) && (pc.props[:_posprop] = :x)
                return pc
            end
            pcx = renamepos(pc)
            h = read_particles!(Halo(s, 2), pcx, nothing, :rvir; posprop=:x, shift_to_center=true)
            @test h.dm.id == [5]
            @test h.dm.x == [0.0; 2.0; 0.0;;]
            @test h.props[:_posprop] === :x
            @test h.props[:_origin] == [100.0, 102.0, 100.0]
            @test read_particles!(Subhalo(s, 3), h; posprop=:x, shift_to_center=true).dm.x ==
                  [0.0; 2.0; 0.0;;]
            hx = renamepos(read_particles!(Halo(s, 1), typeprops, :rvir; readall=true))
            sh = read_particles!(Subhalo(s, 2), hx, nothing, 2.5; posprop=:x, shift_to_center=true)
            @test sh.dm.id == [2]
            @test sh.dm.x == [0.0; 0.0; 0.0;;]
        end

        @testset "Repeated particle types" begin
            tp = [:dm => [:id, :pos], :gas => [:id], :dm => [:mass]]
            msg = "the particle type :dm appears more than once in typeprops"
            pcall = read_particles(s, [:dm => [:id, :pos, :mass], :gas => [:id, :pos, :mass]])
            @test_throws msg read_particles(s, tp, CosmoSphere([100.0, 102.0, 100.0], 10.0))
            @test_throws msg read_particles(s, tp, CosmoCuboid([90.0, 92.0, 90.0], [110.0, 112.0, 110.0]))
            @test_throws msg read_particles(s, tp, [5], [100.0, 104.0, 100.0], 3.0)
            @test_throws msg read_particles!(Halo(s, 2), tp)
            @test_throws msg read_particles!(Halo(s, 2), tp, :rvir)
            @test_throws msg read_particles!(Halo(s, 2), tp, CosmoSphere(3.0))
            @test_throws msg read_particles!(Halo(s, 2), pcall, tp)
            @test_throws msg read_particles!(Halo(s, 2), pcall, tp, :rvir)
            @test_throws msg read_particles!(Halo(s, 2), pcall, tp, CosmoSphere(3.0))
        end

        @testset "Sorted particle IDs" begin
            # the IDs of each particle type are sorted, which the readers declare with sorted_ids=true
            pcsorted = filter(p -> sortperm(p.id), pc)
            for H in (Halo, Subhalo),
                args in ((), (nothing, :rvir), (nothing, 3.0), (nothing, CosmoSphere(3.0)))

                (H === Subhalo && args == (nothing, :rvir)) && continue
                @test read_particles!(H(s, 1), pcsorted, args...; sorted_ids=true) ==
                      read_particles!(H(s, 1), pcsorted, args...)
            end
        end

        @testset "Sorting algorithm" begin
            h = read_particles!(Halo(s, 1), typeprops, :rvir; readall=true)
            calls(f) = (alg=CountingSort(Ref(0)); f(alg); alg.calls[])
            @test calls(alg -> read_particles!(Halo(s, 1), typeprops, :rvir; sortalg=alg)) > 0
            @test calls(alg -> read_particles!(Halo(s, 1), typeprops, CosmoSphere(3.0); sortalg=alg)) > 0
            @test calls(alg -> read_particles!(Halo(s, 1), pc; sortalg=alg)) > 0
            @test calls(alg -> read_particles!(Subhalo(s, 1), h; sortalg=alg)) > 0
            # within a radius of a collection, the halo IDs are sorted only to look up sorted particle IDs
            mask = trues(4)
            @test calls(alg -> CRB._mask_ids!(copy(mask), [1, 2, 3, 4], [3, 1], alg)) > 0
            @test calls(alg -> CRB._mask_ids!(copy(mask), [4, 3, 2, 1], [3, 1], alg)) == 0
            @test calls(alg -> CRB._mask_ids!(copy(mask), [1, 2, 3, 4], [1, 3], alg)) == 0
            @test read_particles!(Halo(s, 1), pc; sortalg=CountingSort(Ref(0))).dm.id == [2, 1]
        end

        @testset "Particles read directly for the halo" begin
            sdirect = get_snapshot(mocksim(; halo_particles=true), 3)
            reads = MockSims.HALO_PARTICLE_READS
            # the particles have the same order for the halo and in the snapshot
            for args in ((), (:rvir,), (1.0,), (CosmoSphere(3.0),)), shift_to_center in (false, true)
                reads[] = 0
                h = read_particles!(Halo(sdirect, 1), typeprops, args...; shift_to_center)
                @test reads[] == 1
                expected = if args == (1.0,)
                    # all particles of the halo are read, also outside of the radius
                    read_particles!(Halo(s, 1), typeprops; shift_to_center)
                else
                    read_particles!(Halo(s, 1), typeprops, args...; shift_to_center)
                end
                for type in (:dm, :gas)
                    @test h[type].id == expected[type].id
                    @test h[type].pos == expected[type].pos
                end
                @test h.props[:_origin] == expected.props[:_origin]
            end
            reads[] = 0
            h = read_particles!(Halo(sdirect, 1), typeprops, :rvir; readall=true)
            @test h.dm.id == [2, 1, 3]
            @test iszero(reads[])
            @test read_particles!(Subhalo(sdirect, 2), typeprops).dm.id == [2]
            @test_throws MethodError read_particles!(Halo(sdirect, 1), typeprops; unknown_keyword=true)
        end

        @testset "Units of the halo particles" begin
            s2 = get_snapshot(mocksim(), 2)
            dmpos = [-2.0 4.0; 100.0 100.0; 100.0 100.0]
            gaspos = [1.0; 102.0; 100.0;;]

            for (units, factor) in ((:comoving, 1), (:physical, 1 / (1 + REDSHIFTS[2])))
                h = read_particles!(Halo(s2, 1), typeprops; units)
                @test h.dm.id == [2, 1]
                @test h.dm.pos ≈ dmpos * factor
                @test h.gas.pos ≈ gaspos * factor
            end
            h = read_particles!(Halo(s2, 1), typeprops; units=:comoving, unitful=true)
            @test h.dm.pos ≈ dmpos * u"kpc"
        end
    end

    @testset "Position and ID properties of the reader" begin
        s = get_snapshot(mocksim(), 3)
        typeprops = [:dm => [:id, :pos], :gas => [:id, :pos]]
        pc = read_particles(s)

        @testset "Position property of the reader" begin
            # the positions of this reader are `:x`, the positions mirrored at the box center
            sx = get_snapshot(mocksim(; posprop=:x), 3)
            @test CRB.position_property(s) === :pos
            @test CRB.position_property(sx) === :x
            msg = ":pos is not an identifier of the positions :x of the snapshot"

            sphere = CosmoSphere([100.0, 95.0, 100.0], 3.0)
            @test read_particles(sx, [:dm => [:id, :x]], sphere).dm.id == [5]
            @test read_particles(s, [:dm => [:id]], sphere).dm.id == Int[]
            pcsel = read_particles(sx, [:dm => [:id]], sphere)
            @test pcsel.dm.id == [5]
            @test collect(keys(pcsel.dm)) == [:id]
            @test pcsel.props[:_posprop] === :x
            cuboid = CosmoCuboid([97.0, 93.0, 97.0], [103.0, 97.0, 103.0])
            @test read_particles(sx, [:dm => [:x]], cuboid).dm.x == [100.0; 96.0; 100.0;;]
            @test_throws msg read_particles(sx, [:dm => [:id]], sphere; posprop=:pos)
            @test_throws msg read_particles(sx, [:dm => [:id]], cuboid; posprop=:pos)
            pcsel = read_particles(sx, [:dm => [:x]], [5], [100.0, 95.0, 100.0], 3.0; shift_to_center=true)
            @test pcsel.dm.x == [0.0; 1.0; 0.0;;]
            @test pcsel.props[:_posprop] === :x

            # from the snapshot
            typepropsx = [:dm => [:id, :x], :gas => [:id, :x]]
            h = read_particles!(Halo(sx, 2), typepropsx; shift_to_center=true)
            @test h.dm.x == [0.0; -6.0; 0.0;;]
            @test h.gas.x == [0.0; -4.0; 0.0;;]
            @test h.props[:_posprop] === :x
            h = read_particles!(Halo(sx, 2), typepropsx, 5.0; readall=true, shift_to_center=true)
            @test h.dm.id == [4]
            @test h.gas.id == [8]
            @test h.dm.x == [0.0; -2.0; 0.0;;]
            @test h.props[:_posprop] === :x
            @test h.props[:_origin] == [100.0, 102.0, 100.0]
            @test read_particles!(Halo(s, 2), typeprops, 5.0; readall=true).dm.id == [5, 4]
            h = read_particles!(Halo(sx, 2), [:dm => [:id]], CosmoSphere(3.0); readall=true)
            @test h.dm.id == [4]
            @test collect(keys(h.dm)) == [:id]
            @test read_particles!(Halo(s, 2), [:dm => [:id]], CosmoSphere(3.0); readall=true).dm.id == [5, 4]
            @test_throws msg read_particles!(Halo(sx, 2), typepropsx; posprop=:pos)
            @test_throws msg read_particles!(Halo(sx, 2), typepropsx, 5.0; posprop=:pos)
            @test_throws msg read_particles!(Halo(sx, 2), typepropsx, CosmoSphere(3.0); posprop=:pos)

            # from a collection
            pcx = read_particles(sx, typepropsx)
            @test translate_periodic(pcx, [10.0, 100.0, 100.0]).dm.x[1, :] ==
                  [2.0, 40.0, -4.0, 100.0, -6.0, 100.0]
            @test read_particles!(Halo(sx, 2), pcx; shift_to_center=true).dm.x == [0.0; -6.0; 0.0;;]
            @test read_particles!(Halo(sx, 2), pcx, nothing, 5.0; readall=true).dm.id == [4]
        end

        @testset "ID properties and halo positions of the reader" begin
            # the particle IDs of this reader are `:pid`, the halo IDs `:hid`, and the halo positions `:center`
            sr = get_snapshot(mocksim(; idprop=:pid, halo_posprop=:center, halo_idprop=:hid), 3)
            @test CRB.id_property(s) === :id
            @test CRB.id_property(sr) === :pid
            @test CRB.id_property(sr, Halo) === :hid
            @test CRB.id_property(sr, Subhalo) === :hid
            @test CRB.position_property(sr) === :pos
            @test CRB.position_property(sr, Subhalo) === :center
            @test_throws MethodError CRB.position_property(sr, Int)
            @test_throws MethodError CRB.id_property(sr, Int)

            # from the snapshot
            typepropsr = [:dm => [:pid, :pos], :gas => [:pid, :pos]]
            h = read_particles!(Halo(sr, 1), typepropsr; shift_to_center=true)
            @test h.dm.pid == [2, 1]
            @test h.dm.pos == read_particles!(Halo(s, 1), typeprops; shift_to_center=true).dm.pos
            h = read_particles!(Halo(sr, 1), typepropsr, :rvir; shift_to_center=true)
            @test h.dm.pid == [2, 1]
            @test h.gas.pid == [7]
            @test h.dm.pos == read_particles!(Halo(s, 1), typeprops, :rvir; shift_to_center=true).dm.pos
            @test read_particles!(Halo(sr, 1), [:dm => [:pid]], CosmoSphere(3.0)).dm.pid ==
                  read_particles!(Halo(s, 1), [:dm => [:id]], CosmoSphere(3.0)).dm.id
            @test read_particles(sr, [:dm => [:pid, :pos]], [2, 4], [2.0, 100.0, 100.0], 5.0).dm.pid == [2]

            # from a collection
            pcr = read_particles(sr)
            @test read_particles!(Halo(sr, 1), pcr).dm.pid == [2, 1]
            @test read_particles!(Halo(sr, 1), pcr, nothing, :rvir).dm.pid == [2, 1]
            @test read_particles!(Halo(sr, 1), pcr, nothing, :rvir; readall=true).dm.pid == [2, 1, 3]
            @test read_particles!(Subhalo(sr, 2), read_particles!(Halo(sr, 1), pcr)).dm.pid == [2]
            pcmyid = deepcopy(pc)
            for p in values(pcmyid)
                p.myid = p.id
                delete!(p, :id)
            end
            @test read_particles!(Halo(s, 1), pcmyid; idprop=:myid).dm.myid == [2, 1]
            @test read_particles!(Halo(s, 1), pcmyid, nothing, :rvir; idprop=:myid).dm.myid == [2, 1]

            # halo collections are indexed by the halo ID property
            @test read_prop(Halo(sr, 2), :center) == read_prop(Halo(s, 2), :pos)
            halos = read_halos(sr, [:mvir])
            @test halos.hid == [1, 2, 3]
            @test halos[2] == Halo(sr, 2)
            @test only(read_subhalos(sr, [:center], [2])) == Subhalo(sr, 2)
            @test_throws "creating a Halo requires one of the properties :HaloID, :hid" Halos(sr, :id => [1])[1]
        end

        @testset "Identifiers of the position and ID properties" begin
            # the particle positions and IDs of the mock can also be read as `:Coordinates` and `:ParticleIDs`, and the
            # halo IDs as `:HaloID`
            @test CRB.property_identifiers(s, :pos) == [:Coordinates, :pos]
            @test CRB.property_identifiers(s, :ParticleIDs) == [:ParticleIDs, :id]
            @test CRB.property_identifiers(s, :mass) == [:mass]
            @test CRB.property_identifiers(s, :id, Halo) == [:HaloID, :id]
            @test CRB.property_identifiers(BareSnapshot(baresim(), 1), :pos) == [:pos]
            @test_throws MethodError CRB.property_identifiers(s, :pos, Int)
            typepropsc = [:dm => [:ParticleIDs, :Coordinates], :gas => [:ParticleIDs, :Coordinates]]

            # from the snapshot
            sphere = CosmoSphere([100.0, 103.0, 100.0], 3.0)
            pcsel = read_particles(s, typepropsc, sphere; shift_to_center=true)
            @test pcsel.dm.Coordinates == read_particles(s, typeprops, sphere; shift_to_center=true).dm.pos
            @test collect(keys(pcsel.dm)) == [:ParticleIDs, :Coordinates]
            @test pcsel.props[:_posprop] === :Coordinates
            pcsel = read_particles(s, [:dm => [:mass]], sphere; posprop=:Coordinates)
            @test collect(keys(pcsel.dm)) == [:mass]
            @test length(pcsel.dm.mass) == 2
            @test_throws "the particle types request the positions under different identifiers (:pos, :Coordinates)" read_particles(
                s,
                [:dm => [:pos], :gas => [:Coordinates]],
                sphere,
            )
            @test_throws "the positions are requested as :Coordinates, but the identifier :pos is given" read_particles(
                s,
                typepropsc,
                sphere;
                posprop=:pos,
            )
            pcsel = read_particles(s, typepropsc, [4, 5, 8], [100.0, 102.0, 100.0], 5.0; shift_to_center=true)
            @test pcsel.dm.ParticleIDs == [5, 4]
            @test pcsel.dm.Coordinates == [0.0 0.0; 2.0 -2.0; 0.0 0.0]
            @test collect(keys(pcsel.dm)) == [:ParticleIDs, :Coordinates]
            @test pcsel.props[:_posprop] === :Coordinates
            for args in ((), (:rvir,), (CosmoSphere(3.0),))
                h = read_particles!(Halo(s, 1), typepropsc, args...; shift_to_center=true)
                href = read_particles!(Halo(s, 1), typeprops, args...; shift_to_center=true)
                @test h.dm.Coordinates == href.dm.pos
                @test h.dm.ParticleIDs == href.dm.id
                @test h.props[:_posprop] === :Coordinates
            end
            @test collect(keys(read_particles!(Halo(s, 1), [:dm => [:ParticleIDs]], :rvir).dm)) ==
                  [:ParticleIDs]

            # from a collection
            pcc = read_particles(s, typepropsc)
            centerpos = [10.0, 100.0, 100.0]
            @test translate_periodic(pcc, centerpos).dm.Coordinates ==
                  translate_periodic(pc, centerpos).dm.pos
            @test read_particles!(Halo(s, 1), pcc; shift_to_center=true).dm.Coordinates ==
                  read_particles!(Halo(s, 1), pc; shift_to_center=true).dm.pos
            @test read_particles!(Halo(s, 1), pcc, nothing, :rvir).dm.ParticleIDs == [2, 1]
            translate!(pcc, [1.0, 0.0, 0.0], :Coordinates)
            @test pcc.props[:_posprop] === :Coordinates
            @test pcc.props[:_origin] == [-1.0, 0.0, 0.0]
            pct = translate(pcc, [1.0, 0.0, 0.0])
            @test pct.dm.Coordinates == pcc.dm.Coordinates .+ [1.0, 0.0, 0.0]
            @test pct.props[:_origin] == [-2.0, 0.0, 0.0]
            @test translate!(pct, [-2.0, 0.0, 0.0]).dm.Coordinates == pcc.dm.Coordinates .- [1.0, 0.0, 0.0]
            @test pct.props[:_origin] == [0.0, 0.0, 0.0]
            pct = translate(read_particles(s, [:dm => [:Coordinates]]), [1.0, 0.0, 0.0])
            @test pct.props[:_posprop] === :Coordinates
            @test pct.props[:_origin] == [-1.0, 0.0, 0.0]
            pcm = read_particles(s, [:dm => [:mass]])
            @test translate(pcm, [1.0, 0.0, 0.0]).dm.mass == pcm.dm.mass
            @test !haskey(translate(pcm, [1.0, 0.0, 0.0]).props, :_origin)
            @test translate!(pcm, [1.0, 0.0, 0.0]) === pcm
            @test !haskey(pcm.props, :_origin)
            pcboth = read_particles(s, [:dm => [:id, :pos, :Coordinates]])
            @test_throws "the collection holds the positions under several identifiers (:Coordinates, :pos)" read_particles!(
                Halo(s, 1),
                pcboth,
            )
            @test read_particles!(Halo(s, 1), pcboth; posprop=:pos).dm.id == [2, 1]

            # selections by geometry and IDs use the position and ID properties of the collection
            sphere = CosmoSphere([100.0, 100.0, 100.0], 2.0)
            readsel() = read_particles(
                s,
                [:dm => [:ParticleIDs, :Coordinates]],
                CosmoSphere([100.0, 100.0, 100.0], 10.0),
            )
            pcsel = readsel()
            @test pcsel.dm.ParticleIDs == [5, 4]
            @test pcsel.props[:_idprop] === :ParticleIDs
            @test filter(pcsel, sphere).dm.ParticleIDs == [4]
            @test filter(pcsel; ids=[5]).dm.ParticleIDs == [5]
            @test CosmoParticles.delete(pcsel, sphere).dm.ParticleIDs == [5]
            @test CosmoParticles.delete(pcsel; ids=[5]).dm.ParticleIDs == [4]
            @test filter!(readsel(), sphere).dm.ParticleIDs == [4]
            @test filter!(readsel(); ids=[5]).dm.ParticleIDs == [5]
            @test delete!(readsel(), sphere).dm.ParticleIDs == [5]
            @test delete!(readsel(); ids=[5]).dm.ParticleIDs == [4]
            @test_throws "key :pos not found" filter(pcsel, sphere, :pos)
            @test_throws "key :id not found" filter(pcsel; ids=[5], idprop=:id)
            @test filter(pcc; ids=[5]).dm.ParticleIDs == [5]
            @test filter(pcc, CosmoSphere([101.0, 100.0, 100.0], 2.0)).dm.ParticleIDs == [4]
            @test read_particles!(Halo(s, 1), typepropsc).props[:_idprop] === :ParticleIDs
            @test read_particles!(Halo(s, 1), [:dm => [:mass]]).props[:_idprop] === :id
            @test read_particles!(Halo(s, 1), pcc, nothing, :rvir).props[:_idprop] === :ParticleIDs
            @test_throws "the collection holds the IDs under several identifiers (:ParticleIDs, :id)" filter(
                read_particles(s, [:dm => [:id, :ParticleIDs]]);
                ids=[5],
            )

            # halo collections are indexed by the identifier of the halo IDs they hold
            @test Halos(s, :HaloID => [2, 3])[1] == Halo(s, 2)
            @test read_halos(s, [:HaloID, :mvir])[2] == Halo(s, 2)
            # with several identifiers, the ID property of the reader is used
            @test Halos(s, :id => [1], :HaloID => [2])[1] == Halo(s, 1)
            @test collect(read_halos(s, [:id, :HaloID, :mvir])) == [Halo(s, i) for i in 1:3]
        end
    end

    @testset "Recorded units and frames" begin
        s = get_snapshot(mocksim(), 3)
        typeprops = [:dm => [:id, :pos], :gas => [:id, :pos]]
        pc = read_particles(s)

        @testset "Recorded units" begin
            @test CRB.get_units(pc) == (units=:physical, unitful=false)
            @test CRB.get_units(read_particles(s; units=:sim, unitful=true)) == (units=:sim, unitful=false)
            @test isnothing(CRB.get_units(SimulationParticleCollection(s)))
            @test_throws "invalid units :foo" CRB.record_units!(SimulationParticleCollection(s), :foo, false)
            h = read_particles!(Halo(s, 1), typeprops; units=:comoving, unitful=true)
            @test CRB.get_units(h) == (units=:comoving, unitful=true)
            @test CRB.get_units(read_particles!(Halo(s, 1), typeprops, 10.0; units=:sim)) ==
                  (units=:sim, unitful=false)

            # at z = 1, physical and comoving units differ
            s2 = get_snapshot(mocksim(), 2)
            pccomoving = read_particles(s2; units=:comoving)
            h = read_particles!(Halo(s2, 2), pccomoving, nothing, :rvir; shift_to_center=true)
            @test CRB.get_units(h) == (units=:comoving, unitful=false)
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            @test h.props[:_origin] == [100.0, 102.0, 100.0]
            sh = read_particles!(Subhalo(s2, 3), h)
            @test CRB.get_units(sh) == (units=:comoving, unitful=false)
            @test sh.dm.pos == [0.0; 2.0; 0.0;;]
            @test read_particles!(Halo(s2, 2), pccomoving; units=:comoving).dm.id == [5]

            msg = "the particles were read with units=:comoving, but units=:physical was passed"
            @test_throws msg read_particles!(Halo(s2, 2), pccomoving; units=:physical)
            @test_throws msg read_particles!(Halo(s2, 2), pccomoving, nothing, :rvir; units=:physical)
            @test_throws msg read_particles!(Subhalo(s2, 3), h; units=:physical)
            @test_throws msg translate_periodic(pccomoving, zeros(3); units=:physical)
            msg = "the particles were read with unitful=false, but unitful=true was passed"
            @test_throws msg read_particles!(Halo(s2, 2), pccomoving; unitful=true)
            @test_throws msg translate_periodic_to_center!(copy(pccomoving), zeros(3); unitful=true)
            # unitful is ignored for units=:sim
            pcsim = read_particles(s2; units=:sim)
            @test read_particles!(Halo(s2, 2), pcsim; unitful=true).dm.id == [5]

            # the box length in simulation units is 100
            pcsim = read_particles(s, :dm, :pos; units=:sim)
            @test translate_periodic(pcsim, [10.0, 50.0, 50.0]).dm.pos_x ==
                  [-1.0, -20.0, 2.0, 50.0, 3.0, 50.0]
            @test translate_periodic!(copy(pcsim), [10.0, 50.0, 50.0]).dm.pos_x ==
                  [-1.0, -20.0, 2.0, 50.0, 3.0, 50.0]

            # collections without recorded units use the keyword arguments
            pcplain = SimulationParticleCollection(s, values(read_particles(s; units=:sim))...)
            @test translate_periodic(pcplain, [10.0, 50.0, 50.0]).dm.pos_x ==
                  [99.0, 80.0, 2.0, 50.0, 3.0, 50.0]
            @test translate_periodic(pcplain, [10.0, 50.0, 50.0]; units=:sim).dm.pos_x ==
                  [-1.0, -20.0, 2.0, 50.0, 3.0, 50.0]
            h = read_particles!(Halo(s, 2), pcplain; units=:sim)
            @test CRB.get_units(h) == (units=:sim, unitful=false)
        end

        @testset "Recorded frames" begin
            # positions relative to the center of the sphere
            center = [100.0, 100.0, 100.0]
            pcshift = read_particles(s, typeprops, CosmoSphere(center, 10.0); shift_to_center=true)
            @test pcshift.props[:_origin] == center
            @test isnothing(read_particles(s, typeprops, CosmoSphere(center, 10.0)).props[:_origin])
            @test read_particles(s, typeprops, CosmoCube(center, 10.0); shift_to_center=true).props[:_origin] ==
                  center
            pcids = read_particles(s, typeprops, [5, 8], center, 10.0; shift_to_center=true)
            @test pcids.props[:_origin] == center
            @test pcids.dm.pos == [0.0; 4.0; 0.0;;]

            h = read_particles!(Halo(s, 2), pcshift)
            @test h.dm.pos == [0.0; 4.0; 0.0;;]
            @test h.props[:_origin] == center
            h = read_particles!(Halo(s, 2), pcshift; shift_to_center=true)
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            @test h.props[:_origin] == [100.0, 102.0, 100.0]
            h = read_particles!(Halo(s, 2), pcshift, nothing, :rvir; shift_to_center=true)
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            @test h.gas.pos == [0.0; 0.0; 0.0;;]
            @test h.props[:_origin] == [100.0, 102.0, 100.0]
            h = read_particles!(Halo(s, 2), pcshift, nothing, CosmoSphere(1.0))
            @test h.gas.id == [8]
            @test h.gas.pos == [0.0; 2.0; 0.0;;]

            # the translations to a center move the origin of the frame
            pc2 = translate_periodic_to_center(pc, center)
            @test pc2.props[:_origin] == center
            @test !haskey(pc.props, :_origin)
            translate_periodic_to_center!(pc2, [0.0, 2.0, 0.0])
            @test pc2.props[:_origin] == [100.0, 102.0, 100.0]
            h = read_particles!(Halo(s, 2), pc2)
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            nonperiodic = get_snapshot(mocksim(; periodic=false), 3)
            pc3 = translate_periodic_to_center(read_particles(nonperiodic), center)
            @test pc3.props[:_origin] == center
            @test read_particles!(Halo(nonperiodic, 2), pc3; shift_to_center=true).dm.pos == [0.0; 2.0; 0.0;;]

            # translations of the position property move the origin
            pct = translate(pc, [-100.0, -102.0, -100.0])
            @test pct.props[:_origin] == [100.0, 102.0, 100.0]
            @test !haskey(pc.props, :_origin)
            @test read_particles!(Halo(s, 2), pct).dm.pos == [0.0; 2.0; 0.0;;]
            translate!(pct, [0.0, 2.0, 0.0], :pos)
            @test pct.props[:_origin] == [100.0, 100.0, 100.0]
            @test translate!(deepcopy(pct), [1.0, 0.0, 0.0]).props[:_origin] == [99.0, 100.0, 100.0]
            @test translate(pct, [1.0, 0.0, 0.0], :pos).props[:_origin] == [99.0, 100.0, 100.0]
            @test read_particles!(Halo(s, 2), pct; shift_to_center=true).dm.pos == [0.0; 2.0; 0.0;;]
            # translations of other properties do not
            pcv = SimulationParticleCollection(
                s,
                Particles(:dm, :id => [1], :pos => zeros(3, 1), :x => zeros(3, 1)),
            )
            @test !haskey(translate(pcv, ones(3), :x).props, :_origin)
            @test !haskey(translate!(pcv, ones(3), :x).props, :_origin)
            @test !haskey(translate(pcv, zeros(3)).props, :_origin)

            # halo 2 lies at the border of the region around [0, 2, 0] that the box is wrapped to
            pcw = translate_periodic_to_center(pc, [0.0, 2.0, 0.0])
            h = read_particles!(Halo(s, 2), pcw; shift_to_center=true)
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            @test h.gas.pos == [0.0; 0.0; 0.0;;]
            @test read_particles!(Halo(s, 2), pcw).dm.pos == [100.0; 102.0; 100.0;;]
            h = read_particles!(Halo(s, 2), pcw, nothing, :rvir; shift_to_center=true)
            @test h.dm.id == [5]
            @test h.dm.pos == [0.0; 2.0; 0.0;;]
            @test read_particles!(Halo(s, 2), pcw, nothing, CosmoSphere(3.0)).dm.pos ==
                  [100.0; 102.0; 100.0;;]
            msg = "shift_to_center=true requires the position property :pos, but no particle type has it"
            pcmass = read_particles(
                s,
                [:dm => [:id, :pos, :mass]],
                CosmoSphere(center, 10.0);
                shift_to_center=true,
            )
            delete!(pcmass.dm, :pos)
            @test read_particles!(Halo(s, 2), pcmass).dm.id == [5]
            @test_throws msg read_particles!(Halo(s, 2), pcmass; shift_to_center=true)

            # the origin refers to one position property
            pcx = read_particles(s, typeprops, CosmoSphere(center, 10.0); shift_to_center=true)
            for p in values(pcx)
                p.x = p.pos
            end
            msg = "the frame of the positions of the particle collection refers to the position property :pos, not to :x"
            @test_throws msg read_particles!(Halo(s, 2), pcx; posprop=:x)
            @test_throws msg read_particles!(Halo(s, 2), pcx, nothing, :rvir; posprop=:x)
            h = read_particles!(Halo(s, 2), typeprops, CosmoSphere(8.0); shift_to_center=true)
            @test h.props[:_posprop] === :pos

            # positions wrapped around a center that is not the center of the box; halo 3 is at x = 160 and
            # particle 6 is wrapped to x = -40
            pcbox = read_particles(s, typeprops)
            wrapcenter = [40.0, 40.0, 40.0]
            pcw = translate_periodic(pcbox, wrapcenter)
            @test pcw.props[:_wrapcenter] == wrapcenter
            @test pcw.dm.pos[:, pcw.dm.id .== 6] == [-40.0; 40.0; 40.0;;]
            @test read_particles!(Halo(s, 3), pcbox, nothing, :rvir).dm.id == [6]
            @test read_particles!(Halo(s, 3), pcw, nothing, :rvir).dm.id == [6]
            @test read_particles!(Halo(s, 3), pcw).dm.pos == [-40.0; 40.0; 40.0;;]
            @test read_particles!(Halo(s, 3), pcw; shift_to_center=true).dm.pos == [0.0; 0.0; 0.0;;]
            @test translate_periodic(pcbox, wrapcenter, 2BOX).props[:_wrapcenter] == wrapcenter
            @test translate_periodic!(read_particles(s, typeprops), wrapcenter).props[:_wrapcenter] ==
                  wrapcenter
            @test translate_periodic!(read_particles(s, typeprops), wrapcenter, 2BOX).props[:_wrapcenter] ==
                  wrapcenter
            @test !haskey(
                translate_periodic(read_particles(s, [:dm => [:mass]]), wrapcenter, 2BOX).props,
                :_wrapcenter,
            )

            # a volume read is wrapped around the center of the volume
            cuboid = CosmoCuboid([-60.0, 0.0, 0.0], [140.0, 80.0, 80.0])
            pcv = read_particles(s, typeprops, cuboid)
            @test pcv.props[:_wrapcenter] == wrapcenter
            @test isnothing(pcv.props[:_origin])
            hv = read_particles!(Halo(s, 3), pcv, nothing, :rvir)
            @test hv.dm.id == [6]
            @test hv.dm.pos == [-40.0; 40.0; 40.0;;]
            @test hv.props[:_wrapcenter] == [-40.0, 40.0, 40.0]
            pcv = read_particles(s, typeprops, cuboid; shift_to_center=true)
            @test pcv.props[:_wrapcenter] == wrapcenter
            @test pcv.props[:_origin] == wrapcenter
            @test read_particles!(Halo(s, 3), pcv, nothing, :rvir; shift_to_center=true).dm.pos ==
                  [0.0; 0.0; 0.0;;]
            @test read_particles(s, typeprops, [6], [-40.0, 40.0, 40.0], 5.0).props[:_wrapcenter] ==
                  [-40.0, 40.0, 40.0]

            # a halo read from the snapshot is wrapped around its center
            @test read_particles!(Halo(s, 3), typeprops).props[:_wrapcenter] == [160.0, 40.0, 40.0]
            @test read_particles!(Halo(s, 3), typeprops, :rvir).props[:_wrapcenter] == [160.0, 40.0, 40.0]

            # a halo without a recorded wrap center is wrapped around its center, also with a recorded origin
            s2 = get_snapshot(mocksim(), 2)
            hbox = Halo(s2, 1)
            copy!(hbox, filter(read_particles(s2, typeprops); ids=[1, 2, 7]))
            CRB.record_units!(hbox, :physical, false)
            hshifted = translate(hbox, -[1.0, 50.0, 50.0])
            @test !haskey(hshifted.props, :_wrapcenter)
            @test sort(read_particles!(Subhalo(s2, 1), hshifted, typeprops, 4.0).dm.id) ==
                  sort(read_particles!(Subhalo(s2, 1), hbox, typeprops, 4.0).dm.id) ==
                  [1, 2]
        end

        @testset "Center of a halo" begin
            pos = [100.0, 102.0, 100.0]
            for (h, id, center) in ((Halo(s, 2), 2, pos), (Subhalo(s, 1), 1, read_prop(Subhalo(s, 1), :pos)))
                @test_throws "units of the particles of the halo are not recorded" CRB.get_center(h)
                for units in (:physical, :comoving, :sim), unitful in (false, true)
                    read_particles!(h, typeprops; units, unitful)
                    @test CRB.get_center(h) == read_prop(h, :pos; units, unitful)
                    read_particles!(h, typeprops; units, unitful, shift_to_center=true)
                    @test iszero(CRB.get_center(h))
                    @test eltype(CRB.get_center(h)) == eltype(h.dm.pos)
                end
            end

            # positions relative to another origin and translated positions
            pcshift =
                read_particles(s, typeprops, CosmoSphere([100.0, 100.0, 100.0], 10.0); shift_to_center=true)
            h = read_particles!(Halo(s, 2), pcshift)
            @test CRB.get_center(h) == [0.0, 2.0, 0.0]
            @test CRB.get_center(h; posprop=:pos) == [0.0, 2.0, 0.0]
            translate!(h, [1.0, 0.0, 0.0])
            @test CRB.get_center(h) == [1.0, 2.0, 0.0]

            # positions wrapped around another center
            pcw = translate_periodic(read_particles(s, typeprops), [40.0, 40.0, 40.0])
            @test CRB.get_center(read_particles!(Halo(s, 3), pcw)) == [-40.0, 40.0, 40.0]

            @test_throws "refers to the position property :pos, not to :x" CRB.get_center(h; posprop=:x)
            rotate!(h, [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0])
            @test_throws "have been rotated, so their location in the simulation box is unknown and the center of the halo cannot be determined" CRB.get_center(
                h,
            )
        end

        @testset "Rotated positions" begin
            R = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
            readmsg = "the positions of the particle collection have been rotated, so their location in the simulation box is unknown and halo particles cannot be read from it"
            periodicmsg = "the positions of the particle collection have been rotated, so their location in the simulation box is unknown and it cannot be translated periodically"
            tp = [:dm => [:id, :pos, :mass], :gas => [:id, :pos]]
            pcs = read_particles(s, tp, CosmoSphere([100.0, 100.0, 100.0], 20.0); shift_to_center=true)
            @test read_particles!(Halo(s, 2), pcs, :rvir).dm.id == [5]

            pcr = rotate(pcs, R)
            @test pcr.props[:_origin] === :rotated
            @test pcs.props[:_origin] == [100.0, 100.0, 100.0]
            @test pcr.dm.pos == R * pcs.dm.pos
            @test_throws readmsg read_particles!(Halo(s, 2), pcr, :rvir)
            @test_throws readmsg read_particles!(Halo(s, 2), pcr)
            @test_throws periodicmsg translate_periodic(pcr, [0.0, 0.0, 0.0])
            @test_throws periodicmsg translate_periodic!(pcr, [0.0, 0.0, 0.0])
            @test_throws periodicmsg translate_periodic_to_center(pcr, [0.0, 0.0, 0.0])
            @test_throws periodicmsg translate_periodic_to_center!(pcr, [0.0, 0.0, 0.0])
            @test translate(pcr, [1.0, 0.0, 0.0]).props[:_origin] === :rotated
            @test rotate(pcs, R, :pos).props[:_origin] === :rotated
            pcv = read_particles(s, tp, CosmoSphere([100.0, 100.0, 100.0], 20.0); shift_to_center=true)
            pcv.dm.vel = ones(3, length(pcv.dm.id))
            @test rotate(pcv, R, [:vel]).props[:_origin] == [100.0, 100.0, 100.0]
            @test rotate(pcv, R).props[:_origin] === :rotated

            pcr = copy(pcs)
            rotate!(pcr, R)
            @test pcr.props[:_origin] === :rotated
            @test_throws readmsg read_particles!(Halo(s, 2), pcr, :rvir)
            h = read_particles!(Halo(s, 2), tp)
            rotate!(h, R, [:pos])
            @test_throws readmsg read_particles!(Subhalo(s, 2), h)

            # without properties, the position property is rotated
            pcc = read_particles(s, [:dm => [:Coordinates]])
            @test rotate(pcc, R).dm.Coordinates == R * pcc.dm.Coordinates
            @test rotate(pcc, R).props[:_origin] === :rotated
            pcm = read_particles(s, [:dm => [:mass]])
            @test rotate(pcm, R).dm.mass == pcm.dm.mass
            @test !haskey(rotate(pcm, R).props, :_origin)

            # without properties, the velocity property of the reader is rotated
            sv = get_snapshot(mocksim(; velprop=:v), 2)
            v = [1.0 0.0; 0.0 1.0; 0.0 0.0]
            pcv = SimulationParticleCollection(sv, :dm => Particles(:dm, :v => v, :vel => v))
            @test rotate(pcv, R).dm.v == R * v
            @test rotate(pcv, R).dm.vel == v
            @test rotate!(deepcopy(pcv), R).dm.v == R * v
            @test rotate(SimulationParticleCollection(s, :dm => Particles(:dm, :vel => v)), R).dm.vel == R * v
            # the identifier of the velocities that the collection holds is rotated
            pcvel = SimulationParticleCollection(s, :dm => Particles(:dm, :Velocities => v))
            @test rotate(pcvel, R).dm.Velocities == R * v
            @test rotate!(deepcopy(pcvel), R).dm.Velocities == R * v
            pcboth = SimulationParticleCollection(s, :dm => Particles(:dm, :Velocities => v, :vel => v))
            msg = "the collection holds the velocities under several identifiers (:Velocities, :vel), so the one to use has to be given"
            @test_throws msg rotate(pcboth, R)
        end
    end

    @testset "Halo properties and relations" begin
        s = get_snapshot(mocksim(), 3)
        hs = read_halos(s, [:pos, :rvir])
        @test length(hs) == 3
        @test hs.rvir == [10.0, 8.0, 4.0]
        @test hs[2] == Halo(s, 2)
        @test hs[end] == Halo(s, 3)
        @test collect(hs) == [Halo(s, 1), Halo(s, 2), Halo(s, 3)]
        @test read_subhalos(s, [:msub], [2, 3]).id == [2, 3]
        @test read_halos(s, :rvir) == read_halos(s, [:rvir])
        @test read_halos(s, :rvir, [2]; units=:sim).rvir == [4.0]
        @test read_subhalos(s, :msub) == read_subhalos(s, [:msub])
        @test read_subhalos(s, :msub, [1, 3]).msub == [4.0, 3.0]

        # read_prop stores the value in simulation units in halo.props and returns a copy of it
        h = Halo(s, 1)
        pos = read_prop(h, :pos; units=:sim)
        @test h.props[:pos] == [1.0, 50.0, 50.0]
        pos[1] = -1.0
        @test read_prop(h, :pos; units=:sim) == [1.0, 50.0, 50.0]
        @test get_snapshot(hs) === s
        @test redshift(hs) == REDSHIFTS[3]

        h = Halo(s, 1)
        @test CRB.get_id(h) == 1
        @test read_prop(h, :rvir) == 10.0
        @test read_prop(h, :rvir; units=:sim) == 5.0
        @test read_prop(h, :rvir; unitful=true) == 10.0u"kpc"
        @test read_prop(Halo(get_snapshot(mocksim(), 2), 1), :rvir) == 5.0
        h.props[:rvir] = 7.0
        @test read_prop(h, :rvir; units=:sim) == 7.0
        # the reader's method takes no keyword arguments
        @test_throws MethodError read_prop(Halo(s, 1), :mvir; verbose=true)

        @test get_subhalos(Halo(s, 1)) == [Subhalo(s, 1), Subhalo(s, 2)]
        @test get_halo(Subhalo(s, 2)) == Halo(s, 1)
        @test get_main_subhalo(Halo(s, 2)) == Subhalo(s, 3)
        @test get_main_subhalo(Halo(s, 3)) === nothing
        @test is_main_subhalo(Subhalo(s, 1))
        @test !is_main_subhalo(Subhalo(s, 2))
        @test get_parent_subhalo(Subhalo(s, 2)) === nothing

        @test has_prop(Halo(s, 1), :mvir)
        @test !has_prop(Halo(s, 1), :msub)
        @test has_prop(Subhalo(s, 1), :msub)
    end

    @testset "Merger trees" begin
        sim = mocksim()
        s1, s2, s3 = get_snapshot.(sim, 1:3)
        sub(s, id) = Subhalo(s, id)

        @test first_progenitor(sub(s3, 1)) == sub(s2, 1)
        @test first_progenitor(sub(s1, 1)) === nothing
        @test descendant(sub(s1, 1)) == sub(s2, 1)
        @test next_progenitor_sibling(sub(s2, 1)) == sub(s2, 2)
        @test next_progenitor_sibling(sub(s2, 2)) === nothing
        @test first_progenitor_sibling(sub(s2, 2)) == sub(s2, 1)
        @test prev_progenitor_sibling(sub(s2, 2)) == sub(s2, 1)
        @test prev_progenitor_sibling(sub(s2, 1)) === nothing
        @test prev_progenitor_sibling(sub(s1, 3)) == sub(s1, 2)
        @test collect(direct_progenitors(sub(s2, 1))) == [sub(s1, 1), sub(s1, 2), sub(s1, 3)]

        @test collect(first_progenitors(sub(s3, 1))) == [sub(s2, 1), sub(s1, 1)]
        @test collect(first_progenitors_and_self(sub(s3, 1))) == [sub(s3, 1), sub(s2, 1), sub(s1, 1)]
        @test collect(descendants(sub(s1, 1))) == [sub(s2, 1), sub(s3, 1)]
        @test collect(descendants_and_self(sub(s1, 1))) == [sub(s1, 1), sub(s2, 1), sub(s3, 1)]
        @test collect(direct_progenitors(sub(s3, 1))) == [sub(s2, 1), sub(s2, 2)]
        @test collect(progenitor_siblings(sub(s2, 1))) == [sub(s2, 2)]
        @test collect(progenitor_siblings(sub(s1, 1))) == [sub(s1, 2), sub(s1, 3)]
        @test collect(progenitor_siblings(sub(s1, 2))) == [sub(s1, 3)]
        @test isempty(progenitor_siblings(sub(s1, 3)))
        @test isempty(progenitor_siblings(sub(s3, 1)))

        @test first_progenitor(Halo(s3, 1)) == Halo(s2, 1)
        @test collect(descendants(Halo(s1, 1))) == [Halo(s2, 1), Halo(s3, 1)]

        @test first_progenitor_at(sub(s3, 1), 1.9) == sub(s1, 1)
        @test first_progenitor_at(sub(s3, 1), 0.9) == sub(s2, 1)
        @test first_progenitor_at(sub(s3, 1); snapshotid=1) == sub(s1, 1)
        @test first_progenitor_at(sub(s3, 1), s2) == sub(s2, 1)
        @test descendant_at(sub(s1, 1), 0.1) == sub(s3, 1)
        @test descendant_at(sub(s1, 1); snapshotid=2) == sub(s2, 1)
        @test descendant_at(Halo(s1, 1), s3) == Halo(s3, 1)
        # the halo itself is at its own snapshot
        @test first_progenitor_at(sub(s2, 1), 1.0) == sub(s2, 1)
        @test first_progenitor_at(sub(s2, 1), s2) == sub(s2, 1)
        @test first_progenitor_at(sub(s2, 1); snapshotid=2) == sub(s2, 1)
        @test descendant_at(sub(s2, 1), 1.0) == sub(s2, 1)
        @test descendant_at(sub(s2, 1), s2) == sub(s2, 1)
        @test descendant_at(sub(s2, 1); snapshotid=2) == sub(s2, 1)
        @test first_progenitor_at(get_tree_node(sub(s2, 1)), s2) == get_tree_node(sub(s2, 1))
        @test descendant_at(Halo(s2, 1), s2) == Halo(s2, 1)

        node = get_tree_node(sub(s3, 1))
        @test node isa MockNode
        @test get_tree_node(Halo(s3, 1)) == node
        @test get_snapshot(node) == s3
        @test get_subhalo(node) == sub(s3, 1)
        @test get_halo(node) == Halo(s3, 1)
        @test has_prop(node, :msub)
        @test read_prop(node, :msub) == 4.0
        # the iterators are shown as the calls that create them
        subz0 = Subhalo(get_last_snapshot(mocksim()), 1)
        for f in (
            first_progenitors,
            first_progenitors_and_self,
            descendants,
            descendants_and_self,
            direct_progenitors,
            progenitor_siblings,
        )
            @test repr(f(subz0)) == "$f(Subhalo 1 at z = 0.0 in Box)"
            @test repr(f(get_tree_node(subz0))) == "$f($(repr(get_tree_node(subz0))))"
        end
        @test repr(first_progenitors(Halo(get_last_snapshot(mocksim()), 1))) ==
              "first_progenitors(Halo 1 at z = 0.0 in Box)"
        # the main branch runs from the earliest first progenitor to the latest descendant
        sub2 = Subhalo(get_snapshot(mocksim(), 2), 1)
        @test main_branch(sub2) == [Subhalo(get_snapshot(mocksim(), i), 1) for i in 1:3]
        @test main_branch(get_tree_node(sub2)) == get_tree_node.(main_branch(sub2))
        @test main_branch(sub2) isa Vector{typeof(sub2)}
        # a node that its descendant does not have as progenitor makes the merger tree inconsistent
        st = get_snapshot(mocksim(; defect=:tree_siblings), 1)
        nodet = get_tree_node(Subhalo(st, 2))
        @test_throws ErrorException(
            "inconsistent merger tree at $(repr(nodet)): the halo is not a progenitor of its descendant",
        ) prev_progenitor_sibling(Subhalo(st, 2))
        # a descendant without a first progenitor makes the merger tree inconsistent
        sf = get_snapshot(mocksim(; defect=:no_first_progenitor), 1)
        nodef = get_tree_node(Subhalo(sf, 2))
        for f in (first_progenitor_sibling, prev_progenitor_sibling)
            @test_throws ErrorException(
                "inconsistent merger tree at $(repr(nodef)): the descendant of the halo has no progenitors",
            ) f(Subhalo(sf, 2))
        end
        # merger tree nodes can hold properties that subhalos lack
        @test has_prop(node, :SubhaloMass) && !has_prop(get_subhalo(node), :SubhaloMass)
        @test read_prop(node, :SubhaloMass) == 4.0
        # renamed halo properties
        sr = get_snapshot(mocksim(; halo_posprop=:center), 3)
        noder = get_tree_node(sub(sr, 1))
        @test has_prop(noder, :center) && !has_prop(noder, :pos)
        for kwargs in ((; units=:comoving), (; unitful=true))
            @test read_prop(noder, :center; kwargs...) == read_prop(sub(sr, 1), :center; kwargs...)
        end
        @test read_prop(node, :msub; units=:sim) == 2.0
        @test read_prop(node, :msub; unitful=true) == 4.0u"Msun"
        @test get_tree(sub(s3, 1)) == get_tree(sim)
        @test get_simulation(get_tree(sim)) === sim
        @test get_tree(node) == get_tree(sim)
        @test Base.broadcastable(get_tree(sim))[] == get_tree(sim)
        @test Base.broadcastable(node)[] === node
        @test get_subhalo.(node) == sub(s3, 1)
        @test eltype(first_progenitors(node)) === typeof(node)
        @test eltype(descendants(node)) === typeof(node)
        @test eltype(direct_progenitors(node)) === typeof(node)

        @testset "Missing relations" begin
            @test first_progenitor_at(sub(s2, 2); snapshotid=1) === nothing
            @test descendant_at(sub(s3, 1); snapshotid=2) === nothing
            @test descendant_at(Halo(s2, 1), s1) === nothing
            # redshifts in the other direction of the tree
            @test first_progenitor_at(sub(s2, 1), 0.0) === nothing
            @test descendant_at(sub(s2, 1), 5.0) === nothing
            @test first_progenitor_at(get_tree_node(sub(s2, 1)), 0.5) === nothing
            @test first_progenitor_sibling(sub(s3, 1)) === nothing
            @test prev_progenitor_sibling(sub(s3, 1)) === nothing
            @test first_progenitor_sibling(get_tree_node(sub(s3, 1))) === nothing
        end

        @testset "Nodes and keyword arguments" begin
            node = get_tree_node(sub(s3, 1))
            @test first_progenitor_at(node, 0.9) == get_tree_node(sub(s2, 1))
            @test first_progenitor_at(node, s1) == get_tree_node(sub(s1, 1))
            @test descendant_at(get_tree_node(sub(s1, 1)), 0.1) == node
            @test descendant_at(get_tree_node(sub(s1, 1)); snapshotid=3) == node
            @test descendant_at(get_tree_node(sub(s1, 1)), s3) == node
            @test first_progenitor_at(sub(s3, 1), 0.9; verbose=true) == sub(s2, 1)
            @test first_progenitor_at(sub(s3, 1); snapshotid=1, verbose=true) == sub(s1, 1)
            @test descendant_at(sub(s1, 1), s3; verbose=true) == sub(s3, 1)
            @test first_progenitor(sub(s3, 1); verbose=true) == sub(s2, 1)
            @test get_tree_node(sub(s3, 1); verbose=true) == node
        end

        @testset "Type stability of the iterators" begin
            # the relations of the mock nodes are inferred as Union{Nothing,MockNode}
            node = get_tree_node(sub(s2, 1))
            N = typeof(node)
            S = typeof(sub(s2, 1))
            for (f, n) in [
                (first_progenitors, 1),
                (first_progenitors_and_self, 2),
                (descendants, 1),
                (descendants_and_self, 2),
                (direct_progenitors, 3),
                (progenitor_siblings, 1),
            ]
                it = f(node)
                @test eltype(it) == N
                @test Base.infer_return_type(iterate, (typeof(it),)) <: Union{Nothing,Tuple{N,N}}
                @test Base.infer_return_type(iterate, (typeof(it), N)) <: Union{Nothing,Tuple{N,N}}
                @test length(collect(it)) == n
                hit = f(sub(s2, 1))
                @test Base.infer_return_type(iterate, (typeof(hit),)) <: Union{Nothing,Tuple{S,N}}
                @test Base.infer_return_type(iterate, (typeof(hit), N)) <: Union{Nothing,Tuple{S,N}}
                @test length(collect(hit)) == n
            end
        end

        @testset "Without merger tree or subhalos" begin
            bare = baresim()
            @test_throws "the simulation has no merger tree" get_tree(bare; verbose=true)
            @test_throws "the simulation has no merger tree" get_tree_node(Subhalo(BareSnapshot(bare, 1), 1))
            @test_throws "halo 3 has no subhalos and so no node in the merger tree" get_tree_node(Halo(s3, 3))
            @test_throws "halo 3 has no subhalos" first_progenitor(Halo(s3, 3))
            @test_throws "the simulation has no merger tree" has_tree_node(Subhalo(BareSnapshot(bare, 1), 1))
        end

        @testset "has_tree_node" begin
            tree = get_tree(sim)
            @test has_tree_node(sub(s3, 1)) === true
            @test has_tree_node(sub(s3, 1); verbose=true)
            @test has_tree_node(tree, sub(s3, 1))
            @test has_tree_node(sub(s3, 100)) === false
            @test_throws "subhalo 100 is not in the merger tree" get_tree_node(sub(s3, 100))
            @test has_tree_node(Halo(s3, 1)) && has_tree_node(tree, Halo(s3, 1))
            @test has_tree_node(Halo(s3, 3)) === false
        end

        @testset "SimulationMergerTreeNode" begin
            wsim = mocksim(; wrapped=true)
            w1, w2, w3 = get_snapshot.(wsim, 1:3)
            tree = get_tree(wsim)
            treenode(s) = get_tree_node(tree, s)
            node = treenode(sub(w2, 1))
            @test node isa CRB.SimulationMergerTreeNode{<:WrappedMockTree,InnerNode}
            @test node.node == InnerNode(2, 1)
            @test get_snapshotid(node) == 2
            @test get_snapshot(node) == w2
            @test get_subhalo(node) == sub(w2, 1)
            @test get_halo(node) == Halo(w2, 1)
            @test get_tree(node) === tree
            @test read_prop(node, :SubhaloMass) == read_prop(sub(w2, 1), :msub)
            @test get_snapshotid(get_tree_node(sub(s3, 1))) == 3
            # the properties of the wrapped node are properties of the node, besides its fields tree and node
            @test (node.snapshotid, node.subid) == (2, 1)
            @test node.tree === tree && node.node === InnerNode(2, 1)
            @test propertynames(node) == (:tree, :node, :snapshotid, :subid)
            @test hasproperty(node, :subid) && !hasproperty(node, :mvir)
            @test_throws FieldError node.mvir
            @test Base.infer_return_type(n -> n.subid, (typeof(node),)) === Int
            @test Base.infer_return_type(n -> n.node, (typeof(node),)) === InnerNode

            # the nodes in the tree are the wrapped nodes in the tree of the wrapped node
            treenodes = nodes_in_tree(node)
            @test treenodes isa AbstractVector{typeof(node)}
            @test isconcretetype(Base.infer_return_type(nodes_in_tree, (typeof(node),)))
            @test treenodes == [CRB.SimulationMergerTreeNode(tree, n) for n in nodes_in_tree(node.node)]
            @test length(treenodes) == 6 && all(n -> get_tree(n) === tree, treenodes)
            @test_throws BoundsError treenodes[0]
            @test read_prop(treenodes, :SubhaloMass) == [read_prop(n, :SubhaloMass) for n in treenodes]
            # vectors of wrapped nodes keep their axes, and other collections are collected into a vector
            offset = CRB._wrap_nodes(node, OffsetVector([InnerNode(2, 1), InnerNode(2, 2)], -3))
            @test axes(offset) == (-2:-1,) && offset[-1] == treenode(sub(w2, 2))
            @test CRB._wrap_nodes(node, (InnerNode(2, 1), InnerNode(2, 2))) ==
                  treenode.([sub(w2, 1), sub(w2, 2)])

            # the relations are those of the wrapped nodes, with the same tree
            wrap(n) = isnothing(n) ? nothing : CRB.SimulationMergerTreeNode(tree, n)
            for f in (
                    first_progenitor,
                    descendant,
                    next_progenitor_sibling,
                    first_progenitor_sibling,
                    prev_progenitor_sibling,
                    first_halo_in_fof,
                    next_halo_in_fof,
                    prev_halo_in_fof,
                ),
                (snapshotid, subid) in ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1))

                n = treenode(sub(get_snapshot(wsim, snapshotid), subid))
                @test f(n) == wrap(f(n.node))
                @test isnothing(f(n)) || get_tree(f(n)) === tree
            end
            @test collect(halos_in_fof(treenode(sub(w1, 2)))) == treenode.([sub(w1, 1), sub(w1, 2)])
            @test collect(halos_in_fof(treenode(sub(w1, 3)))) == [treenode(sub(w1, 3))]
            # the subhalos are related as in the merger tree of the same relations without wrapped nodes
            for (snapshotid, subid) in ((1, 1), (2, 2), (3, 1)),
                f in (first_progenitors_and_self, descendants, direct_progenitors)

                ids(nodes) = [(get_snapshotid(n), get_subhalo(n).id) for n in nodes]
                wrapped = f(treenode(sub(get_snapshot(wsim, snapshotid), subid)))
                @test ids(wrapped) == ids(f(get_tree_node(sub(get_snapshot(sim, snapshotid), subid))))
            end

            # nodes are equal if their trees are identical and their wrapped nodes are equal
            @test treenode(sub(w2, 1)) == node
            @test hash(treenode(sub(w2, 1))) == hash(node)
            @test node != treenode(sub(w2, 2))
            other = get_tree(mocksim(; wrapped=true, extraprop=true))
            @test typeof(other) === typeof(tree) && other !== tree
            @test get_tree_node(other, sub(w2, 1)) != node
            @test length(Set([node, treenode(sub(w2, 1)), treenode(sub(w2, 2))])) == 2

            # the nodes at a snapshot are found by their snapshot IDs
            @test first_progenitor_at(treenode(sub(w3, 1)); snapshotid=1) == treenode(sub(w1, 1))
            @test descendant_at(treenode(sub(w1, 2)); snapshotid=3) == treenode(sub(w3, 1))
            @test first_progenitor_at(treenode(sub(w2, 2)); snapshotid=1) === nothing
            @test first_progenitor_at(sub(w3, 1), w2) == sub(w2, 1)
            @test_throws "snapshot 4 does not exist" first_progenitor_at(node; snapshotid=4)
            @test_throws "snapshot 4 does not exist" descendant_at(get_tree_node(sub(s1, 1)); snapshotid=4)

            @test repr(node) == "SimulationMergerTreeNode($(repr(InnerNode(2, 1))))"
            @test repr(MIME("text/plain"), node) == "Merger tree node at z = 1.0 in Box"
        end

        @testset "Properties of several nodes" begin
            for treesim in (sim, mocksim(; wrapped=true))
                last = get_snapshot(treesim, 3)
                # nodes of all snapshots, not ordered by snapshot
                nodes = [
                    get_tree_node(Subhalo(get_snapshot(treesim, s), i)) for
                    (s, i) in ((2, 2), (1, 1), (3, 1), (1, 3), (2, 1))
                ]
                for units in (:sim, :physical, :comoving), unitful in (false, true)
                    vals = read_prop(nodes, :msub; units, unitful)
                    @test vals == [read_prop(n, :msub; units, unitful) for n in nodes]
                    @test isconcretetype(eltype(vals))
                    # vector properties are returned with one column per node
                    pos = read_prop(nodes, :pos; units, unitful)
                    @test pos == reduce(hcat, [read_prop(n, :pos; units, unitful) for n in nodes])
                    @test isconcretetype(eltype(pos))
                end
                @test CRB.read_prop_simunits(nodes, :msub) ==
                      [CRB.read_prop_simunits(n, :msub) for n in nodes]
                @test CRB.read_prop_simunits(nodes, :pos) ==
                      reduce(hcat, [CRB.read_prop_simunits(n, :pos) for n in nodes])
                # the last axis of the values is the axis of the nodes
                onodes = OffsetArray(nodes, -2)
                @test read_prop(onodes, :msub) == OffsetArray(read_prop(nodes, :msub), -2)
                @test axes(read_prop(onodes, :pos)) == (Base.OneTo(3), axes(onodes, 1))
                @test parent(read_prop(onodes, :pos)) == read_prop(nodes, :pos)
                @test read_prop(view(nodes, 2:3), :msub) == read_prop(nodes[2:3], :msub)
                branch = collect(first_progenitors_and_self(get_tree_node(Subhalo(last, 1))))
                @test read_prop(branch, :msub; unitful=true) == read_prop.(branch, :msub; unitful=true)
                # the values of all types are those of the conversion of single values
                snapshotids = [3, 1, 3, 1]
                for T in (Float32, Float64, Int32, Real),
                    units in (:physical, :comoving),
                    unitful in (false, true)

                    simvals = T[1, 2, 3, 4]
                    tree = get_tree(treesim)
                    vals = CRB.convert_halonode_props(simvals, :msub, tree, snapshotids; units, unitful)
                    convertval(val, id) = CRB.convert_halonode_prop(val, :msub, tree, id; units, unitful)
                    @test vals == map(convertval, simvals, snapshotids)
                    @test eltype(vals) == eltype(convertval(simvals[1:1], 3))
                end
                @test_throws "the values of no nodes cannot be read" read_prop(empty(nodes), :msub)
                @test_throws "the values of no nodes cannot be read" CRB.read_prop_simunits(
                    empty(nodes),
                    :msub,
                )
            end
            # readers that implement read_prop_simunits for several nodes return values with the axes of the nodes
            @test_throws DimensionMismatch read_prop([BareNode(), BareNode()], :msub)
            # values in simulation units need neither the snapshots of the nodes nor their IDs, which bare nodes
            # lack
            @test read_prop([BareNode()], :msub; units=:sim) == [1.0]
            @test read_prop([BareNode()], :msub; units=:sim, unitful=true) == [1.0]
            @test_throws MethodError read_prop([BareNode()], :msub)
        end

        @testset "read_tree" begin
            for (treesim, relations) in (
                (sim, (:first_progenitor, :descendant, :next_progenitor_sibling)),
                (mocksim(; wrapped=true), MergerTreeInterface.RELATION_COLUMNS),
            )
                root = get_tree_node(Subhalo(get_snapshot(treesim, 3), 1))
                rootsub = Subhalo(get_snapshot(treesim, 3), 1)
                treenodes = collect(nodes_in_tree(root))
                for units in (:sim, :physical), unitful in (false, true)
                    tree = read_tree(rootsub, [:msub, :pos]; relations, units, unitful)
                    @test tree isa CRB.SimulationColumnTree && length(tree) == length(treenodes) == 6
                    @test keys(tree.columntree.columns) == (relations..., :msub, :pos)
                    @test (get_simulation(tree), tree.units, tree.unitful) === (treesim, units, unitful)
                    @test tree.sourcetree == get_tree(treesim)
                    @test tree.msub == read_prop(treenodes, :msub; units, unitful)
                    @test [n.pos for n in tree] == [read_prop(n, :pos; units, unitful) for n in treenodes]
                    Tmsub = Base.infer_return_type(n -> n.msub, (eltype(tree),))
                    @test isconcretetype(Tmsub) && Tmsub === eltype(tree.msub)
                    # vector properties are SVectors that reinterpret the matrix of read_prop
                    pos = read_prop(treenodes, :pos; units, unitful)
                    @test Base.infer_return_type(n -> n.pos, (eltype(tree),)) === SVector{3,eltype(pos)}
                    @test tree.pos isa Base.ReinterpretArray && size(tree.pos) == (6,)
                end
                # the relation columns hold the rows of the related nodes of the tree
                tree = read_tree(rootsub, [:msub]; relations)
                row(n) = isnothing(n) ? 0 : findfirst(==(n), treenodes)
                for name in relations
                    @test getproperty(tree, name) ==
                          [row(getfield(MergerTreeInterface, name)(n)) for n in treenodes]
                end
                @test collect(tree) isa Vector{eltype(tree)} &&
                      tree[2] == eltype(tree)(tree, tree.columntree[2])
                MergerTreeInterface.test_interface(collect(tree); fof=length(relations) == 5)
                # halos are read through their nodes, with the further keyword arguments passed to get_tree
                fromsub = read_tree(Subhalo(get_snapshot(treesim, 3), 1), [:msub]; relations, verbose=true)
                @test fromsub.columntree.columns == tree.columntree.columns
                @test read_tree(Halo(get_snapshot(treesim, 3), 1), [:msub]; relations).columntree.columns ==
                      tree.columntree.columns
                fromtree =
                    read_tree(get_tree(treesim), Subhalo(get_snapshot(treesim, 3), 1), [:msub]; relations)
                @test fromtree.columntree.columns == tree.columntree.columns
                # the further keyword arguments reach get_tree, which does not accept this one
                @test_throws "no method matching get_tree" read_tree(
                    Subhalo(get_snapshot(treesim, 3), 1),
                    [:msub];
                    relations,
                    nonsense=1,
                )

                # the snapshot IDs and the values that identify the subhalos, which are read only on request
                names = CRB.tree_subhalo_identifier_columns(get_tree(treesim))
                @test CRB.tree_subhalo_identifier_columns(tree) == names
                @test !any(name -> hasproperty(tree, name), (:snapshotid, names...))
                @test keys(read_tree(rootsub, [:msub, :snapshotid]).columntree.columns)[end] == :snapshotid
                @test keys(read_tree(rootsub, [last(names)]).columntree.columns)[end] == last(names)
                idtree = read_tree(rootsub, [:msub]; ids=true, relations)
                @test keys(idtree.columntree.columns)[(end - length(names)):end] == (:snapshotid, names...)
                @test idtree.snapshotid == get_snapshotid.(treenodes)
                @test [CRB.get_tree_subhalo_identifiers(n) for n in idtree] == CRB.get_tree_subhalo_identifiers.(treenodes)
                for (i, n) in pairs(treenodes)
                    subhalo = get_subhalo(n)
                    @test get_snapshot(idtree[i]) == get_snapshot(n)
                    @test get_subhalo(idtree[i]) == subhalo
                    @test get_tree_node(idtree, subhalo) == idtree[i]
                    @test has_tree_node(idtree, subhalo)
                    identifiers = CRB.get_tree_subhalo_identifiers(get_tree(treesim), subhalo)
                    @test CRB.get_tree_subhalo_identifiers(idtree, subhalo) == identifiers
                    @test get_subhalo(idtree, get_snapshot(subhalo), identifiers) == subhalo
                end
                # the node of a halo other than the one the tree is read for is that of its main subhalo
                halo = get_halo(get_subhalo(first_progenitor(root)))
                @test get_tree_node(idtree, halo) == get_tree_node(idtree, get_main_subhalo(halo))
                @test first_progenitor_at(idtree[1]; snapshotid=1) ==
                      idtree[findfirst(==(first_progenitor_at(root; snapshotid=1)), treenodes)]
                @test has_tree_node(idtree, halo)
                @test !has_tree_node(idtree, Subhalo(get_snapshot(treesim, 3), 2))
                @test_throws "subhalo 2 of snapshot 3 is not in the merger tree" get_tree_node(
                    idtree,
                    Subhalo(get_snapshot(treesim, 3), 2),
                )
                @test_throws "the merger tree has no column snapshotid; read it with `ids=true` or by requesting " *
                             ":snapshotid" get_snapshot(tree[1])
                @test_throws "the merger tree has no column $(first(names))" get_subhalo(
                    read_tree(rootsub, [:snapshotid])[1],
                )
                @test_throws "the merger tree has no column snapshotid" get_tree_node(
                    tree,
                    get_subhalo(first_progenitor(root)),
                )
            end

            @testset "read_prop" begin
                root = get_tree_node(Subhalo(get_snapshot(sim, 3), 1))
                rootsub = Subhalo(get_snapshot(sim, 3), 1)
                treenodes = collect(nodes_in_tree(root))
                combinations = [(:sim, false), (:physical, false), (:physical, true), (:comoving, true)]
                for (units, unitful) in combinations
                    tree = read_tree(rootsub, [:msub, :pos]; units, unitful, ids=true)
                    cnode = tree[3]
                    @test has_prop(cnode, :msub) && has_prop(cnode, :pos)
                    @test !has_prop(cnode, :descendant) &&
                          !has_prop(cnode, :snapshotid) &&
                          !has_prop(cnode, :rvir)
                    # the value of the column, or the value converted to other units
                    @test read_prop(cnode, :msub; units, unitful) === cnode.msub
                    for (units2, unitful2) in combinations, prop in (:msub, :pos)
                        @test read_prop(cnode, prop; units=units2, unitful=unitful2) ≈
                              read_prop(treenodes[3], prop; units=units2, unitful=unitful2)
                    end
                    @test CRB.read_prop_simunits(cnode, :msub) ≈ CRB.read_prop_simunits(treenodes[3], :msub)
                    @test read_prop([tree[i] for i in 1:3], :msub; units=:comoving) ≈ read_prop(treenodes[1:3], :msub; units=:comoving)
                    @test_throws "the merger tree has no property rvir" read_prop(cnode, :rvir)
                    @test_throws "the merger tree has no property rvir" CRB.read_prop_simunits(cnode, :rvir)
                end
                # columns of Float32 values keep their number type in other units
                tree = read_tree(rootsub, [:msub, :pos]; ids=true)
                snapid = get_snapshotid(tree[3])
                @test CRB._column_simunits(Float32[1, 2], tree, :msub, snapid) isa Vector{Float32}
                @test CRB._column_simunits(SVector{3,Float32}(1, 2, 3), tree, :pos, snapid) isa
                      SVector{3,Float32}
                utree = read_tree(rootsub, [:msub]; unitful=true, ids=true)
                @test CRB._column_simunits(Float32[1, 2] * unit(utree[3].msub), utree, :msub, snapid) isa
                      Vector{Float32}
                # converting to other units requires the snapshot IDs
                tree = read_tree(rootsub, [:msub])
                @test read_prop(tree[3], :msub) === tree[3].msub
                @test_throws "the merger tree has no column snapshotid; read it with `ids=true` or by requesting " *
                             ":snapshotid" read_prop(tree[3], :msub; units=:sim)
                # the values are converted with the method for the merger tree from which they were read
                wroot = get_tree_node(Subhalo(get_snapshot(mocksim(; wrapped=true), 3), 1))
                wrootsub = Subhalo(get_snapshot(mocksim(; wrapped=true), 3), 1)
                wtree = read_tree(wrootsub, [:SubhaloMass]; ids=true)
                @test read_prop(wtree[3], :SubhaloMass; units=:sim) ≈
                      read_prop(collect(nodes_in_tree(wroot))[3], :SubhaloMass; units=:sim)
                @test CRB.convert_halonode_prop(2.0, :msub, wtree, 2; units=:physical, unitful=false) ==
                      CRB.convert_halonode_prop(
                    2.0,
                    :msub,
                    get_tree(mocksim(; wrapped=true)),
                    2;
                    units=:physical,
                    unitful=false,
                )
            end

            root = get_tree_node(Subhalo(get_snapshot(sim, 3), 1))

            rootsub = Subhalo(get_snapshot(sim, 3), 1)
            tree = read_tree(rootsub, [:msub]; ids=true)
            @test propertynames(tree) ==
                  (fieldnames(CRB.SimulationColumnTree)..., keys(tree.columntree.columns)...)
            @test sprint(show, tree) == "SimulationColumnTree with 6 nodes"
            @test repr(MIME("text/plain"), tree) ==
                  "SimulationColumnTree with 6 nodes of Box\n first_progenitor descendant next_progenitor_sibling " *
                  "msub snapshotid subhaloid"
            # the display shows the simulation and the columns, but not the units
            @test repr(MIME("text/plain"), read_tree(rootsub, [:msub]; units=:comoving, unitful=true)) ==
                  "SimulationColumnTree with 6 nodes of Box\n first_progenitor descendant next_progenitor_sibling msub"
            @test read_tree(rootsub, Symbol[]; relations=(:descendant,)).columntree.columns |> keys ==
                  (:descendant,)
            @test_throws "mvir is not a relation; the relations are first_progenitor, descendant, " *
                         "next_progenitor_sibling, first_halo_in_fof, next_halo_in_fof" read_tree(
                rootsub,
                [:msub];
                relations=(:mvir,),
            )
            @test_throws "the property descendant has the name of a relation; request it with `relations`" read_tree(
                rootsub,
                [:descendant],
            )
            # the node of the halo of the tree is found without the IDs, those of other halos with them
            plain = read_tree(rootsub, [:msub])
            @test get_tree_node(plain, rootsub) === plain[plain.halorow]
            @test get_subhalo(get_tree_node(read_tree(rootsub, [:msub]; ids=true), rootsub)) == rootsub
            @test_throws "the merger tree has no column snapshotid" get_tree_node(
                plain,
                Subhalo(get_snapshot(sim, 2), 1),
            )
            halotree = read_tree(Halo(s3, 1), [:msub])
            @test get_tree_node(halotree, Halo(s3, 1)) === halotree[halotree.halorow]
            @test has_tree_node(halotree, Halo(s3, 1))
            @test halotree.halo == Halo(s3, 1)
            # the nodes in the tree are all its rows
            @test collect(nodes_in_tree(plain[3])) == collect(plain)
            @test nodes_in_tree(plain[3]) isa AbstractVector{eltype(plain)}

            # props is a collection of distinct property names
            @test_throws "props has to be a collection of property names, e.g., [:msub], not a single Symbol" read_tree(
                rootsub,
                :msub,
            )
            @test_throws "the properties [:msub] are requested more than once" read_tree(
                rootsub,
                [:msub, :pos, :msub],
            )

            # nodes are shown by their row, and by their snapshot if the tree has the snapshot IDs
            @test repr(MIME("text/plain"), tree[2]) ==
                  "Merger tree node 2 of a SimulationColumnTree at z = 1.0 in Box"
            @test repr(MIME("text/plain"), read_tree(rootsub, [:msub])[2]) ==
                  "Merger tree node 2 of a SimulationColumnTree of Box"
            # the properties of the wrapped ColumnNode that the fields of the node hide are left out
            @test propertynames(tree[2]) == (:tree, :node, :index, keys(tree.columntree.columns)...)

            # the values of several nodes in the units of the tree are those of its columns
            ptree = read_tree(rootsub, [:msub, :pos]; ids=true)
            somenodes = [ptree[i] for i in (3, 1, 2)]
            @test read_prop(somenodes, :msub) == ptree.msub[[3, 1, 2]]
            @test read_prop(somenodes, :msub) isa Vector{Float64}
            @test read_prop(somenodes, :pos) == reduce(hcat, ptree.pos[[3, 1, 2]])
            @test read_prop(somenodes, :pos) isa AbstractMatrix{Float64}
            @test read_prop(OffsetArray(somenodes, -1), :msub) == OffsetArray(ptree.msub[[3, 1, 2]], -1)
            @test read_prop(somenodes, :msub; units=:comoving, unitful=true) ≈
                  [read_prop(n, :msub; units=:comoving, unitful=true) for n in somenodes]
            @test_throws "the merger tree has no property rvir" read_prop(somenodes, :rvir)
            # the nodes of several values have to be nodes of the same merger tree
            other = read_tree(rootsub, [:msub, :pos]; ids=true)
            @test_throws "the nodes have to be nodes of the same merger tree" read_prop(
                [ptree[1], other[2]],
                :msub,
            )
            @test_throws "the nodes have to be nodes of the same merger tree" read_prop(
                [
                    get_tree_node(Subhalo(s3, 1)),
                    get_tree_node(Subhalo(get_snapshot(mocksim(; extraprop=true), 3), 1)),
                ],
                :msub,
            )
            # readers implement the conversion by merger tree and snapshot ID
            @test_throws MethodError CRB.convert_halonode_prop(
                1.0,
                :msub,
                BareTree(),
                1;
                units=:physical,
                unitful=false,
            )

            # the fields of the tree and of its nodes cannot be columns
            @test_throws "a column cannot be named node" CRB.SimulationColumnTree(
                get_tree(sim),
                (; node=[1.0]);
                halo=Subhalo(s3, 1),
                halorow=1,
            )
            @test_throws "a column cannot be named units" CRB.SimulationColumnTree(
                get_tree(sim),
                (; units=[1.0]);
                halo=Subhalo(s3, 1),
                halorow=1,
            )
            @test_throws "units has to be :sim, :physical, or :comoving, not :kpc" CRB.SimulationColumnTree(
                get_tree(sim),
                (; mvir=[1.0]);
                units=:kpc,
                halo=Subhalo(s3, 1),
                halorow=1,
            )
            @test_throws "the row 2 of the halo is not a row of the tree with 1 rows" CRB.SimulationColumnTree(
                get_tree(sim),
                (; mvir=[1.0]);
                halo=Subhalo(s3, 1),
                halorow=2,
            )
            # the columns can be matrices with one column per node for vector properties, but not arrays of more
            # dimensions
            mtree = CRB.SimulationColumnTree(
                get_tree(sim),
                (; pos=[1.0 2.0; 3.0 4.0; 5.0 6.0]);
                halo=Subhalo(s3, 1),
                halorow=1,
            )
            @test mtree[2].pos == [2.0, 4.0, 6.0] && mtree.pos isa AbstractVector{<:SVector{3}}
            @test_throws "the property pos has values with 2 dimensions; a column holds scalar or vector values" CRB.SimulationColumnTree(
                get_tree(sim),
                (; pos=zeros(2, 2, 3));
                halo=Subhalo(s3, 1),
                halorow=1,
            )
            @test_throws "the relations [:descendant] are requested more than once" read_tree(
                rootsub,
                [:msub];
                relations=(:descendant, :descendant),
            )
        end
    end

    @testset "test_interface" begin
        CRB.test_interface(
            mocksim();
            snapshotid=2,
            typeprops=[:dm => [:mass], :gas => [:mass]],
            haloid=1,
            subhaloid=1,
        )
        # subhalo 2 at snapshot 2 is not the first progenitor of its descendant
        CRB.test_interface(
            mocksim(; wrapped=true);
            snapshotid=2,
            typeprops=[:dm => [:mass]],
            haloid=1,
            subhaloid=2,
            nodeprops=[:SubhaloMass],
            fof=true,
        )
        CRB.test_interface(
            mocksim();
            snapshotid=3,
            typeprops=[:gas => [:mass]],
            haloid=2,
            subhaloid=1,
            haloprops=[:mvir, :rvir],
            subhaloprops=[:msub],
            nodeprops=[:SubhaloMass, :pos],
        )
        CRB.test_interface(
            mocksim(; cosmological=false, periodic=false);
            snapshotid=1,
            typeprops=[:dm => [:id]],
        )
        # the positions and IDs can be requested under other identifiers
        CRB.test_interface(
            mocksim();
            snapshotid=3,
            typeprops=[:dm => [:Coordinates, :ParticleIDs, :mass]],
            haloid=1,
        )
        CRB.test_interface(
            mocksim(; halo_particles=true);
            snapshotid=2,
            typeprops=[:dm => [:mass], :gas => [:mass]],
            haloid=1,
            subhaloid=2,
        )
        # readers may return properties that are not requested, which are kept when the particles are selected
        sp = get_snapshot(mocksim(; extraprop=true), 3)
        flagged(pc) = pc.dm.flag == fill(true, length(pc.dm.mass))
        @test flagged(read_particles(sp, [:dm => [:mass]], CosmoSphere([2.0, 100.0, 100.0], 5.0)))
        @test flagged(read_particles(sp, [:dm => [:mass]], [2], [2.0, 100.0, 100.0], 5.0))
        @test flagged(read_particles!(Halo(sp, 1), [:dm => [:mass]], :rvir))
        @test flagged(read_particles!(Halo(sp, 1), [:dm => [:mass]], CosmoSphere(3.0)))
        CRB.test_interface(mocksim(; extraprop=true); snapshotid=3, typeprops=[:dm => [:mass]], haloid=1)
        # readers may return the IDs and positions used for the selection
        CRB.test_interface(mocksim(; keepselection=true); snapshotid=3, typeprops=[:dm => [:mass]], haloid=1)
        CRB.test_interface(
            mocksim(; posprop=:x, idprop=:pid, halo_posprop=:center, halo_idprop=:hid);
            snapshotid=3,
            typeprops=[:dm => [:mass]],
            haloid=1,
            subhaloid=1,
            haloprops=[:mvir],
        )

        # failures are reported by the test set
        ts = @testset CollectingTestSet "bare" begin
            CRB.test_interface(baresim(); snapshotid=1, typeprops=[:dm => [:mass]])
        end
        @test any(r -> r isa Test.Error, results(ts))
        # the keyword arguments `cuboid_kwargs` are passed to read_particles_in_cuboid, which rejects unknown ones
        ts = @testset CollectingTestSet "cuboid_kwargs" begin
            CRB.test_interface(
                mocksim();
                snapshotid=3,
                typeprops=[:dm => [:mass]],
                cuboid_kwargs=(; unknown_keyword=true),
            )
        end
        @test any(r -> r isa Test.Error && contains(r.value, "unknown_keyword"), results(ts))

        # each defect of a reader fails the tests of the affected part
        for (defect, failing) in (
            :units => [
                "Particles/Units",
                "Particles/Particles by ID in other units",
                "Particles/Cuboid with unitful corners",
            ],
            :nowrap => ["Particles/Cuboid across the box border/particle 2 under :pos"],
            :cuboid_units => ["Particles/Cuboid in comoving units/particle 2 under :pos"],
            :halo_center => [
                "Halo/Position",
                "Halo/read_halos/property :pos",
                "Halo/read_halos",
                "Halo/Particles of the halo",
                "Subhalo/Position",
                "Subhalo/read_subhalos/property :pos",
                "Subhalo/read_subhalos",
            ],
            :cached_halo_prop => ["Halo/Position", "Subhalo/Position"],
            # an error stops only the tests of the part that throws it
            :halo_ids => ["Halo/Particle IDs", "Halo/Particles of the halo"],
            :ids_ignored => ["Particles/Particles by ID"],
            :halos_misaligned => [
                "Halo/read_halos/property :pos",
                "Subhalo/read_subhalos/property :msub",
                "Subhalo/read_subhalos/property :pos",
            ],
            # the properties cannot be converted, also not by merger tree and snapshot ID or in the column tree
            :node_props => [
                "Merger tree/Properties/property :SubhaloMass",
                "Merger tree/Properties/property :pos",
                [
                    "Merger tree/Conversion by merger tree and snapshot ID/property $(repr(prop)) with " *
                    "units=$(repr(units)), unitful=$unitful" for prop in (:SubhaloMass, :pos) for
                    (units, unitful) in ((:sim, false), (:physical, false), (:comoving, true))
                ]...,
                "Merger tree/Column tree",
            ],
            # the column tree is not read from inconsistent merger trees or from those that do not end
            :no_first_progenitor =>
                ["Merger tree/Relations/MergerTreeInterface/Descendants", "Merger tree/Column tree"],
            :tree_cycle =>
                ["Merger tree/Relations/MergerTreeInterface/Progenitors", "Merger tree/Column tree"],
            :velocity_property => ["Particles/Particles by ID in other units", "Particles/Velocity property"],
            :halo_order => ["Halo/read_halos", "Subhalo/read_subhalos"],
            :property_tables => ["Particle types and properties"],
            :extratype => [
                "Particles/Particles by ID",
                "Particles/Particles in a cuboid",
                "Particles/Cuboid across the box border",
            ],
        )
            ts = @testset CollectingTestSet "$defect" begin
                CRB.test_interface(
                    mocksim(; defect);
                    snapshotid=2,
                    typeprops=[:dm => [:mass]],
                    haloid=1,
                    subhaloid=1,
                    subhaloprops=[:msub],
                    nodeprops=[:SubhaloMass, :pos],
                )
            end
            @test failing_testsets(only(ts.results)) == failing
        end

        ts = @testset CollectingTestSet "halo_particles" begin
            CRB.test_interface(
                mocksim(; halo_particles=true, defect=:halo_particles);
                snapshotid=2,
                typeprops=[:dm => [:mass]],
                haloid=1,
                subhaloid=1,
            )
        end
        @test "Halo/read_halo_particles" in failing_testsets(only(ts.results))
        @test "Subhalo/read_halo_particles" in failing_testsets(only(ts.results))

        # a non-cosmological simulation has to accept physical units for its box
        ts = @testset CollectingTestSet "box_physical" begin
            CRB.test_interface(
                mocksim(; cosmological=false, defect=:box_physical);
                snapshotid=2,
                typeprops=[:dm => [:mass]],
            )
        end
        @test failing_testsets(only(ts.results)) ==
              ["Simulation/Physical box units of a non-cosmological simulation"]

        # the progenitor siblings are tested with a subhalo that is not the first progenitor of its descendant
        ts = @testset CollectingTestSet "siblings" begin
            CRB.test_interface(
                mocksim(; defect=:tree_siblings);
                snapshotid=2,
                typeprops=[:dm => [:mass]],
                subhaloid=2,
            )
        end
        @test failing_testsets(only(ts.results)) ==
              ["Merger tree/Relations/MergerTreeInterface/Descendants", "Merger tree/Column tree"]

        # the merger tree is tested for FoF groups with fof=true, which the mock nodes do not implement
        ts = @testset CollectingTestSet "fof" begin
            CRB.test_interface(mocksim(); snapshotid=2, typeprops=[:dm => [:mass]], subhaloid=1, fof=true)
        end
        @test "Merger tree/Relations/MergerTreeInterface/FoF groups" in failing_testsets(only(ts.results))

        # the parts that are not tested are recorded as skipped
        skipped(ts) = [
            r.description for r in only(ts.results).results if
            r isa CollectingTestSet && contains(r.description, "not tested")
        ]
        ts = @testset CollectingTestSet "skipped" begin
            CRB.test_interface(mocksim(); snapshotid=2, typeprops=[:dm => [:mass]])
        end
        @test skipped(ts) == [
            "Halo (not tested: no haloid given)",
            "Subhalo (not tested: no subhaloid given)",
            "Merger tree (not tested: no subhaloid given)",
        ]
        @test all(r -> r isa Union{Test.Pass,Test.Broken}, results(ts))
        @test count(r -> r isa Test.Broken, results(ts)) == 3
        ts = @testset CollectingTestSet "no tree" begin
            CRB.test_interface(
                mocksim(; defect=:notree);
                snapshotid=2,
                typeprops=[:dm => [:mass]],
                haloid=1,
                subhaloid=1,
            )
        end
        @test skipped(ts) == ["Merger tree (not tested: the simulation has no merger tree)"]
        @test all(r -> r isa Union{Test.Pass,Test.Broken}, results(ts))

        # the method is defined by the extension for Test
        @test hasmethod(CRB.test_interface, Tuple{CRB.AbstractCosmoSimulation})
        # the hint on loading Test is only shown without Test
        hint = "test_interface is defined when Test is loaded"
        @test !contains(sprint(showerror, MethodError(CRB.test_interface, (1,))), hint)
        code = "using CosmoReaderBase; CosmoReaderBase.test_interface(1)"
        out = IOBuffer()
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $code`
        @test !success(pipeline(cmd; stdout=devnull, stderr=out))
        @test contains(String(take!(out)), hint)
    end

    @testset "PropertyConfig" begin
        c = PropertyConfig()
        add_property!(c, "POS", (p -> 1 / p.h0, u"km"), 1, :pos, :Coordinates)
        add_property!(c, "ID", nothing, nothing, :id)
        add_property!(c, "ZS", nothing, nothing, (:H, :He), :zs)
        add_property!(c, "VEL", nothing, u"km/s", :vel, :Velocities)
        add_property!(c, "ZG", nothing, nothing, (:H, :He), :zg, :GasMetals)

        @test propertyidentifier(c, "POS") == :pos
        # names of other string types find the stored names
        @test propertyidentifiers(c, SubString("POS")) == propertyidentifiers(c, "POS")
        @test_throws "the property \"MASS\" is not in the configuration" propertyidentifier(c, "MASS")
        @test c[:Coordinates] == "POS"
        @test_throws MethodError c["POS"]
        @test haskey(c, :pos) && hasname(c, "ID") && !hasname(c, "MASS")
        @test_throws MethodError haskey(c, "POS")
        @test get(c, :mass, nothing) === nothing
        @test c.dist_exponents[:Coordinates] == 1
        @test c.rownames[:zs] == (:H, :He)
        @test c.units[:Velocities] == (nothing, u"km/s")
        @test !haskey(c.dist_exponents, :vel)
        @test c.rownames[:GasMetals] == (:H, :He)
        delete!(c, "VEL")
        delete!(c, "ZG")
        @test !haskey(c.propidentifiers, "VEL")
        # replacing a property replaces its identifiers
        add_property!(c, "ZG", nothing, nothing, :gasmetals, :zg)
        @test propertyidentifiers(c, "ZG") == [:gasmetals, :zg]
        delete!(c, "ZG")

        add_identifier!(c, "ID", :ParticleIDs)
        @test c[:ParticleIDs] == "ID"
        @test c.units[:ParticleIDs] == c.units[:id]
        add_identifier!(c, "POS", :positions)
        @test c.units[:positions] == c.units[:pos]
        @test c.dist_exponents[:positions] == 1
        add_identifier!(c, "ZS", :metals)
        @test c.rownames[:metals] == (:H, :He)
        @test !haskey(c.dist_exponents, :metals)
        # the identifiers of each property are kept sorted
        @test propertyidentifiers(c, "POS") == [:Coordinates, :pos, :positions]
        @test propertyidentifiers(c, :id) == [:ParticleIDs, :id]
        add_identifier!(c, "POS", :positions)
        @test propertyidentifiers(c, "POS") == [:Coordinates, :pos, :positions]
        push!(propertyidentifiers(c, "POS"), :x)
        @test propertyidentifiers(c, "POS") == [:Coordinates, :pos, :positions]
        @test copy(c).propidentifiers == c.propidentifiers
        @test copy(c).propidentifiers["POS"] !== c.propidentifiers["POS"]
        set_units!(c, :Coordinates, nothing, u"m")
        @test c.units[:pos] == (nothing, u"m")
        set_rownames!(c, "ZS", (:H, :He, :Fe))
        @test c.rownames[:zs] == (:H, :He, :Fe)
        set_rownames!(c, "ZS", nothing)
        @test !haskey(c.rownames, :zs)
        set_rownames!(c, "ZS", (:H,))
        set_rownames!(c, "ZS", ())
        @test !haskey(c.rownames, :zs)
        add_property!(c, "EMPTY", (nothing, nothing), (), :empty)
        @test !haskey(c.rownames, :empty)
        delete!(c, :empty)

        c2 = copy(c)
        delete!(c2, :Coordinates)
        @test !hasname(c2, "POS") && !haskey(c2, :pos)
        @test hasname(c, "POS")

        table = CosmoReaderBase.ConfigManager.properties(c, ["ID"])
        @test Set(row.prop for row in table) == Set(["POS", "ID", "ZS"])
        @test only(row.available for row in table if row.prop == "ID")
        @test !only(row.available for row in table if row.prop == "ZS")
        @test all(ismissing(row.available) for row in CosmoReaderBase.ConfigManager.properties(c))

        c4 = PropertyConfig()
        add_property!(c4, "POS", p -> 2 / p.h0, u"kpc", 1, :pos, :Coordinates)
        add_property!(c4, "ZS", nothing, u"m", 1, (:H, :He), :zs)
        @test c4.units[:Coordinates][1]((; h0=0.5)) == 4.0
        @test c4.units[:Coordinates][2] == u"kpc"
        @test c4.dist_exponents[:Coordinates] == 1
        @test c4.dist_exponents[:zs] == 1
        @test c4.rownames[:zs] == (:H, :He)

        table = CosmoReaderBase.ConfigManager.properties(c, ["POS", "MASS"])
        mass = only(row for row in table if row.prop == "MASS")
        @test mass.unit === nothing && mass.rownames === nothing && mass.available
        @test only(row.unit for row in table if row.prop == "POS") == u"m"
        c3 = add_property!(PropertyConfig(), "POS", (nothing, u"km"), 1, :pos)
        @test length(CosmoReaderBase.ConfigManager.properties(c3, ["POS", "MASS"])) == 2

        @test repr("text/plain", PropertyConfig()) == "PropertyConfig: "

        # the units are a function or nothing and a unit or nothing
        msg = "the units have to be a tuple (f, unit) of a function or nothing and a unit or nothing"
        @test_throws msg add_property!(PropertyConfig(), "X", (1, 2, 3), :x)
        @test_throws msg add_property!(PropertyConfig(), "Y", ("a", u"kpc"), :y)
        @test_throws msg add_property!(PropertyConfig(), "Y", (nothing, 1), :y)
        @test_throws msg set_units!(
            add_property!(PropertyConfig(), "X", (nothing, nothing), :x),
            :x,
            (nothing,),
        )

        c5 = add_property!(PropertyConfig(), "POS", (nothing, u"kpc"), 1, :pos, :Coordinates)
        msg = "the identifier :pos already belongs to the property \"POS\""
        @test_throws msg add_property!(c5, "VEL", (nothing, u"km/s"), :pos)
        @test_throws msg add_property!(c5, "VEL", (nothing, u"km/s"), :vel, :pos)
        @test_throws msg add_identifier!(add_property!(c5, "ID", (nothing, nothing), :id), "ID", :pos)
        @test !hasname(c5, "VEL") && !haskey(c5, :vel)
        @test c5[:pos] == "POS" && c5.units[:pos] == (nothing, u"kpc")
        # adding an existing property replaces it
        add_property!(c5, "POS", (nothing, u"Mpc"), :pos)
        @test c5.units[:pos] == (nothing, u"Mpc")
        @test !haskey(c5.dist_exponents, :pos)
        @test !haskey(c5, :Coordinates)

        @testset "Symbol property names" begin
            c = PropertyConfig{Symbol}()
            add_property!(c, :Zs, (nothing, nothing), (:H, :He), :zs)
            set_rownames!(c, :Zs, (:H, :He, :Fe))
            @test c.rownames[:zs] == (:H, :He, :Fe)
            set_rownames!(c, :zs, nothing)
            @test !haskey(c.rownames, :zs)
            set_units!(c, :Zs, (nothing, u"m"))
            @test c.units[:zs] == (nothing, u"m")
            set_units!(c, :zs, nothing, u"km")
            @test c.units[:zs] == (nothing, u"km")
            @test_throws "the property :mass is not in the configuration" set_rownames!(c, :mass, nothing)
            add_property!(c, :_hidden, (nothing, nothing), :hidden)
            @test [row.prop for row in CosmoReaderBase.ConfigManager.properties(c)] == [:Zs]
            # private properties are left out whether they are configured or not
            table = CosmoReaderBase.ConfigManager.properties(c, [:Zs, :_hidden, :_raw, :mass])
            @test Set(row.prop for row in table) == Set([:Zs, :mass])
            table = CosmoReaderBase.ConfigManager.properties(c, [:_raw, :mass]; private=Returns(false))
            @test Set(row.prop for row in table) == Set([:Zs, :_hidden, :_raw, :mass])
            # indexing and haskey with a Symbol refer to the identifiers
            @test hasname(c, :Zs) && haskey(c, :zs) && !haskey(c, :Zs)
            @test c[:zs] == :Zs
            @test_throws KeyError c[:Zs]
            @test propertyidentifier(c, :Zs) == :zs
            add_identifier!(c, :Zs, :metals)
            @test propertyidentifier(c, :metals) == :zs
            delete!(c, :Zs)
            @test !hasname(c, :Zs) && !haskey(c, :zs)
        end
    end

    @testset "ParticleTypeConfig" begin
        c = ParticleTypeConfig{Int}()
        add_particle_type!(c, 0, :gas, 1)
        add_particle_type!(c, 1, :dm, 2)

        @test c[:gas] == 0
        @test particleidentifier(c, 1) == :dm
        @test particleindex(c, :dm) == 2
        @test particlearray(c, :dm, [10, 20, 30]) == 20
        @test particlearray(c, :dm, [1 2; 3 4; 5 6]) == [3, 4]
        @test particlearrayview(c, :dm, [1 2; 3 4; 5 6]) == [3, 4]
        @test particlearrayview(c, :dm, [1 2; 3 4; 5 6]) isa SubArray
        # the index counts from the first element of arrays of any axes
        @test particlearray(c, :gas, OffsetArray([10, 20, 30], 0:2)) == 10
        @test particlearray(c, :dm, OffsetArray([1 2; 3 4; 5 6], -1:1, 1:2)) == [3, 4]
        @test particlearrayview(c, :dm, OffsetArray([1 2; 3 4; 5 6], -1:1, 1:2)) == [3, 4]
        @test particlearray(c, :dm, view([10, 20, 30, 40], 2:4)) == 30

        # indices are at least 1 and belong to one particle type
        @test_throws "the index 2 already belongs to the particle type 1" add_particle_type!(
            copy(c),
            4,
            :stars,
            2,
        )
        @test_throws "the index of a particle type has to be at least 1, but is 0" add_particle_type!(
            copy(c),
            4,
            :stars,
            0,
        )
        @test particleindex(add_particle_type!(copy(c), 1, :dm, 2), :dm) == 2
        # identifiers and indices of other types are rejected before the configuration changes
        cbad = copy(c)
        @test_throws MethodError add_particle_type!(cbad, 1, "dm", 2)
        @test_throws MethodError add_particle_type!(cbad, 1, :dm, 2.0)
        @test (cbad.props, cbad.identifiers, cbad.indices) == (c.props, c.identifiers, c.indices)
        @test haskey(c, :dm)
        @test hasname(c, 0) && !hasname(c, 4)
        @test_throws MethodError haskey(c, 0)
        @test get(c, :stars, nothing) === nothing

        c2 = copy(c)
        delete!(c2, :gas)
        @test !haskey(c2, :gas)
        @test haskey(c, :gas)
        delete!(c2, 1)
        @test !haskey(c2, :dm)

        # adding a particle type again replaces its identifier and index
        c2 = copy(c)
        add_particle_type!(c2, 0, :gas0, 3)
        @test !haskey(c2, :gas) && c2[:gas0] == 0 && particleindex(c2, :gas0) == 3
        @test !haskey(c2.indices, :gas)
        add_particle_type!(c2, 0, :gas0, 1)
        @test particleindex(c2, :gas0) == 1
        msg = "the identifier :dm already belongs to the particle type 1, delete that particle type first with `delete!`"
        @test_throws msg add_particle_type!(c2, 4, :dm, 5)
        @test c2[:dm] == 1 && !hasname(c2, 4)

        c = ParticleTypeConfig{Symbol}()
        add_particle_type!(c, :PartType0, :gas, 1)
        add_particle_type!(c, :PartType1, :dm, 2)
        @test hasname(c, :PartType0) && haskey(c, :gas) && !haskey(c, :PartType0)
        @test repr("text/plain", c) == "ParticleTypeConfig: " * join(keys(c.identifiers), ", ")
        delete!(c, :PartType0)
        @test !haskey(c, :gas) && !hasname(c, :PartType0)
        @test haskey(c, :dm)
        @test repr("text/plain", c) == "ParticleTypeConfig: dm"
    end

    @testset "show" begin
        s = get_snapshot(mocksim(), 2)
        pc = SimulationParticleCollection(s, Particles(:dm, :id => [1]))
        @test startswith(repr("text/plain", pc), "SimulationParticleCollection at z = 1.0 in Box")
        @test startswith(repr("text/plain", Halo(s, 3)), "Halo 3 at z = 1.0 in Box")
        @test repr(Subhalo(s, 3)) == "Subhalo 3"
        @test startswith(repr("text/plain", Halos(s, :id => [1, 2])), "Halos at z = 1.0 in Box")

        iso = get_snapshot(mocksim(; cosmological=false), 2)
        pc = SimulationParticleCollection(iso, Particles(:dm, :id => [1]))
        @test startswith(repr("text/plain", pc), "SimulationParticleCollection at t = 2.0 Myr in Box")
        @test startswith(repr("text/plain", Halo(iso, 3)), "Halo 3 at t = 2.0 Myr in Box")
        @test startswith(repr("text/plain", Halos(iso, :id => [1, 2])), "Halos at t = 2.0 Myr in Box")
    end
end
