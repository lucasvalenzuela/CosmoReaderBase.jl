using CosmoReaderBase
using CosmoReaderBase.ConfigManager
using Test
using Aqua
using CosmoParticles
using ExplicitImports
using JET
using Unitful

const CRB = CosmoReaderBase

include("mocksims.jl")
using .MockSims

@testset "CosmoReaderBase.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(CosmoReaderBase)
        @test check_no_stale_explicit_imports(CosmoReaderBase) === nothing
        @test check_no_self_qualified_accesses(CosmoReaderBase) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(CosmoReaderBase; target_modules=(CosmoReaderBase,))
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

        @test CRB.convert_by_factor(a, f, u) == a * f * u
        @test CRB.convert_by_factor(a, nothing, u) == a * u
        @test CRB.convert_by_factor(a, f, nothing) == a * f
        @test CRB.convert_by_factor(a, nothing, nothing) == a

        @test CRB.convert_by_factor(su, f, u) == ustrip(u, su * f)
        @test CRB.convert_by_factor(su, nothing, u) == ustrip(u, su)
        @test_throws MethodError CRB.convert_by_factor(su, f, nothing)
        @test_throws MethodError CRB.convert_by_factor(su, nothing, nothing)

        @test CRB.convert_by_factor(au, f, u) == ustrip.(u, au * f)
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

        @test_throws MethodError CRB.convert_by_factor!(au, f, nothing) == a * f
        @test_throws MethodError CRB.convert_by_factor!(au, nothing, nothing) == a * f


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
            @test collect(keys(Subhalo(s, 1, Dict{Symbol,Any}(), (types .=> ps)...))) == types
        end
    end

    @testset "read_particles!" begin
        s = get_snapshot(mocksim(), 2)
        typeprops = [:dm => [:id, :pos], :gas => [:id, :pos]]
        dmpos = [4.0 -2.0; 100.0 100.0; 100.0 100.0]
        gaspos = [1.0; 102.0; 100.0;;]

        @testset "Particles of the halo" begin
            for (units, factor) in ((:comoving, 1), (:physical, 1 / (1 + REDSHIFTS[2])))
                h = read_particles!(Halo(s, 1), typeprops; units)
                @test h.dm.id == [1, 2]
                @test h.dm.pos ≈ dmpos * factor
                @test h.gas.pos ≈ gaspos * factor
            end
            h = read_particles!(Halo(s, 1), typeprops; units=:comoving, unitful=true)
            @test h.dm.pos ≈ dmpos * u"km"
        end
    end

    @testset "propertynames" begin
        s = get_snapshot(mocksim(), 3)
        dm, gas = Particles(:dm, :id => [1]), Particles(:gas, :id => [2])

        pc = SimulationParticleCollection(s, dm, gas)
        @test propertynames(pc) == [:snapshot, :all, :dm, :gas]
        @test propertynames(pc, true) == [:snapshot, :particles, :all, :dm, :gas]

        for H in (Halo, Subhalo)
            h = H(s, 1, dm, gas)
            @test propertynames(h) == [:snapshot, :id, :props, :all, :dm, :gas]
            @test propertynames(h, true) == [:snapshot, :id, :props, :particles, :all, :dm, :gas]
        end

        for H in (Halos, Subhalos)
            h = H(s, :id => [1, 2], :mass => [1.0, 2.0])
            # the order of the properties is that of their Dict
            @test propertynames(h)[1] == :snapshot
            @test issetequal(propertynames(h), [:snapshot, :id, :mass])
            @test propertynames(h, true)[1:2] == [:snapshot, :props]
            @test issetequal(propertynames(h, true), [:snapshot, :props, :id, :mass])
        end
    end

    @testset "Halos" begin
        s = get_snapshot(mocksim(), 3)

        @testset "Construction" begin
            for H in (Halos, Subhalos)
                h = H(s, :id => [1, 2], :mass => 2.0)
                @test h.mass == [2.0, 2.0]
                @test h.mass isa AbstractVector
                @test_throws DimensionMismatch H(s, :id => [1, 2], :mass => [1.0, 2.0, 3.0])
                @test isempty(H(s))
            end
        end

        @testset "copy" begin
            for H in (Halos, Subhalos)
                h = H(s, :id => [1, 2], :mass => [1.0, 2.0])
                h2 = copy(h)
                @test h2 == h
                @test h2.mass === h.mass
                h2.rvir = [3.0, 4.0]
                @test !haskey(h, :rvir)
            end
        end
    end

    @testset "hash" begin
        s = get_snapshot(mocksim(), 3)
        dm, gas = Particles(:dm, :id => [1]), Particles(:gas, :id => [2])
        objects = [
            SimulationParticleCollection(s, dm, gas),
            Halo(s, 1, dm, gas),
            Subhalo(s, 1, dm, gas),
            Halos(s, :id => [1, 2], :mass => [1.0, 2.0]),
            Subhalos(s, :id => [1, 2], :mass => [1.0, 2.0]),
        ]
        for x in objects
            @test copy(x) == x
            @test hash(copy(x)) == hash(x)
            @test copy(x) in Set(objects)
        end
        @test hash(Halo(s, 1, dm, gas)) != hash(Halo(s, 2, dm, gas))
        @test hash(Halo(s, 1, dm, gas)) != hash(Subhalo(s, 1, dm, gas))
    end

    @testset "boxcorners and boxlengths" begin
        s = get_snapshot(mocksim(), 2)
        a = 1 / (1 + REDSHIFTS[2])
        L = BOX / H0
        @test boxcorners(s) == (zeros(3), fill(a * L, 3))
        @test boxcorners(s; units=:comoving) == (zeros(3), fill(L, 3))
        @test boxcorners(s; units=:sim) == (zeros(3), fill(BOX, 3))
        @test boxlengths(s) == fill(a * L, 3)
        @test boxlengths(s; units=:comoving, unitful=true) == fill(L, 3) * u"km"
        @test boxlengths(s; units=:sim) == fill(BOX, 3)

        # physical and comoving units are the same without a redshift
        s = get_snapshot(mocksim(; cosmological=false), 2)
        @test boxcorners(s) == (zeros(3), fill(L, 3))
        @test boxlengths(s) == fill(L, 3)
        @test boxlengths(s; unitful=true) == fill(L, 3) * u"km"
        @test boxlengths(s; units=:sim) == fill(BOX, 3)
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
        @test get_tree(sim) === nothing
        @test get_parent_subhalo(sh) === nothing

        for f in (
            particle_properties,
            halo_properties,
            subhalo_properties,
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

        for f in (prev_snapshot, next_snapshot, redshift, CRB.simulation_time_isolated, read_particles)
            @test_throws MethodError f(s)
        end
        @test_throws MethodError read_particles(s, [:dm => [:id]])
        @test_throws MethodError read_particles(s, [:dm => [:id]], [1])
        @test_throws MethodError CRB.read_particles_in_cuboid(s, [:dm => [:id]], zeros(3), ones(3))
        @test_throws MethodError read_halos(s, [:mass])
        @test_throws MethodError read_subhalos(s, [:mass], [1])

        @test_throws MethodError get_subhalos(h)
        @test_throws MethodError get_main_subhalo(h)
        @test_throws MethodError get_halo(sh)
        @test_throws MethodError read_particle_ids(h)
        @test_throws MethodError read_prop(h, :mass)

        for f in (get_subhalo, first_progenitor, descendant, next_progenitor_sibling)
            @test_throws MethodError f(node)
        end
        @test_throws MethodError has_prop(node, :mass)
        @test_throws MethodError read_prop(node, :mass)
    end

    @testset "Invalid arguments" begin
        @test_throws ArgumentError CRB.assert_unit_type(:kpc)
        @test_throws ArgumentError CRB.assert_pos_of_unit_type([1.0, 2.0], :physical, true)
        @test_throws ArgumentError CRB.assert_pos_of_unit_type([1.0, 2.0]u"km", :physical, false)
        @test_throws ArgumentError CRB.assert_pos_of_unit_type(1.0u"km", :sim, true)

        c = PropertyConfig()
        add_property!(c, "POS", (nothing, u"km"), 1, :pos)
        msg = "The property config object \"MASS\" is not defined"
        @test_throws "row names must be Symbols" add_property!(c, "ZS", (nothing, nothing), nothing, ("H", "He"), :zs)
        @test_throws msg add_identifier!(c, "MASS", :m)
        @test_throws msg set_units!(c, "MASS", (nothing, u"kg"))
        @test_throws ArgumentError set_units!(c, :mass, (nothing, u"kg"))
        @test_throws msg set_rownames!(c, "MASS", (:a,))
        @test_throws ArgumentError set_rownames!(c, :mass, (:a,))
    end
end
