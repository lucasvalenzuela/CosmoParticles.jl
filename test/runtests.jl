using CosmoParticles
using Aqua
using ExplicitImports
using JET
using FillArrays
using LazyArrays
using LinearAlgebra
using NamedRowArrays
using OrderedCollections: OrderedDict
using OffsetArrays
using Random
using Rotations
using SortingAlgorithms
using StatsBase
using Tables
using Test
using Unitful
using UnitfulAstro

const CP = CosmoParticles

# `angmomtot` with the pairwise summation
stable_angmomtot(args...; kwargs...) = angmomtot(args...; kwargs..., stable=true)

# A geometry that implements none of the interface methods.
struct IncompleteGeometry <: AbstractCosmoGeometry end

Random.seed!(42)

@testset "CosmoParticles.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(CosmoParticles)
        @test check_no_stale_explicit_imports(CosmoParticles) === nothing
        @test check_no_self_qualified_accesses(CosmoParticles) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(CosmoParticles; target_modules=(CosmoParticles,))
        end
    end

    @testset "Extensions" begin
        @test !isnothing(Base.get_extension(CosmoParticles, :CosmoParticlesUnitfulAstroExt))
    end

    @testset "Public names" begin
        for name in (
            :get_props,
            :particle_number,
            :mask_in,
            :CosmoUnionGeometry,
            :Rotated,
            :findall_in,
            :ustrip_lazy,
            :deleteat,
            :get_dims,
            :get_losdim,
        )
            @test Base.ispublic(CosmoParticles, name)
            @test !Base.isexported(CosmoParticles, name)
        end
    end

    @testset "Particles" begin
        p = Particles(:dm)

        p.id = sample(1:1000, 100; replace=false)
        p.pos = rand(3, 100)

        # different id and pos for copied Particles
        pcid = rand(100)
        pcpos = rand(3, 100)

        # Particle specific
        pc = Particles(:dm, :id => p.id, :pos => p.pos)
        @test pc == p

        pc = copy(p)
        @test pc == p
        @test pc !== p
        @test pc.props == p.props
        @test pc.props !== p.props

        pc = empty(p)
        @test pc.type === :dm
        @test isempty(pc.props)
        @test isempty(pc)

        @test CP.particle_name(p) == "Particles"
        @test issetequal(propertynames(p), [:type, :id, :pos])
        @test issetequal(propertynames(p, true), [:type, :props, :id, :pos])

        io = IOBuffer()
        show(io, "text/plain", p)
        @test String(take!(io)) == "dm: 100 Particles\n id pos"

        # test AbstractParticles with basic implementation Particles
        @test CP.get_props(p) === p.props

        @test getproperty(p, :id) === p.props[:id]
        @test getproperty(p, :type) === p.type === :dm
        @test getproperty(p, :props) === p.props
        @test p.id === p.props[:id]

        pc = copy(p)
        setproperty!(p, :pos, pcpos)
        @test p.pos === pcpos
        pc.id = pcid
        @test pc.id === pcid
        @test p.id !== pcid

        @test_throws ErrorException("""
            setfield!: immutable struct of type Particles cannot be changed""") p.type = :gas

        @test p[:id] === p.props[:id]

        pc = copy(p)
        p[:id] = pcid
        @test p.id === pcid

        @test keys(p) == keys(p.props)
        @test haskey(p, :id)
        @test !haskey(p, :vel)
        @test !haskey(p, :type)

        @test values(p) == values(p.props)

        @test issetequal(propertynames(p), [:type, :id, :pos])

        # test default implementations for AbstractParticles
        @test issetequal(Base.@invoke(propertynames(p::AbstractParticles)), [:id, :pos])

        pc = deepcopy(p)
        empty!(pc)
        @test isempty(pc.props)
        @test isempty(pc)

        @test !isempty(p)

        copy!(pc, p)
        @test pc !== p && pc == p && !isempty(pc)

        @test CP.particle_number(p) == 100
        @test CP.particle_number(Particles(:gas)) == 0
        @test_throws "the scalar value of :mass cannot be stored" Particles(
            :gas,
            Dict{Symbol,Any}(:mass => 3),
        )

        p1 = deepcopy(p)
        p1.test = rand()
        p2 = deepcopy(p1)
        pv = vcat(p1, p2)
        @test CP.particle_number(pv) == CP.particle_number(p1) + CP.particle_number(p2)
        @test pv.pos == hcat(p1.pos, p2.pos)
        @test pv.id == vcat(p1.id, p2.id)
        @test pv.test == fill(p1.test[1], CP.particle_number(pv))

        pa = Particles(:gas, :id => [1, 2], :mass => Fill(1.0, 2))
        pb = Particles(:gas, :id => [3, 4])
        pab = vcat(pa, pb)
        @test pab.id == [1, 2, 3, 4]
        @test isequal(pab.mass, [1.0, 1.0, missing, missing])
        pba = vcat(pb, pa)
        @test collect(keys(pba)) == [:id, :mass]
        @test pba.id == [3, 4, 1, 2]
        @test isequal(pba.mass, [missing, missing, 1.0, 1.0])
        @test isequal(vcat(pb, pa; affect=[:id]).id, [3, 4, 1, 2])
        pm = vcat(
            Particles(:gas, :id => [1, 2], :pos => [1.0 2.0; 3.0 4.0; 5.0 6.0]),
            Particles(:gas, :id => [3]),
        )
        @test isequal(pm.pos, [1.0 2.0 missing; 3.0 4.0 missing; 5.0 6.0 missing])
        @test isequal(vcat(pa, pb; affect=[:foo]).foo, fill(missing, 4))
        @test !haskey(vcat(pb, pa; affect=[:id]), :mass)
        append!(p1, p2)
        @test p1 == pv
        @test append!(p1, p2) === p1

        # all properties have the particle number as their last dimension, and scalars become `Fill` vectors
        p3 = Particles(:dm, :mass => 2.0, :id => [1, 2, 3])
        @test p3.mass isa Fill && p3.mass == fill(2.0, 3)
        p3.temp = 1e4
        @test p3.temp isa Fill && p3.temp == fill(1e4, 3)
        p3.pos = zeros(3, 3)
        @test_throws "property :vel has 2 particles, but the particles have 3" p3.vel = zeros(3, 2)
        @test_throws "property :temp has 4 particles, but the particles have 3" p3.temp = ones(4)
        @test_throws DimensionMismatch Particles(:dm, :mass => ones(3), :id => [1, 2])
        @test_throws "property :id has 2 particles, but property :mass has 3" Particles(
            :dm,
            :mass => ones(3),
            :id => [1, 2],
        )
        p4 = Particles(:dm)
        @test_throws "the scalar value of :mass cannot be stored" p4.mass = 1.0
        @test isempty(p4)
        p4.id = [1, 2]
        p4.id = [1, 2, 3] # the only property sets the particle number
        @test CP.particle_number(p4) == 3
        p4.mass = 1.0
        @test p4.mass == fill(1.0, 3)

        # selecting and deleting properties
        p5 = Particles(:gas, :id => [1, 2, 3], :pos => rand(3, 3), :temp => rand(3))
        ps = p5[[:temp, :id]]
        @test ps.type === :gas
        @test collect(keys(ps)) == [:temp, :id]
        @test ps.id === p5.id && ps.temp === p5.temp
        @test p5[[:pos_x]].pos_x == p5.pos[1, :]
        @test isempty(p5[Symbol[]])
        @test_throws KeyError p5[[:id, :mass]]
        @test delete!(p5, :temp) === p5
        @test collect(keys(p5)) == [:id, :pos]
        @test delete!(p5, :temp) === p5 # like for dictionaries, a missing property is ignored

        io = IOBuffer()
        CP.show_properties(io, "text/plain", p)
        @test String(take!(io)) == "100 Particles\n id pos"
    end

    @testset "Underscore access" begin
        dm = Particles(:dm)
        dm.pos = rand(3, 100)
        dm.mass = rand(100)
        dm.a = NamedRowArray(rand(4, 100), [:a, :b, :c, :d_a])
        dm.pos_2d = rand(2, 100)
        dm.pos_4d = rand(4, 100)

        for key in [
            :pos,
            :mass,
            :a,
            :pos_2d,
            :pos_4d,
            :pos_1,
            :pos_2,
            :pos_3,
            :pos_x,
            :pos_y,
            :pos_z,
            :a_a,
            :a_d_a,
            :a_1,
            :a_4,
            :pos_2d_x,
            :pos_2d_y,
            :pos_2d_1,
            :pos_2d_2,
            :pos_4d_1,
            :pos_4d_4,
            :pos_xy,
            :pos_yx,
            :pos_xz,
            :pos_zx,
            :pos_yz,
            :pos_zy,
            :pos_2d_xy,
            :pos_2d_yx,
        ]
            @test haskey(dm, key)
            dm[key] # just to make sure this does not throw
        end

        for key in [
            :test,
            :pos_0,
            :pos_4,
            :pos1,
            :posx,
            :pos_y_y,
            :a_e,
            :a_d_3,
            :pos_2d_3,
            :pos_2d_z,
            :pos_4d_x,
            :pos_4d_z,
            :pos_4d_5,
            :pos_xx,
            :pos_xyz,
            :pos_2d_xz,
            :pos_2d_zy,
            :pos_4d_xy,
            :a_xy,
        ]
            @test !haskey(dm, key)
            @test_throws KeyError dm[key]
        end

        @test dm.pos_1 == dm.pos_x == @view dm.pos[1, :]
        @test dm.pos_2 == dm.pos_y == @view dm.pos[2, :]
        @test dm.pos_3 == dm.pos_z == @view dm.pos[3, :]
        @test dm.pos_2d_1 == dm.pos_2d_x == @view dm.pos_2d[1, :]
        @test dm.a_1 == dm.a_a == @view dm.a[:a]
        @test dm.a_4 == dm.a_d_a == @view dm.a[:d_a]
        @test dm.pos_4d_1 == @view dm.pos_4d[1, :]
        @test dm.pos_4d_2 == @view dm.pos_4d[2, :]
        @test dm.pos_4d_3 == @view dm.pos_4d[3, :]
        @test dm.pos_4d_4 == @view dm.pos_4d[4, :]
        @test dm.pos_xy == @view dm.pos[[1, 2], :]
        @test dm.pos_yx == @view dm.pos[[2, 1], :]
        @test dm.pos_xz == @view dm.pos[[1, 3], :]
        @test dm.pos_zx == @view dm.pos[[3, 1], :]
        @test dm.pos_yz == @view dm.pos[[2, 3], :]
        @test dm.pos_zy == @view dm.pos[[3, 2], :]
        @test dm.pos_2d_yx == @view dm.pos_2d[[2, 1], :]
        dm.pos_zx .= 0
        @test all(iszero, dm.pos[[1, 3], :])

        gas = Particles(:gas, :pos => rand(3, 50), :mass => rand(50), :pos_4d => rand(4, 50))
        ap = ParticleCollection(dm, gas).all
        for key in [:pos_1, :pos_x, :pos_z, :pos_4d_4, :pos_xy, :pos_zy]
            @test haskey(ap, key)
        end
        for key in [:pos_4, :pos_4d_x, :pos_4d_xy, :mass_1, :test]
            @test !haskey(ap, key)
            @test_throws KeyError ap[key]
        end
        @test ap.pos_x == ap.pos[1, :]
        @test sort(ap.pos_x) == sort([dm.pos[1, :]; gas.pos[1, :]])
        @test ap.pos_3 == ap.pos_z == ap.pos[3, :]
        @test ap.pos_4d_4 == ap.pos_4d[4, :]
        @test ap.pos_zy == ap.pos[[3, 2], :]
        @test Tables.columntable(ap).pos_y == ap.pos_y
    end

    @testset "Ordered dictionaries" begin
        p = Particles(:dm, :pos => rand(3, 4), :id => 1:4, :mass => 2.0)
        @test p.props isa OrderedDict{Symbol,Any}
        @test collect(keys(p)) == [:pos, :id, :mass]
        p.temp = rand(4)
        @test collect(keys(p)) == [:pos, :id, :mass, :temp]
        @test Tables.columnnames(p) == [:pos_x, :pos_y, :pos_z, :id, :mass, :temp]

        # a `Dict` is copied into an `OrderedDict`, an `OrderedDict{Symbol,Any}` is shared
        d = Dict{Symbol,Any}(:id => 1:4, :mass => Fill(2.0, 4))
        pd = Particles(:dm, d)
        @test pd.props isa OrderedDict{Symbol,Any}
        @test pd.props == d
        @test pd.props !== d
        od = OrderedDict{Symbol,Any}(:id => 1:4)
        @test Particles(:dm, od).props === od
        @test Particles(:dm, Dict(:id => 1:4)).props isa OrderedDict{Symbol,Any}

        dm, gas = Particles(:dm, :id => 1:2), Particles(:gas, :id => 3:4)
        pc = ParticleCollection(gas, dm)
        @test pc.particles isa OrderedDict{Symbol,Particles}
        @test collect(keys(pc)) == [:gas, :dm]
        @test collect(keys(ParticleCollection(:dm => dm, :gas => gas))) == [:dm, :gas]
        @test pc.all.ptypes == [:gas, :dm]
        @test pc.all.id == [3, 4, 1, 2]
        pcd = ParticleCollection(Dict(:dm => dm, :gas => gas))
        @test pcd.particles isa OrderedDict{Symbol,Particles}
        @test pcd == pc
        rpc = RedshiftParticleCollection(0.5, Dict(:dm => dm, :gas => gas))
        @test rpc.particles isa OrderedDict{Symbol,Particles}
        @test redshift(rpc) == 0.5
        @test rpc.particles == pc.particles
        @test collect(keys(RedshiftParticleCollection(0.5, gas, dm))) == [:gas, :dm]

        @test_throws "the particle type :dm is given more than once" ParticleCollection(dm, gas, dm)
        @test_throws "the particle type :dm is given more than once" ParticleCollection(:dm => dm, :dm => gas)
        @test_throws "the particle type :gas is given more than once" RedshiftParticleCollection(1, gas, gas)
        @test_throws "the particle type :dm is given more than once" RedshiftParticleCollection(
            1,
            :dm => dm,
            :dm => gas,
        )

        pcc = copy(pc)
        @test pcc.particles !== pc.particles
        @test pcc.dm === pc.dm
    end

    @testset "Hashing" begin
        p1, p2 = Particles(:dm, :id => [1, 2], :mass => 1.0), Particles(:dm, :mass => 1.0, :id => [1, 2])
        @test p1 == p2
        @test hash(p1) == hash(p2)
        @test length(Set([p1, p2])) == 1
        @test Dict(p1 => 1)[p2] == 1
        @test hash(p1) != hash(Particles(:gas, :id => [1, 2], :mass => 1.0))

        pc1 = ParticleCollection(p1, Particles(:gas, :id => [3]))
        pc2 = ParticleCollection(Particles(:gas, :id => [3]), p2)
        @test pc1 == pc2
        @test hash(pc1) == hash(pc2)
        rpc = RedshiftParticleCollection(0, p1, Particles(:gas, :id => [3]))
        @test rpc == pc1
        @test hash(rpc) == hash(pc1)
        rpc1 = RedshiftParticleCollection(1, p1, Particles(:gas, :id => [3]))
        @test rpc1 != pc1
        @test hash(rpc1) != hash(pc1)
        @test hash(rpc1) == hash(RedshiftParticleCollection(1.0, p2, Particles(:gas, :id => [3])))
        @test pc1.all == AllParticles(pc1, [:dm, :gas])
        @test hash(pc1.all) == hash(AllParticles(pc1, [:dm, :gas]))
        @test unique([pc1, pc2, rpc]) == [pc1]

        s1, s2 = CosmoSphere([0.0, 0, 0], 1.0), CosmoSphere([0.0, 0, 0], 1.0)
        @test length(Set([s1, s2])) == 1
        @test hash(CosmoSphere([-0.0, 0, 0], 1.0)) == hash(s1)
        @test hash(CosmoSphere([1.0, 0, 0], 1.0)) != hash(s1)
        @test hash(CosmoCuboid([0, 0, 0], [1, 2, 3])) == hash(CosmoCuboid([0.0, 0, 0], [1.0, 2, 3]))
        cyl = CosmoCylinder([1.0, 2.0, 0.0], [1.0, 2.0, 4.0], 0.5)
        scyl = CosmoStandingCylinder([1.0, 2.0, 2.0], 4.0, 0.5)
        @test cyl == scyl
        @test hash(cyl) == hash(scyl)
        @test length(Set([cyl, scyl, CosmoCylinder([1.0, 2.0, 0.0], [1.0, 2.0, 4.0], 0.5)])) == 1
        @test hash(CosmoCylinder([1.0, 2.0, 4.0], [1.0, 2.0, 0.0], 0.5)) == hash(scyl)
        tilted1 = CosmoCylinder([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.5)
        tilted2 = CosmoCylinder([0.5, -0.5, 0.0], [0.5, 0.5, 0.0], 0.5)
        @test tilted1 != tilted2
        @test hash(tilted1) != hash(tilted2)
        @test hash(tilted1) == hash(CosmoCylinder([0.0, 0.0, 0.0], [1, 0, 0], 1 // 2))
        tilted1r = CosmoCylinder([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0.5)
        @test tilted1 == tilted1r
        @test hash(tilted1) == hash(tilted1r)
        @test tilted1 != CosmoCylinder([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0.25)

        e = CosmoEllipsoid(2.0; q=0.5, s=0.25)
        R = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
        for (g1, g2) in [
            (CosmoEllipse(2.0; q=0.5), CosmoEllipse(2.0, 1.0)),
            (e, CosmoEllipsoid(2.0, 1.0, 0.5)),
            (CosmoHomoeoid2D(1.0, 2.0; q=0.5), CosmoHomoeoid2D(1.0, 2.0; q=0.5)),
            (CosmoHomoeoid(1.0, 2.0; q=0.5), CosmoHomoeoid(1.0, 2.0; q=0.5)),
            (translate(e, [1.0, 0.0, 0.0]), translate(e, [1.0, 0.0, 0.0])),
            (translate(e, [0.0, 0.0, 0.0]), translate(e, [-0.0, 0.0, 0.0])),
            (rotate(e, R), rotate(e, copy(R))),
            (union(s1, e), union(s2, e)),
            (intersect(s1, e), intersect(s2, e)),
            (setdiff(s1, e), setdiff(s2, e)),
        ]
            @test g1 == g2
            @test hash(g1) == hash(g2)
        end
        @test CosmoEllipse(2.0; q=0.5) != CosmoEllipse(2.0; q=0.25)
        @test translate(e, [1.0, 0.0, 0.0]) != translate(e, [2.0, 0.0, 0.0])
        @test rotate(e, R) != rotate(e, transpose(R))
        @test union(s1, e) != union(s1, CosmoEllipsoid(2.0; q=0.5))
        @test setdiff(s1, e) != setdiff(e, s1)
    end

    @testset "AllParticles" begin
        dm = Particles(:dm)
        dm.id = sample(1:1000, 100; replace=false)
        dm.pos = rand(3, 100)
        dm.mass = rand()
        dm.test = Fill(rand(), 2, 100)

        gas = Particles(:gas)
        gas.id = sample(1001:2000, 100; replace=false)
        gas.pos = rand(3, 100)
        gas.mass = rand(100)
        gas.temp = rand(100)
        gas.zs = rand(2, 100)
        gas.test = rand(2, 100)

        pcoll = ParticleCollection(dm, gas)
        p = AllParticles(pcoll)


        @test CP.particle_collection(p) === pcoll
        # @test get_props(p) === p.props # not part of the API

        if p.id[1] == dm.id[1]
            @test p.id == vcat(dm.id, gas.id)
            @test p.pos == hcat(dm.pos, gas.pos)
            @test p.mass == vcat(dm.mass, gas.mass)
            @test isequal.(p.temp, vcat(fill(missing, length(dm.id)), gas.temp)) |> all
            @test isequal.(p.zs, hcat(fill(missing, 2, length(dm.id)), gas.zs)) |> all
            @test p.test == hcat(dm.test, gas.test)
        else
            @test p.id == vcat(gas.id, dm.id)
            @test p.pos == hcat(gas.pos, dm.pos)
            @test p.mass == vcat(gas.mass, dm.mass)
            @test isequal.(p.temp, vcat(gas.temp, fill(missing, length(dm.id)))) |> all
            @test isequal.(p.zs, hcat(gas.zs, fill(missing, 2, length(dm.id)))) |> all
            @test p.test == hcat(gas.test, dm.test)
        end

        @test_throws ErrorException p.id = rand(100)
        @test_throws KeyError p.vel

        @test issetequal(keys(p), [:id, :mass, :pos, :temp, :zs, :test])
        @test keys(p) == keys(AllParticles(pcoll))
        # the properties are in the order of their first appearance
        @test keys(
            ParticleCollection(Particles(:a, :x => [1], :y => [1]), Particles(:b, :z => [1], :x => [1])).all,
        ) == [:x, :y, :z]

        @test haskey(p, :id) && haskey(AllParticles(pcoll), :id)
        @test !haskey(p, :vel) && !haskey(AllParticles(pcoll), :vel)

        @test all(val === p[key] for (key, val) in zip(keys(p), values(p)))
        @test all(val === p[key] for (key, val) in pairs(p))

        @test_throws "Deleting a property of an AllParticles object is not allowed" delete!(p, :id)
        @test_throws "Selecting properties of an AllParticles object is not supported" p[[:id, :mass]]
        @test AllParticles(pcoll, (:dm,)) == AllParticles(pcoll, [:dm])

        @test_throws ErrorException copy(p)
        @test_throws ErrorException copy!(p, AllParticles(pcoll))
        @test_throws ErrorException copy!(p, dm)

        pc = Particles(:all)
        copy!(pc, p)
        collect(values(p)) # materializes properties in Dict
        @test pc.id == p.id
        @test pc.mass == p.mass
        @test pc.pos == p.pos
        @test all(isequal.(pc.temp, p.temp))
        @test all(isequal.(pc.zs, p.zs))
        @test pc.test == p.test

        copy!(pc, p, [:id, :mass, :temp])
        @test haskey.((pc,), [:id, :mass, :temp]) |> all
        @test !haskey(pc, :pos)
        @test isa.([pc.id, pc.mass, pc.temp], Array) |> all

        @test Particles(p, [:id, :mass, :temp]) == pc

        @test_throws ErrorException empty(p)
        @test_throws ErrorException empty!(p)

        @test !isempty(p)
        @test isempty(ParticleCollection() |> AllParticles)
        @test isempty(ParticleCollection(Particles(:dm), Particles(:gas)) |> AllParticles)

        @test p == AllParticles(pcoll)

        @test CP.particle_name(p) == "Particles"
        @test CP.particle_number(p) == 200

        list = [:id, :mass, :pos, :temp, :zs, :test]
        @test issetequal(propertynames(p), list)
        @test issetequal(propertynames(p, true), [fieldnames(AllParticles) |> collect; list])

        io = IOBuffer()
        show(io, "text/plain", p)
        @test String(take!(io)) == "all: 200 Particles\n id mass pos temp test zs"

        @test CP.particle_number(AllParticles(ParticleCollection())) == 0


        mask = isodd.(p.id)
        ind = findall(mask)
        @test_throws ErrorException p[mask]
        @test_throws ErrorException p[ind]


        # cover case where the dimension is not found from a vector or matrix
        # and where only one particle subtype exists
        pos = rand(3, 100)
        mass = rand()
        pc = ParticleCollection(Particles(:dm, :pos => pos, :mass => mass))
        ap = pc.all
        @test ap.pos == pos
        @test ap.mass == fill(mass, 100)



        # only certain particle types
        stars = Particles(:stars)
        stars.id = sample(1001:2000, 50; replace=false)
        stars.pos = rand(3, 50)
        stars.mass = rand(50)

        ptypes = [:dm, :stars]
        pcoll = ParticleCollection(dm, gas, stars)
        ap = AllParticles(pcoll, ptypes)

        @test CP.particle_number(ap) == 150
        @test Set(keys(ap)) == union([keys(pcoll[ptype]) for ptype in ptypes]...)
        @test !isempty(ap)
        @test_throws KeyError ap.blah
        @test_throws KeyError ap.temp
        @test_throws KeyError ap[:temp]
        @test ap == AllParticles(pcoll, ptypes)
        @test_throws "the particle collection does not have the particle type :bh" AllParticles(
            pcoll,
            [:dm, :bh],
        )
        @test ap != pcoll.all
        @test ap.pos == hcat(pcoll.dm.pos, pcoll.stars.pos)
        @test ap.id == vcat(pcoll.dm.id, pcoll.stars.id)
        @test ap.mass == vcat(pcoll.dm.mass, pcoll.stars.mass)
        @test all(collect(values(ap)) .=== collect(getindex.((ap,), keys(ap))))

        pcoll_empty = ParticleCollection(dm, gas, stars, Particles(:empty))
        @test isempty(AllParticles(pcoll_empty, [:empty]))

        pcoll_dims =
            ParticleCollection(Particles(:dm, :pos => rand(3, 4)), Particles(:gas, :pos => rand(2, 5)))
        @test_throws DimensionMismatch pcoll_dims.all.pos
        @test_throws "property :pos is a matrix with" pcoll_dims.all.pos
        pcoll_dims = ParticleCollection(Particles(:dm, :pos => rand(3, 4)), Particles(:gas, :pos => rand(5)))
        @test_throws "property :pos is a" pcoll_dims.all.pos
    end


    @testset "Particle Collection" begin
        dm = Particles(:dm)
        dm.id = sample(1:1000, 100; replace=false)
        dm.pos = rand(3, 100)
        dm.mass = Fill(1.5, 100)

        gas = Particles(:gas)
        gas.id = sample(1001:2000, 100; replace=false)
        gas.pos = rand(3, 100)

        @testset "ParticleCollection" begin
            pc = ParticleCollection()
            @test pc isa ParticleCollection{Particles}
            @test pc.particles == Dict{Symbol,Particles}()

            @test ParticleCollection(Particles) == pc

            pc = ParticleCollection(:dm => dm, :gas => gas)
            @test pc isa ParticleCollection{Particles}
            @test pc.particles == Dict{Symbol,Particles}(:dm => dm, :gas => gas)

            @test ParticleCollection(dm, gas) == pc

            @test redshift(pc) == 0

            pc = ParticleCollection(dm)
            pcc = copy(pc)
            @test pcc.particles[:dm] === pc.particles[:dm]
            pcc.particles[:dm] = gas
            @test pcc.particles[:dm] !== pc.particles[:dm]

            @test empty(pc) == ParticleCollection()

            pc = ParticleCollection(dm, gas)
            io = IOBuffer()
            show(io, "text/plain", pc)
            @test String(take!(io)) ==
                  "ParticleCollection\ndm: 100 Particles\n id mass pos\ngas: 100 Particles\n id pos"
        end

        @testset "RedshiftParticleCollection" begin
            z = 0.5

            pc = RedshiftParticleCollection(0.5)
            @test pc isa RedshiftParticleCollection{Particles}
            @test pc.particles == Dict{Symbol,Particles}()
            @test pc.z == z

            @test RedshiftParticleCollection(Particles, z) == pc

            pc = RedshiftParticleCollection(z, :dm => dm, :gas => gas)
            @test pc isa RedshiftParticleCollection{Particles}
            @test pc.particles == Dict{Symbol,Particles}(:dm => dm, :gas => gas)

            @test RedshiftParticleCollection(z, dm, gas) == pc

            @test redshift(pc) == z

            pc = RedshiftParticleCollection(z, dm)
            pcc = copy(pc)
            @test pcc.particles[:dm] === pc.particles[:dm]
            pcc.particles[:dm] = gas
            @test pcc.particles[:dm] !== pc.particles[:dm]

            @test empty(pc) == RedshiftParticleCollection(z)

            pc = RedshiftParticleCollection(z, dm, gas)
            io = IOBuffer()
            show(io, "text/plain", pc)
            @test String(take!(io)) ==
                  "ParticleCollection at z = $z\ndm: 100 Particles\n id mass pos\ngas: 100 Particles\n id pos"

            @test issetequal(propertynames(pc), [:z, :all, :dm, :gas])
            @test issetequal(propertynames(pc, true), [:z, :all, :particles, :dm, :gas])


            rpc = RedshiftParticleCollection(0, dm, gas)
            pc = ParticleCollection(dm, gas)
            @test rpc == pc && pc == rpc
            rpc = RedshiftParticleCollection(z, dm, gas)
            @test rpc != pc && pc != rpc
        end

        @testset "AbstractParticleCollection" begin
            pc = ParticleCollection(dm, gas)

            @test CP.get_particles(pc) === pc.particles

            @test getproperty(pc, :dm) === pc.particles[:dm]
            @test getproperty(pc, :particles) === pc.particles
            @test pc.dm === pc.particles[:dm]
            @test pc[:dm] === pc.particles[:dm]

            @test_throws ErrorException(
                "setfield!: immutable struct of type ParticleCollection cannot be changed",
            ) pc.particles = Dict{Symbol,Particles}()
            pc.dm = gas
            @test pc[:dm] === gas

            pc[:dm] = dm
            @test pc.dm === dm

            @test pc.all == AllParticles(pc)
            @test_throws ErrorException pc.all = dm
            @test_throws KeyError pc[:all]

            @test keys(pc) == keys(pc.particles)
            @test haskey(pc, :dm)
            @test !haskey(pc, :stars)
            @test !haskey(pc, :particles)

            @test values(pc) == values(pc.particles)

            @test issetequal(propertynames(pc), [:all, :dm, :gas])

            pcc = deepcopy(pc)
            empty!(pcc)
            @test isempty(pcc.particles)
            @test isempty(pcc)

            @test !isempty(pc)

            copy!(pcc, pc)
            @test pcc !== pc && pcc == pc && !isempty(pcc)

            io = IOBuffer()
            CP.show_properties(io, "text/plain", pc)
            @test String(take!(io)) == "dm: 100 Particles\n id mass pos\ngas: 100 Particles\n id pos"
        end
    end


    @testset "Utils" begin
        @testset "Index particles" begin
            p = Particles(:dm)
            p.id = sample(1:1000, 100; replace=false)
            p.pos = rand(3, 100)
            p.mass = 4u"kg"
            p.mass2 = Fill(4u"kg", 100)

            mask = rand(100) .> 0.5
            ind = findall(mask)

            @test CP._applyind(p.mass, mask) == p.mass[mask]
            @test CP._applyind(p.mass2, mask) == collect(p.mass2)[mask]
            @test CP._applyind(p.id, mask) == p.id[mask]
            @test CP._applyind(p.pos, mask) == p.pos[:, mask]
            @test CP._applyind(p.mass, ind) == p.mass[ind]
            @test CP._applyind(p.mass2, ind) == collect(p.mass2)[mask]
            @test CP._applyind(p.id, ind) == p.id[ind]
            @test CP._applyind(p.pos, ind) == p.pos[:, ind]

            a = rand(45)
            b = rand(55)
            c = ApplyArray(vcat, a, b)
            @test CP._applyind(c, mask) == Array(c)[mask]
            @test CP._applyind(c, ind) == Array(c)[ind]

            a = rand(3, 45)
            b = rand(3, 55)
            c = ApplyArray(hcat, a, b)
            @test CP._applyind(c, mask) == Array(c)[:, mask]
            @test CP._applyind(c, ind) == Array(c)[:, ind]

            pc = CP.applyind(p, mask)
            @test pc.id == p.id[mask]
            @test pc.pos == p.pos[:, mask]
            @test pc.mass == p.mass[mask]
            @test pc.mass2 == collect(p.mass2)[mask]

            @test CP.applyind(p, ind) == pc
            @test p[ind] == pc
            @test p[mask] == pc

            pcc = deepcopy(p)
            CP.applyind!(pcc, mask)
            @test pcc == pc

            pcc = deepcopy(p)
            CP.applyind!(pcc, ind)
            @test pcc == pc

            pc = CP.applyind(p, mask; affect=[:pos, :mass, :mass2, :foo])
            @test !haskey(pc, :id)
            @test !haskey(pc, :foo)
            @test pc.pos == p.pos[:, mask]
            @test pc.mass == p.mass[mask]
            @test pc.mass2 == collect(p.mass2)[mask]


            pc = ParticleCollection(p)
            ap = pc.all
            @test_throws ErrorException CP.applyind(ap, ind)
            @test_throws ErrorException CP.applyind!(ap, ind)
            @test_throws ErrorException CP.applyind(ap, mask)
            @test_throws ErrorException CP.applyind!(ap, mask)
        end

        @testset "Remove particles" begin
            # like for arrays, the indices are unique and sorted, or a mask
            pd = Particles(
                :dm,
                :id => [1, 2, 3, 4],
                :pos => [1.0 2.0 3.0 4.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0],
            )
            @test CP.deleteat(pd, [1, 3]).id == [2, 4]
            @test CP.deleteat(pd, [true, false, false, true]).id == [2, 3]
            @test CP.removeind(pd, [true, false, false, true]; affect=[:id]).id == [2, 3]
            @test CP.deleteat(pd, Int[]) == pd
            @test_throws "the mask has length 3, but there are 4 particles" CP.deleteat(
                pd,
                [true, false, true],
            )
            @test_throws "indices must be unique and sorted" CP.deleteat(pd, [3, 1])
            @test_throws "indices must be unique and sorted" CP.deleteat(pd, [1, 1])
            pdd = deepcopy(pd)
            @test deleteat!(pdd, [true, false, true, false]) === pdd
            @test pdd.id == [2, 4] && pdd.pos[1, :] == [2.0, 4.0]
            @test CP.removeind!(pdd, [false, true]).id == [2]
            # the indices are checked before any property is changed, also for `Fill` properties
            pf = Particles(:dm, :id => [1, 2, 3, 4], :mass => Fill(1.0, 4))
            for (ind, err) in (
                ([4, 2], ArgumentError),
                ([1, 1], ArgumentError),
                ([0, 1], BoundsError),
                ([4, 5], BoundsError),
            )
                @test_throws err deleteat!(pf, ind)
                @test_throws err CP.removeind(pf, ind)
                @test length(pf.id) == length(pf.mass) == 4
            end

            p = Particles(:dm)
            p.id = sample(1:1000, 100; replace=false)
            p.pos = rand(3, 100)
            p.mass = 4u"kg"
            p.mass2 = Fill(4u"kg", 100)

            mask = rand(100) .> 0.5
            ind = findall(mask)

            @test_throws "indices must be unique and sorted" CP._removeind(p.id, [3, 2])
            @test_throws "indices must be unique and sorted" CP._removeind(p.pos, [2, 2])
            @test_throws BoundsError CP._removeind(p.id, [101])
            @test_throws BoundsError CP._removeind(p.pos, [0, 1])
            @test_throws "offset arrays are not supported" CP._removeind(OffsetArray(p.id, -1), [1])
            @test_throws "offset arrays are not supported" CP._removeind(OffsetArray(p.pos, 0, -1), [1])
            @test CP._removeind(p.mass, ind) == deleteat!(collect(p.mass), ind)
            @test CP._removeind(p.mass2, ind) == deleteat!(collect(p.mass2), ind)
            @test CP._removeind(p.id, ind) == deleteat!(copy(p.id), ind)
            posremoved = CP._removeind(p.pos, ind)
            @test posremoved[1, :] == deleteat!(p.pos[1, :], ind)
            @test posremoved[2, :] == deleteat!(p.pos[2, :], ind)
            @test posremoved[3, :] == deleteat!(p.pos[3, :], ind)

            a = rand(45)
            b = rand(55)
            c = ApplyArray(vcat, a, b)
            @test CP._removeind(c, ind) == deleteat!(Array(c), ind)

            a = rand(3, 45)
            b = rand(3, 55)
            c = ApplyArray(hcat, a, b)
            cremoved = CP._removeind(c, ind)
            carray = Array(c)
            @test cremoved[1, :] == deleteat!(carray[1, :], ind)
            @test cremoved[2, :] == deleteat!(carray[2, :], ind)
            @test cremoved[3, :] == deleteat!(carray[3, :], ind)

            pc = CP.applyind(p, .~mask)

            @test CP.removeind(p, ind) == pc

            pcc = deepcopy(p)
            CP.removeind!(pcc, ind)
            @test pcc == pc

            affect = [:pos, :mass, :mass2, :foo]
            pc = CP.removeind(p, ind; affect)
            @test pc == CP.applyind(p, .~mask; affect)

            @test CP.deleteat(p, ind) == CP.removeind(p, ind)
            pc = deepcopy(p)
            @test CP.deleteat!(pc, ind) == CP.removeind(p, ind)


            pc = ParticleCollection(p)
            ap = pc.all
            @test_throws Exception CP.removeind(ap, ind)
            @test_throws Exception CP.removeind!(ap, ind)
        end

        @testset "Find all in" begin
            @test CP.findall_in_sorted(collect(1:1_000_001), [2_000_000]) == Int[]

            a = sample(1:10000, 6000; replace=false)
            set = sample(1:10000, 100; replace=false)
            inboth = intersect(a, set)

            ind = CP.findall_in(a, set)
            @test length(ind) == length(inboth)
            @test issetequal(a[ind], inboth)
            @test CP.findall_in(a, Set(set)) == ind

            sort!(a)
            sort!(set)
            ind = CP.findall_in(a, set)
            @test length(ind) == length(inboth)
            @test issetequal(a[ind], inboth)
            @test CP.findall_in(a, Set(set)) == ind
            @test CP.findall_in_sorted(a, set) == ind

            alarge = collect(1:1_200_000)
            alarge2 = collect(200_000:1_600_000)
            setlarge = sample(1:1_200_000, 100_000; replace=false) |> sort!
            inboth = intersect(alarge, setlarge)
            inboth2 = intersect(alarge2, setlarge)

            ind = CP.findall_in(alarge, setlarge)
            @test length(ind) == length(inboth)
            @test issetequal(alarge[ind], inboth)
            @test CP.findall_in(alarge, Set(setlarge)) == ind

            ind = CP.findall_in(alarge2, setlarge)
            @test length(ind) == length(inboth2)
            @test issetequal(alarge2[ind], inboth2)
            @test CP.findall_in(alarge2, Set(setlarge)) == ind

            # few values compared with the array are searched one after another
            agallop = sort!(sample(1:100_000, 20_000; replace=false))
            for setgallop in (
                sort!(sample(1:100_000, 100; replace=false)),
                [0; agallop[[1, 2, 5_000, 20_000]]; 100_001],
                [100_001, 100_002],
            )
                ind = CP.findall_in_sorted(agallop, setgallop)
                @test ind == CP.findall_in(agallop, Set(setgallop))
                @test issetequal(agallop[ind], intersect(agallop, setgallop))
            end
            # IDs with high bits set as flags, and IDs near the largest UInt64
            aflags = [1:20_000; 2^60 .+ (1:2_000); 2^61 .+ (1:2_000)]
            aunsigned = typemax(UInt64) .- UInt64.(20_000:-1:0)
            for (agal, setgal) in (
                (aflags, [5, 19_999, 2^60 + 1, 2^60 + 1_000, 2^61 + 2_000, 2^62]),
                (aunsigned, aunsigned[[1, 7, 15_000, 20_001]]),
            )
                ind = CP.findall_in_sorted(agal, setgal)
                @test ind == CP.findall_in(agal, Set(setgal))
                @test agal[ind] == setgal ∩ agal
            end

            # test empty arrays
            @test CP.findall_in_sorted([], []) |> isempty
            @test CP.findall_in_sorted(a, []) |> isempty
            @test CP.findall_in_sorted([], set) |> isempty

            @test CP.findall_in([], Set([])) |> isempty
            @test CP.findall_in(a, Set([])) |> isempty
            @test CP.findall_in([], Set(set)) |> isempty

            # repeated values
            @test CP.findall_in([1, 2, 2, 3], [2]) == [2, 3]
            @test CP.findall_in([3, 2, 2, 1], [2]) == [2, 3]
            @test CP.findall_in([1, 2, 3], [2, 2, 3]) == [2, 3]
            @test CP.findall_in([1, 2, 3, 3], [3, 3]) == [3, 4]
            arep = sort!(rand(1:1000, 2000))
            setrep = sort!(rand(1:1000, 500))
            @test CP.findall_in(arep, setrep) == findall(in(Set(setrep)), arep)

            # more than 10^6 values in `a`, all larger than the values in `set`
            @test CP.findall_in_sorted(collect(11:1_000_011), [1, 2, 3]) |> isempty

            @test_throws "offset arrays are not supported" CP.findall_in_sorted(
                OffsetArray([1, 2, 3], -1),
                [2],
            )
        end

        @testset "Unitful operations" begin
            v1, v2 = Float32[1, 2], Float32[3]
            av = ApplyArray(vcat, v1, v2)
            @test CP.product_preserve_type!(av, 2) === av
            @test v1 == [2, 4] && v2 == [6] && eltype(v1) === Float32

            a = rand(100)
            au = a * u"m"
            af = convert(Vector{Float32}, a)
            afu = af * u"m"
            b = rand()

            @test CP.product_preserve_type(a, b) == a .* b
            @test CP.product_preserve_type(au, b) == au .* b
            @test CP.product_preserve_type(af, b) == af .* convert(Float32, b)
            @test CP.product_preserve_type(afu, b) == afu .* convert(Float32, b)

            ac = copy(a)
            CP.product_preserve_type!(ac, b)
            @test ac == a .* b

            auc = copy(au)
            CP.product_preserve_type!(auc, b)
            @test auc == au .* b

            afc = copy(af)
            CP.product_preserve_type!(afc, b)
            @test afc == af .* convert(Float32, b)

            afuc = copy(afu)
            CP.product_preserve_type!(afuc, b)
            @test afuc == afu .* convert(Float32, b)
        end

        @testset "Lazy ustrip" begin
            @test CP.ustrip_lazy(3) == 3
            @test CP.ustrip_lazy(u"m", [1, 2]u"km") == [1000, 2000]
            ak = [1.0, 2.0]u"km"
            @test CP.uconvert_lazy(u"m", ak) == [1000.0, 2000.0]u"m"
            @test ak == [1.0, 2.0]u"km" # the input is not modified

            a = rand(4)
            b = rand(3)
            au = a * u"m"
            bu = b * u"m"
            @test CP.ustrip_lazy(a) === a
            @test CP.ustrip_lazy(au) == a
            @test CP.ustrip_lazy(Diagonal(au)) == Diagonal(a)
            @test CP.ustrip_lazy(Bidiagonal(au, bu, :U)) == Bidiagonal(a, b, :U)
            @test CP.ustrip_lazy(Tridiagonal(bu, au, bu)) == Tridiagonal(b, a, b)
            @test CP.ustrip_lazy(SymTridiagonal(au, bu)) == SymTridiagonal(a, b)

            auview = @view au[1:3]
            @test CP.ustrip_lazy(auview) == a[1:3]

            c = vcat(a, b)
            cu = ApplyArray(vcat, au, bu)
            @test CP.ustrip_lazy(cu) == c

            c = fill(2.5, 4)
            cu = Fill(2.5u"m", 4)
            @test CP.ustrip_lazy(cu) == c

            auf = rand(Float32, 4) * u"m"
            au_strip = CP.ustrip_lazy(u"km", au)
            auf_strip = CP.ustrip_lazy(u"km", auf)
            @test au_strip ≈ ustrip(au ./ 1000)
            @test eltype(au_strip) === Float64
            @test auf_strip ≈ ustrip(auf ./ 1000)
            @test eltype(auf_strip) === Float32

            auc = copy(au)
            aufc = copy(auf)
            auc_strip = CP.ustrip_lazy!(u"km", auc)
            aufc_strip = CP.ustrip_lazy!(u"km", aufc)
            @test auc_strip == au_strip
            @test aufc_strip == auf_strip
            @test CP.ustrip_lazy(auc) == au_strip
            @test CP.ustrip_lazy(aufc) == auf_strip

            auc = copy(au)
            aufc = copy(auf)
            auc_strip = CP.ustrip_lazy(u"m", auc)
            aufc_strip = CP.ustrip_lazy(u"m", aufc)
            @test auc_strip ≈ ustrip.(u"m", au)
            @test aufc_strip ≈ ustrip.(u"m", auf)
            @test auc == au
            @test aufc == auf

            auc = copy(au)
            aufc = copy(auf)
            auc_strip = CP.ustrip_lazy(u"km", auc)
            aufc_strip = CP.ustrip_lazy(u"km", aufc)
            @test auc_strip ≈ ustrip.(u"km", au)
            @test aufc_strip ≈ ustrip.(u"km", auf)
            @test auc == au
            @test aufc == auf

            ac = copy(a)
            @test CP.ustrip_lazy(u"m", ac) === ac == a
            @test CP.ustrip_lazy(u"m", ac[1]) === ac[1]

            auc = copy(au)
            aufc = copy(auf)
            auc_conv = CP.uconvert_lazy!(u"km", auc)
            aufc_conv = CP.uconvert_lazy!(u"km", aufc)
            @test auc_conv ≈ uconvert.(u"km", au)
            @test aufc_conv ≈ uconvert.(u"km", auf)
            @test CP.ustrip_lazy(auc) == CP.ustrip_lazy(auc_conv)
            @test CP.ustrip_lazy(aufc) == CP.ustrip_lazy(aufc_conv)

            auc = copy(au)
            aufc = copy(auf)
            auc_conv = CP.uconvert_lazy!(u"m", auc)
            aufc_conv = CP.uconvert_lazy!(u"m", aufc)
            @test auc_conv ≈ uconvert.(u"m", au)
            @test aufc_conv ≈ uconvert.(u"m", auf)
            @test CP.ustrip_lazy(auc) == CP.ustrip_lazy(auc_conv)
            @test CP.ustrip_lazy(aufc) == CP.ustrip_lazy(aufc_conv)

            au = rand(4) * u"°C"
            auf = rand(Float32, 4) * u"°C"
            auc = copy(au)
            aufc = copy(auf)
            auc_conv = CP.uconvert_lazy!(u"K", auc)
            aufc_conv = CP.uconvert_lazy!(u"K", aufc)
            @test auc_conv ≈ uconvert.(u"K", au)
            @test aufc_conv ≈ uconvert.(u"K", auf)
            @test CP.ustrip_lazy(auc) == CP.ustrip_lazy(auc_conv)
            @test CP.ustrip_lazy(aufc) == CP.ustrip_lazy(aufc_conv)

            # test Int units
            @test CP.ustrip_lazy(u"g", 2u"g") === 2
            # TODO: the following still errors
            #@test CP.ustrip_lazy(u"g", 2u"kg") ≈ 0.002
        end

        @testset "Dimensions" begin
            @test CP.get_dims(:edgeon) == CP.get_dims(:xz) == CP.get_dims([1, 3]) == [1, 3]
            @test CP.get_dims(:sideon) == CP.get_dims(:yz) == CP.get_dims([2, 3]) == [2, 3]
            @test CP.get_dims(:faceon) == CP.get_dims(:xy) == CP.get_dims([1, 2]) == [1, 2]
            @test CP.get_dims(:yx) == [2, 1]
            @test CP.get_dims(:zx) == [3, 1]
            @test CP.get_dims(:zy) == [3, 2]
            @test_throws "The projection `:test` is not valid" CP.get_dims(:test)

            @test CP.get_losdim(:edgeon) == CP.get_losdim(:xz) == CP.get_losdim([1, 3]) == 2
            @test CP.get_losdim(:sideon) == CP.get_losdim(:yz) == CP.get_losdim([2, 3]) == 1
            @test CP.get_losdim(:faceon) == CP.get_losdim(:xy) == CP.get_losdim([1, 2]) == 3
            @test CP.get_losdim(:zx) == CP.get_losdim([3, 1]) == 2
            @test CP.get_losdim(:zy) == CP.get_losdim([3, 2]) == 1
            @test CP.get_losdim(:yx) == CP.get_losdim([2, 1]) == 3
            @test_throws "The projection `:test` is not valid" CP.get_losdim(:test)
        end
    end


    @testset "Transformations" begin
        @testset "Rotation" begin
            rotmat = rand(RotMatrix{3})
            a1, a2 = rand(3, 2), rand(3, 4)
            expected = rotmat * hcat(a1, a2)
            am = ApplyArray(hcat, a1, a2)
            @test CP.matrix_rotate!(am, rotmat) === am
            @test a1 ≈ expected[:, 1:2] && a2 ≈ expected[:, 3:6]

            a = rand(3, 100)
            au = a * u"m"

            arot = rotmat * a
            aurot = rotmat * au

            @test CP.matrix_rotate(a, rotmat) == arot
            @test CP.matrix_rotate(au, rotmat) == aurot

            ac = copy(a)
            CP.matrix_rotate!(ac, rotmat)
            @test ac == arot

            auc = copy(au)
            CP.matrix_rotate!(auc, rotmat)
            @test auc == aurot

            ac = similar(a)
            CP.matrix_rotate!(ac, a, rotmat)
            @test ac == arot

            auc = similar(au)
            CP.matrix_rotate!(auc, au, rotmat)
            @test auc == aurot


            @testset "Particle Rotation" begin
                p = Particles(:dm)
                p.pos = copy(au)
                p.vel = copy(a)

                pc = rotate(p, rotmat, :pos)
                @test p.pos == au
                @test pc.pos == aurot
                @test p.vel === pc.vel == a

                pc = rotate(p, rotmat)
                @test p.pos == au
                @test pc.pos == aurot
                @test p.vel == a
                @test pc.vel == arot


                pc = deepcopy(p)
                rotate!(pc, rotmat, :vel)
                @test pc.pos == au
                @test pc.vel == arot

                pc = deepcopy(p)
                rotate!(pc, rotmat)
                @test pc.pos == aurot
                @test pc.vel == arot

                pn = Particles(:dm, :pos => NamedRowArray(copy(au), [:a, :b, :c]))
                pnrot = rotate(pn, rotmat)
                @test pnrot.pos isa NamedRowMatrix
                @test pnrot.pos == aurot
                @test pnrot.pos_b == aurot[2, :]
            end


            @testset "Particle Collection Rotation" begin
                dm = Particles(:dm)
                dm.pos = copy(au)
                dm.vel = copy(a)
                gas = Particles(:gas)
                gas.pos = copy(au)
                gas.vel = copy(a)

                pc = ParticleCollection(dm, gas)

                pcc = rotate(pc, rotmat, :pos)
                @test pc.dm.pos == pc.gas.pos == au
                @test pcc.dm.pos == pcc.gas.pos == aurot
                @test pc.dm.vel === pcc.dm.vel == a

                pcc = rotate(pc, rotmat)
                @test pc.dm.pos == pc.gas.pos == au
                @test pcc.dm.pos == pcc.gas.pos == aurot
                @test pc.dm.vel == pc.gas.vel == a
                @test pcc.dm.vel == pcc.gas.vel == arot


                pcc = deepcopy(pc)
                rotate!(pcc, rotmat, :vel)
                @test pcc.dm.pos == pcc.gas.pos == au
                @test pcc.dm.vel == pcc.gas.vel == arot

                pcc = deepcopy(pc)
                rotate!(pcc, rotmat)
                @test pcc.dm.pos == pcc.gas.pos == aurot
                @test pcc.dm.vel == pcc.gas.vel == arot


                pccc = deepcopy(pc)
                ap = pccc.all
                @test_throws ErrorException rotate(ap, rotmat)

                @test_throws "Transforming an AllParticles object in place is not allowed" rotate!(ap, rotmat)
                @test_throws "Transforming an AllParticles object in place is not allowed" rotate!(
                    ap,
                    rotmat,
                    :pos,
                )
            end
        end

        @testset "Translations" begin
            da = rand(3)
            dau = rand(3) * u"m"
            a = rand(3, 100)
            au = a * u"m"

            atrans = a .+ da
            autrans = au .+ dau

            @testset "Periodic element types" begin
                p = Particles(:dm, :pos => Float32[0.1 0.9; 0.5 0.5; 0.5 0.5])
                pt = translate_periodic(p, [0.0, 0.5, 0.5], 1.0)
                @test pt.pos isa Matrix{Float32}
                @test pt.pos ≈ [0.1 -0.1; 0.5 0.5; 0.5 0.5]
                @test translate_periodic_to_center(p, [0.0, 0.5, 0.5], 1.0).pos isa Matrix{Float32}
                @test translate_periodic(p, [0.0, 0.5, 0.5], [1.0, 1.0, 1.0]).pos == pt.pos
                pu = Particles(:dm, :pos => Float32[0.1 0.9; 0.5 0.5; 0.5 0.5]u"m")
                ptu = translate_periodic(pu, [0.0, 0.5, 0.5]u"m", 0.001u"km")
                @test eltype(ptu.pos) == typeof(1.0f0u"m")
                @test ptu.pos ≈ [0.1 -0.1; 0.5 0.5; 0.5 0.5]u"m"
                @test translate_periodic!(deepcopy(pu), [0.0, 0.5, 0.5]u"m", 0.001u"km") == ptu
            end

            @testset "Particle Translations" begin
                p = Particles(:dm)
                p.pos = copy(au)
                p.vel = copy(a)

                pc = translate(p, dau)
                @test p.pos == au
                @test pc.pos == autrans
                @test p.vel === pc.vel == a

                pc = translate(p, da, :vel)
                @test p.pos === pc.pos == au
                @test p.vel == a
                @test pc.vel == atrans

                pc = deepcopy(p)
                translate!(pc, dau)
                @test pc.pos == autrans
                @test pc.vel == a

                pc = deepcopy(p)
                translate!(pc, da, :vel)
                @test pc.pos == au
                @test pc.vel == atrans

                # periodic translations
                period, period_half = 10, 5
                @test CP._translate_periodic(1, 2, period) == 1
                @test CP._translate_periodic(8, 2, period, period_half) == -2
                @test CP._translate_periodic(2, 8, period, period_half) == 12

                o = oneunit(eltype(dau))

                pc = translate_periodic(p, dau, o)
                @test all(dau .- 0.5o .≤ minimum(pc.pos; dims=2)) &&
                      all(maximum(pc.pos; dims=2) .≤ dau .+ 0.5o)

                pc = deepcopy(p)
                translate_periodic!(pc, dau, o)
                @test all(dau .- 0.5o .≤ minimum(pc.pos; dims=2)) &&
                      all(maximum(pc.pos; dims=2) .≤ dau .+ 0.5o)

                pcc = translate_periodic_to_center(p, dau, o)
                @test pcc == translate(pc, -dau)

                pcc = deepcopy(p)
                translate_periodic_to_center!(pcc, dau, o)
                @test pcc == translate(pc, -dau)
            end

            @testset "Particle Collection Translations" begin
                dm = Particles(:dm)
                dm.pos = copy(au)
                dm.vel = copy(a)
                gas = Particles(:gas)
                gas.pos = copy(au)
                gas.vel = copy(a)

                pc = ParticleCollection(dm, gas)

                pcc = translate(pc, dau)
                @test pc.dm.pos == pc.gas.pos == au
                @test pcc.dm.pos == pcc.gas.pos == autrans
                @test pc.dm.vel === pcc.dm.vel == a

                pcc = translate(pc, da, :vel)
                @test pc.dm.pos === pcc.dm.pos == au
                @test pc.dm.vel == pc.gas.vel == a
                @test pcc.dm.vel == pcc.gas.vel == atrans

                pcc = deepcopy(pc)
                translate!(pcc, dau)
                @test pcc.dm.pos == pcc.gas.pos == autrans
                @test pcc.dm.vel == pcc.gas.vel == a

                pcc = deepcopy(pc)
                translate!(pcc, da, :vel)
                @test pcc.dm.pos == pcc.gas.pos == au
                @test pcc.dm.vel == pcc.dm.vel == atrans


                pccc = deepcopy(pc)
                ap = pccc.all
                @test_throws ErrorException translate(ap, da)

                msg = "Transforming an AllParticles object in place is not allowed"
                @test_throws msg translate!(ap, dau)
                @test_throws msg translate!(ap, da, :vel)
                @test_throws msg translate_periodic!(ap, dau, oneunit(eltype(dau)))
                @test_throws msg translate_periodic_to_center!(ap, dau, oneunit(eltype(dau)), :pos)
                @test pccc == pc

                o = oneunit(eltype(dau))

                pcc = translate_periodic(pc, dau, o)
                @test pcc.dm == translate_periodic(pc.dm, dau, o)
                @test pcc.gas == translate_periodic(pc.gas, dau, o)

                pccc = deepcopy(pc)
                translate_periodic!(pccc, dau, o)
                @test pccc == pcc

                pcc = translate_periodic_to_center(pc, dau, o)
                @test pcc.dm == translate_periodic_to_center(pc.dm, dau, o)
                @test pcc.gas == translate_periodic_to_center(pc.gas, dau, o)

                pccc = deepcopy(pc)
                translate_periodic_to_center!(pccc, dau, o)
                @test pccc == pcc
            end
        end


        @testset "Comoving" begin
            z = 1.5
            a = rand(Float32, 3, 100)
            au = a * u"m"
            n = rand(Float32, 100)
            nu = n * u"m^-3"
            m = copy(n)
            m2 = Fill(1.5, 100)

            propexp = [(:pos, 1), (:vel, 1), (:n, -3)]

            acom = a .* (1 + z)
            aucom = au .* (1 + z)
            ncom = n .* (1 + z)^-3
            nucom = nu .* (1 + z)^-3

            aphys = a ./ (1 + z)
            auphys = au ./ (1 + z)
            nphys = n ./ (1 + z)^-3
            nuphys = nu ./ (1 + z)^-3

            @testset "Particle Comoving" begin
                p = Particles(:dm)
                p.pos = a
                p.n = n
                p.mass = m
                p.mass2 = m2

                @test a .* CP.factor_to_comoving(z, 1) ≈ acom
                @test n .* CP.factor_to_comoving(z, -3) ≈ ncom
                @test a .* CP.factor_to_physical(z, 1) ≈ aphys
                @test n .* CP.factor_to_physical(z, -3) ≈ nphys

                pc = to_comoving(p, z; propexp)
                @test pc.pos ≈ acom
                @test pc.n ≈ ncom
                @test pc.mass ≈ m
                @test pc.mass2 ≈ m2

                pcc = deepcopy(p)
                to_comoving!(pcc, z; propexp)
                @test pcc == pc

                pc = to_physical(p, z; propexp)
                @test pc.pos ≈ aphys
                @test pc.n ≈ nphys
                @test pc.mass ≈ m
                @test pc.mass2 ≈ m2

                pcc = deepcopy(p)
                to_physical!(pcc, z; propexp)
                @test pcc == pc

                p = Particles(:dm)
                p.pos = au
                p.n = nu
                p.mass = m
                p.mass2 = m2

                pc = to_comoving(p, z; propexp)
                @test pc.pos ≈ aucom
                @test pc.n ≈ nucom
                @test pc.mass ≈ m
                @test pc.mass2 ≈ m2

                pcc = deepcopy(p)
                to_comoving!(pcc, z; propexp)
                @test pcc == pc

                pc = to_physical(p, z; propexp)
                @test pc.pos ≈ auphys
                @test pc.n ≈ nuphys
                @test pc.mass ≈ m
                @test pc.mass2 ≈ m2

                pcc = deepcopy(p)
                to_physical!(pcc, z; propexp)
                @test pcc == pc
            end

            @testset "Particle Collection Comoving" begin
                dm = Particles(:dm)
                dm.pos = copy(au)
                dm.n = copy(n)
                dm.mass = copy(m)
                dm.mass2 = copy(m2)
                gas = Particles(:gas)
                gas.pos = copy(a)
                gas.n = copy(nu)
                gas.mass = copy(m)

                pc = RedshiftParticleCollection(z, dm, gas)

                pcc = to_comoving(pc; propexp)
                @test pcc.dm == to_comoving(dm, z; propexp)
                @test pcc.gas == to_comoving(gas, z; propexp)

                pccc = deepcopy(pc)
                to_comoving!(pccc; propexp)
                @test pccc == pcc

                pcc = to_physical(pc; propexp)
                @test pcc.dm == to_physical(dm, z; propexp)
                @test pcc.gas == to_physical(gas, z; propexp)

                pccc = deepcopy(pc)
                to_physical!(pccc; propexp)
                @test pccc == pcc


                pccc = deepcopy(pc)
                ap = pccc.all
                @test_throws ErrorException to_comoving(ap, z; propexp)
                @test_throws ErrorException to_physical(ap, z; propexp)

                @test_throws "Transforming an AllParticles object in place is not allowed" to_comoving!(
                    ap,
                    z;
                    propexp,
                )
                @test_throws "Transforming an AllParticles object in place is not allowed" to_physical!(ap, z)
                @test pccc == pc
            end

            @testset "Integer redshift" begin
                p = Particles(:dm, :pos => ones(3, 2), :n => ones(2))
                @test to_comoving(p, 1; propexp).n ≈ fill(1 / 8, 2)
                @test to_physical(p, 1; propexp).n ≈ fill(8.0, 2)
                pc = RedshiftParticleCollection(1, :dm => p)
                @test to_comoving(pc; propexp).dm.n ≈ fill(1 / 8, 2)
                @test CP.factor_to_comoving(1, -3) ≈ 1 / 8
                @test CP.factor_to_physical(1, -3) ≈ 8
            end
        end
    end


    @testset "Explicitly named properties" begin
        R = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
        Δx = [1.0, 0.0, 0.0]
        dm = Particles(:dm, :pos => [1.0 2.0; 0.0 0.0; 0.0 0.0], :mass => [1.0, 2.0])
        gas = Particles(:gas, :pos => [1.0 2.0; 0.0 0.0; 0.0 0.0], :vel => [1.0 2.0; 0.0 0.0; 0.0 0.0])
        pc = RedshiftParticleCollection(1.0, dm, gas)

        # without names, the missing default properties are skipped
        @test rotate(dm, R).pos == R * dm.pos
        @test rotate(pc, R).dm.pos == R * dm.pos
        @test to_physical(dm, 1.0).pos == dm.pos ./ 2

        msg = "the particles do not have the property :vel"
        @test_throws msg rotate(dm, R, :vel)
        @test_throws msg rotate(dm, R, [:pos, :vel])
        @test_throws msg rotate!(copy(dm), R, :vel)
        @test_throws msg translate(dm, Δx, :vel)
        @test_throws msg translate!(copy(dm), Δx, :vel)
        @test_throws msg translate_periodic(dm, Δx, 10.0, :vel)
        @test_throws msg translate_periodic!(copy(dm), Δx, 10.0, :vel)
        @test_throws msg translate_periodic_to_center(dm, Δx, 10.0, :vel)
        @test_throws msg translate_periodic_to_center!(copy(dm), Δx, 10.0, :vel)

        # explicitly named properties that exist
        P = 10.0
        @test translate_periodic(dm, Δx, P, :pos) == translate_periodic(dm, Δx, P)
        @test translate_periodic(pc, Δx, P, :pos) == translate_periodic(pc, Δx, P)
        @test translate_periodic!(deepcopy(dm), Δx, P, :pos) == translate_periodic(dm, Δx, P)
        @test translate_periodic!(deepcopy(pc), Δx, P, :pos) == translate_periodic(pc, Δx, P)
        @test translate_periodic_to_center(dm, Δx, P, :pos) == translate_periodic_to_center(dm, Δx, P)
        @test translate_periodic_to_center(pc, Δx, P, :pos) == translate_periodic_to_center(pc, Δx, P)
        @test translate_periodic_to_center!(deepcopy(pc), Δx, P, :pos) ==
              translate_periodic_to_center(pc, Δx, P)

        # in collections, a named property must exist for at least one particle type
        @test rotate(pc, R, :vel).gas.vel == R * gas.vel
        @test rotate(pc, R, :vel).dm == dm
        @test translate(pc, Δx, :vel).gas.vel == gas.vel .+ Δx
        @test to_physical(pc; propexp=[(:vel, 1)]).gas.vel == gas.vel ./ 2

        # `propexp` configures the conversion, so its missing properties are skipped
        @test to_physical(dm, 1.0; propexp=[(:pos, 1), (:temp, 1)]).pos == dm.pos ./ 2
        @test to_physical(pc; propexp=[(:temp, 1)]) == pc
        msg = "no particle type in the collection has the property :temp"
        @test_throws msg rotate(pc, R, :temp)
        @test_throws msg rotate!(deepcopy(pc), R, [:pos, :temp])
        @test_throws msg translate(pc, Δx, :temp)
        @test_throws msg translate!(deepcopy(pc), Δx, :temp)
        @test_throws msg translate_periodic(pc, Δx, 10.0, :temp)
        @test_throws msg translate_periodic!(deepcopy(pc), Δx, 10.0, :temp)
        @test_throws msg translate_periodic_to_center(pc, Δx, 10.0, :temp)
        @test_throws msg translate_periodic_to_center!(deepcopy(pc), Δx, 10.0, :temp)
    end

    @testset "Misc Operations" begin
        ids = sample(1:1000, 100; replace=false)
        a = rand(3, 100)
        bu = rand(100) * u"kg"
        cu = Fill(1.5u"kg", 100)

        p = Particles(:dm)
        p.id = ids
        p.pos = copy(a)
        p.mass = copy(bu)
        p.mass2 = copy(bu)


        @testset "Particle Sorting" begin
            pc = sort(p, :id)
            @test issorted(pc.id)
            @test p.id == ids
            ind = searchsortedfirst(pc.id, p.id[1])
            @test pc.pos[:, ind] == p.pos[:, 1]
            @test pc.mass[ind] == p.mass[1]
            @test pc.mass2[ind] == p.mass2[1]

            pc = sort(p, :mass; affect=[:mass, :mass2, :pos], alg=RadixSort)
            @test issorted(pc.mass)
            @test haskey(pc, :pos)
            @test haskey(pc, :mass2)
            @test !haskey(pc, :id)

            pc = sort(p, :mass; affect=[:pos], alg=RadixSort)
            @test !haskey(pc, :mass)

            pc = sort(p, :mass2; affect=[:pos], alg=RadixSort)
            @test !haskey(pc, :mass2)

            pc = deepcopy(p)
            sort!(pc, :id; alg=RadixSort)
            @test issorted(pc.id)
            ind = searchsortedfirst(pc.id, p.id[1])
            @test pc.pos[:, ind] == p.pos[:, 1]
            @test pc.mass[ind] == p.mass[1]
            @test pc.mass2[ind] == p.mass2[1]
        end

        @testset "Particle Collection Sorting" begin
            dm = p
            gas = Particles(:gas, deepcopy(p.props))
            pc = ParticleCollection(dm, gas)

            pcc = sort(pc, :id)
            @test pc != pcc
            @test pcc.dm == sort(dm, :id)
            @test pcc.gas == sort(gas, :id)

            affect = [:mass, :pos]
            pcc = sort(pc, :mass; affect, alg=RadixSort)
            @test pcc.dm == sort(dm, :mass; affect)
            @test pcc.gas == sort(gas, :mass; affect)

            affect = [:mass2, :pos]
            pcc = sort(pc, :mass2; affect, alg=RadixSort)
            @test pcc.dm == sort(dm, :mass2; affect)
            @test pcc.gas == sort(gas, :mass2; affect)

            affect = [(:dm, [:mass, :pos]), (:gas, [:mass])]
            pcc = sort(pc, :mass; affect, alg=QuickSort)
            @test pcc.dm == sort(dm, :mass; affect=[:mass, :pos])
            @test pcc.gas == sort(gas, :mass; affect=[:mass])

            affect = [(:dm, [:mass2, :pos]), (:gas, [:mass2])]
            pcc = sort(pc, :mass2; affect, alg=QuickSort)
            @test pcc.dm == sort(dm, :mass2; affect=[:mass2, :pos])
            @test pcc.gas == sort(gas, :mass2; affect=[:mass2])

            affect = [:dm => [:mass, :pos], :gas => [:mass]]
            pcc = sort(pc, :mass; affect, alg=QuickSort)
            @test pcc.dm == sort(dm, :mass; affect=[:mass, :pos])
            @test pcc.gas == sort(gas, :mass; affect=[:mass])

            affect = [:dm => [:mass2, :pos], :gas => [:mass2]]
            pcc = sort(pc, :mass2; affect, alg=QuickSort)
            @test pcc.dm == sort(dm, :mass2; affect=[:mass2, :pos])
            @test pcc.gas == sort(gas, :mass2; affect=[:mass2])

            pcc = deepcopy(pc)
            sort!(pcc, :id; alg=RadixSort)
            @test pcc == sort(pc, :id)


            ap = pc.all
            @test_throws ErrorException sort(ap, :id; affect)
            @test_throws ErrorException sort!(ap, :id; alg=RadixSort)
        end

        @testset "Particle Filtering" begin
            massmin = 0.5u"kg"
            pc = filter(p -> p.mass .> massmin, p)
            @test all(pc.mass .> massmin)
            @test p.mass == bu
            ind = findfirst(>(massmin), p.mass)
            @test pc.pos[:, 1] == p.pos[:, ind]
            @test pc.id[1] == p.id[ind]

            pc = filter(p -> p.mass2 .> massmin, p)
            @test all(pc.mass2 .> massmin)
            @test p.mass2 == bu
            ind = findfirst(>(massmin), p.mass)
            @test pc.pos[:, 1] == p.pos[:, ind]
            @test pc.id[1] == p.id[ind]

            @test filter(p -> findall(p.mass .> massmin), p) == pc

            pc = filter(p -> p.mass .> massmin, p; affect=[:id, :mass])
            @test all(pc.mass .> massmin)
            @test haskey(pc, :id)
            @test !haskey(pc, :pos)

            pc = deepcopy(p)
            filter!(p -> p.mass .> massmin, pc)
            @test all(pc.mass .> massmin)
            @test p.mass == bu
            ind = findfirst(>(massmin), p.mass)
            @test pc.pos[:, 1] == p.pos[:, ind]
            @test pc.id[1] == p.id[ind]


            ids_wanted = sample(1:1000, 100; replace=false)

            pc = filter(p; ids=ids_wanted)
            @test all(in.(pc.id, (ids_wanted,)))
            @test !any(in.(setdiff(ids, pc.id), (ids_wanted,)))
            ind = findfirst(in(ids_wanted), p.id)
            @test pc.pos[:, 1] == p.pos[:, ind]
            @test pc.mass[1] == p.mass[ind]

            @test filter(p; ids=Set(ids_wanted)) == pc

            pc = filter(p; ids=ids_wanted, affect=[:id, :mass])
            @test all(in.(pc.id, (ids_wanted,)))
            @test !any(in.(setdiff(ids, pc.id), (ids_wanted,)))
            @test haskey(pc, :mass)
            @test !haskey(pc, :pos)

            pc = deepcopy(p)
            filter!(pc; ids=ids_wanted)
            @test all(in.(pc.id, (ids_wanted,)))
            @test !any(in.(setdiff(ids, pc.id), (ids_wanted,)))
            ind = findfirst(in(ids_wanted), p.id)
            @test pc.pos[:, 1] == p.pos[:, ind]
            @test pc.mass[1] == p.mass[ind]
            @test pc.mass2[1] == p.mass2[ind]

            @test filter!(deepcopy(p); ids=Set(ids_wanted)) == pc
        end

        @testset "Particle Collection Filtering" begin
            dm = p
            gas = Particles(:gas, deepcopy(p.props))
            pc = ParticleCollection(dm, gas)

            massmin = 0.5u"kg"
            f = p -> p.mass .> massmin
            pcc = filter(f, pc)
            @test pcc.dm == filter(f, dm)

            @test filter(p -> findall(p.mass .> massmin), pc) == pcc

            affect = [:id, :mass]
            pcc = filter(f, pc; affect)
            @test pcc.dm == filter(f, dm; affect)

            affect = [(:dm, [:id, :mass])]
            pcc = filter(f, pc; affect)
            @test pcc.dm == filter(f, dm; affect=[:id, :mass])
            @test !haskey(pcc, :gas)

            affect = [:dm => [:id, :mass, :mass2]]
            pcc = filter(f, pc; affect)
            @test pcc.dm == filter(f, dm; affect=[:id, :mass, :mass2])
            @test !haskey(pcc, :gas)

            pcc = deepcopy(pc)
            filter!(f, pcc)
            @test pcc == filter(f, pc)

            ids_wanted = sample(1:1000, 100; replace=false)

            pcc = filter(pc; ids=ids_wanted)
            @test pcc.dm == filter(dm; ids=ids_wanted)
            @test filter(pc; ids=Set(ids_wanted)) == pcc

            affect = [:id, :mass]
            pcc = filter(pc; ids=ids_wanted, affect)
            @test pcc.dm == filter(dm; ids=ids_wanted, affect)

            affect = [(:gas, [:id])]
            pcc = filter(pc; ids=ids_wanted, affect)
            @test !haskey(pcc, :dm)
            @test pcc.gas == filter(gas; ids=ids_wanted, affect=[:id])

            affect = [:gas => [:id]]
            pcc = filter(pc; ids=ids_wanted, affect)
            @test !haskey(pcc, :dm)
            @test pcc.gas == filter(gas; ids=ids_wanted, affect=[:id])

            pcc = deepcopy(pc)
            filter!(pcc; ids=ids_wanted)
            @test pcc == filter(pcc; ids=ids_wanted)

            @test filter!(deepcopy(pc); ids=Set(ids_wanted)) == pcc


            ap = pc.all
            @test_throws ErrorException filter(f, ap; affect)
            @test_throws ErrorException filter!(f, ap)
            @test_throws ErrorException filter(ap; ids=ids_wanted)
            @test_throws ErrorException filter!(ap; ids=ids_wanted)
        end

        @testset "Particle Removing" begin
            ids_remove = sample(1:1000, 100; replace=false)
            ids_keep = setdiff(1:1000, ids_remove)

            pc_check = filter(p; ids=ids_keep)

            @test delete(p; ids=ids_remove) == pc_check
            @test delete(p; ids=Set(ids_remove)) == pc_check

            pc = delete(p; ids=ids_remove, affect=[:id, :mass, :mass2])
            @test pc == filter(p; ids=ids_keep, affect=[:id, :mass, :mass2])


            pc = deepcopy(p)
            delete!(pc; ids=ids_remove)
            @test pc == pc_check

            @test delete!(deepcopy(p); ids=Set(ids_remove)) == pc_check
        end

        @testset "Particle Collection Removing" begin
            dm = p
            gas = Particles(:gas, deepcopy(p.props))
            pc = ParticleCollection(dm, gas)

            ids_remove = sample(1:1000, 100; replace=false)

            pcc = delete(pc; ids=ids_remove)
            @test pcc.dm == delete(dm; ids=ids_remove)
            @test delete(pc; ids=Set(ids_remove)) == pcc

            affect = [:id, :mass, :mass2]
            pcc = delete(pc; ids=ids_remove, affect)
            @test pcc.dm == delete(dm; ids=ids_remove, affect)

            affect = [(:gas, [:id])]
            pcc = delete(pc; ids=ids_remove, affect)
            @test !haskey(pcc, :dm)
            @test pcc.gas == delete(gas; ids=ids_remove, affect=[:id])

            affect = [:gas => [:id]]
            pcc = delete(pc; ids=ids_remove, affect)
            @test !haskey(pcc, :dm)
            @test pcc.gas == delete(gas; ids=ids_remove, affect=[:id])

            pcc = deepcopy(pc)
            delete!(pcc; ids=ids_remove)
            @test pcc == delete(pcc; ids=ids_remove)

            @test delete!(deepcopy(pc); ids=Set(ids_remove)) == pcc


            ap = pc.all
            @test_throws Exception delete(ap; ids=ids_remove)
            @test_throws Exception delete!(ap; ids=ids_remove)
        end
    end

    @testset "Geometry" begin
        @test_throws MethodError CP.geometry_enclosing_corners(IncompleteGeometry())
        @test_throws MethodError CP.mask_in!(falses(2), zeros(3, 2), IncompleteGeometry())
        @test_throws MethodError CP.mask_in(zeros(3, 2), IncompleteGeometry())
        # create square/cube/hypercube of positions between 0 and 1
        pos2 = reshape(Iterators.product(0:0.1:1, 0:0.1:1) |> collect, :)
        pos2 = reduce(hcat, getindex.(pos2, i) for i in eachindex(pos2[1]))'

        pos3 = reshape(Iterators.product(0:0.1:1, 0:0.1:1, 0:0.1:1) |> collect, :)
        pos3 = reduce(hcat, getindex.(pos3, i) for i in eachindex(pos3[1]))'

        pos4 = reshape(Iterators.product(0:0.1:1, 0:0.1:1, 0:0.1:1, 0:0.1:1) |> collect, :)
        pos4 = reduce(hcat, getindex.(pos4, i) for i in eachindex(pos4[1]))'

        @testset "Hyperrectangle" begin
            hrect = CosmoHyperrectangle(0.5rand(4), 0.5(1 .+ rand(4)))
            @test hrect isa CosmoHyperrectangle{Float64,4}

            hrect = CosmoHyperrectangle([0, 0, 0] .// 100, [15, 25, 20] .// 100)
            @test hrect isa CosmoHyperrectangle{Float64,3}
            @test hrect isa CosmoCuboid{Float64}

            # construct hyperrectangles from center and side lengths
            @test CosmoHyperrectangle([75, 125, 100] .// 1000, ([15, 25, 20] .// 100)...) == hrect
            @test CosmoCuboid([75, 125, 100] .// 1000, ([15, 25, 20] .// 100)...) == hrect
            @test CosmoRectangle([75, 125] .// 1000, ([15, 25] .// 100)...) ==
                  CosmoRectangle([0, 0] .// 100, [15, 25] .// 100)

            # test constructors
            @test CosmoHyperrectangle([0, 0, 0], [0.15, 0.25, 0.20]) isa CosmoCuboid{Float64}
            @test CosmoHyperrectangle{Float64,3}([0, 0, 0.0], [0.15, 0.25, 0.20]) isa CosmoCuboid{Float64}
            @test CosmoHyperrectangle{Float64,3}([0, 0, 0], [0.15, 0.25, 1 // 10]) isa CosmoCuboid{Float64}
            @test_throws "the corners must have length" CosmoHyperrectangle{Float64,4}(
                [0, 0, 0.0],
                [0.15, 0.25, 0.20],
            )
            @test CosmoCuboid([0, 0, 0], [0.15, 0.25, 0.20]) isa CosmoCuboid{Float64}
            @test_throws "the corners must have length" CosmoCuboid([0, 0], [0.15, 0.25])
            @test CosmoRectangle([0, 0], [0.25, 0.20]) isa CosmoRectangle{Float64}
            @test_throws "the corners must have length" CosmoRectangle([0, 0, 0], [0.15, 0.25, 0.20])
            @test_throws "the corners must have length" CosmoRectangle([0, 0], [0.15, 0.25, 0.20])
            @test CosmoCuboid{Float64}([0, 0, 0.0], [0.15, 0.25, 0.20]) isa CosmoCuboid{Float64}
            @test CosmoCuboid{Float32}([0, 0, 0], [0.15, 0.25, 1 // 10]) isa CosmoCuboid{Float32}
            @test CosmoRectangle{Float64}([0, 0.0], [0.25, 0.20]) isa CosmoRectangle{Float64}
            @test CosmoHyperrectangle([1, 1, 1]; halflengths=(1, 2, 3)) ==
                  CosmoHyperrectangle([1, 1, 1], 2, 4, 6)
            @test CosmoHyperrectangle([1, 1, 1]; halflengths=[1, 2, 3]) == CosmoCuboid([0, -1, -2], [2, 3, 4])
            @test CosmoCuboid([1, 1, 1]; halflengths=(1, 2, 3)) == CosmoCuboid([1, 1, 1], 2, 4, 6)
            @test CosmoRectangle([1, 1]; halflengths=(1, 2)) == CosmoRectangle([1, 1], 2, 4)
            @test CosmoHyperrectangle(zeros(4); halflengths=ones(4)) == CosmoHypercube(zeros(4), 1)
            @test CosmoCube(zeros(3), 1) == CosmoCuboid(zeros(3); halflengths=(1, 1, 1))
            @test_throws "the half lengths must have length 3 like the center, got length 2" CosmoCuboid(
                zeros(3);
                halflengths=(1, 1),
            )
            @test_throws "the corners must have length 3" CosmoCuboid(zeros(2); halflengths=(1, 1))
            @test CosmoRectangle{Float64}([0, 0], [0.25, 0.20]) isa CosmoRectangle{Float64}

            @test CosmoHyperrectangle([0, 0], 0.15, 0.25) isa CosmoRectangle{Float64}
            @test CosmoHyperrectangle([0, 0, 0], 0.15, 0.25, 0.20) isa CosmoCuboid{Float64}
            @test CosmoHyperrectangle([0, 0, 0, 0], 0.15, 0.25, 0.20, 0.54) isa CosmoHyperrectangle{Float64,4}
            @test_throws Exception CosmoHyperrectangle([0, 0], 0.15, 0.25, 0.54)

            r = 5 // 2
            @test CosmoHypercube([0, 0, 0, 0], r) == CosmoHyperrectangle([-r, -r, -r, -r], [r, r, r, r])
            @test CosmoCube([0, 0, 0], r) == CosmoCuboid([-r, -r, -r], [r, r, r])
            @test CosmoSquare([0, 0], r) == CosmoRectangle([-r, -r], [r, r])


            cuboid = CosmoCuboid([0, 0, 0] .// 100, [15, 25, 19] .// 100)
            @test CP.geometry_enclosing_center(cuboid) ≈ [15, 25, 19] .// 200 |> float
            @test CP.geometry_enclosing_center(CosmoCube(zeros(Int, 3), 4 // 1)) == zeros(3)
            @test all(CP.geometry_enclosing_corners(cuboid) .≈ (zeros(3), [15, 25, 19] .// 100 |> float))

            pos3in = pos3[:, CP.mask_in(pos3, cuboid)]
            @test all(0 .≤ pos3in[1, :] .≤ 0.15) &&
                  all(0 .≤ pos3in[2, :] .≤ 0.25) &&
                  all(0 .≤ pos3in[3, :] .≤ 0.19)

            rect = CosmoRectangle([0, 0] .// 100, [25, 19] .// 100)
            pos2in = pos2[:, CP.mask_in(pos2, rect)]
            @test all(0 .≤ pos2in[1, :] .≤ 0.25) && all(0 .≤ pos2in[2, :] .≤ 0.19)

            hrect = CosmoHyperrectangle([0, 0, 0, 0] .// 100, [15, 25, 19, 35] .// 100)
            pos4in = pos4[:, CP.mask_in(pos4, hrect)]
            @test all(0 .≤ pos4in[1, :] .≤ 0.15) &&
                  all(0 .≤ pos4in[2, :] .≤ 0.25) &&
                  all(0 .≤ pos4in[3, :] .≤ 0.19) &&
                  all(0 .≤ pos4in[4, :] .≤ 0.35)

            @test_throws "dimensional, but the positions have" CP.mask_in(pos3, hrect)
        end

        @testset "Hypersphere" begin
            hsphere = CosmoHypersphere(0.5rand(4), 0.5)
            @test hsphere isa CosmoHypersphere{Float64,4}

            hsphere = CosmoHypersphere([0, 0, 0] .// 100, 15 // 100)
            @test hsphere isa CosmoHypersphere{Float64,3}
            @test hsphere isa CosmoSphere{Float64}

            @test hsphere == CosmoHypersphere([0, 0, 0], 15 // 100)

            # test constructors
            @test CosmoHypersphere([0.15, 0.25, 0.20], 2) isa CosmoSphere{Float64}
            @test CosmoHypersphere{Float64,3}([0.15, 0.25, 0.20], 0.2) isa CosmoSphere{Float64}
            @test CosmoHypersphere{Float32,3}([0.15, 0.25, 0.20], 0.2) isa CosmoSphere{Float32}
            @test_throws "the center must have length" CosmoHypersphere{Float64,4}([0.15, 0.25, 0.20], 0.2)
            @test CosmoSphere([0.15, 0.25, 0.20], 0.2) isa CosmoSphere{Float64}
            @test_throws "the center must have length" CosmoSphere([0.15, 0.25], 0.3)
            @test CosmoCircle([0.25, 0.20], 0.2) isa CosmoCircle{Float64}
            @test_throws "the center must have length" CosmoCircle([0.15, 0.25, 0.20], 0.2)
            @test CosmoSphere{Float64}([0.15, 0.25, 0.20], 0.2) isa CosmoSphere{Float64}
            @test CosmoSphere{Float32}([0.15, 0.25, 0.20], 1) isa CosmoSphere{Float32}
            @test CosmoCircle{Float64}([0.25, 0.20], 0.2) isa CosmoCircle{Float64}

            r = 12 // 100

            center = [10, 20, 30] .// 100
            sphere = CosmoSphere(center, r)
            @test CP.geometry_enclosing_center(sphere) ≈ center |> float
            @test all(
                CP.geometry_enclosing_corners(sphere) .≈
                ([-2, 8, 18] .// 100 |> float, [22, 32, 42] .// 100 |> float),
            )

            pos3in = pos3[:, CP.mask_in(pos3, sphere)]
            @test all(sum(abs2, pos3in .- center; dims=1) .≤ r^2)
            pos3notin = pos3[:, .~CP.mask_in(pos3, sphere)]
            @test all(sum(abs2, pos3notin .- center; dims=1) .> r^2)

            center = [20, 30] .// 100
            circle = CosmoCircle(center, r)
            pos2in = pos2[:, CP.mask_in(pos2, circle)]
            @test all(sum(abs2, pos2in .- center; dims=1) .≤ r^2)

            center = [10, 20, 30, 40] .// 100
            hsphere = CosmoHypersphere(center, r)
            pos4in = pos4[:, CP.mask_in(pos4, hsphere)]
            @test all(sum(abs2, pos4in .- center; dims=1) .≤ r^2)

            sphere = CosmoSphere(zeros(3), r)
            @test CosmoSphere(r) == sphere
            pos3in = pos3[:, CP.mask_in(pos3, sphere)]
            @test all(sum(abs2, pos3in; dims=1) .≤ r^2)

            circle = CosmoCircle(zeros(2), r)
            @test CosmoCircle(r) == circle
            pos2in = pos2[:, CP.mask_in(pos2, circle)]
            @test all(sum(abs2, pos2in; dims=1) .≤ r^2)

            hsphere = CosmoHypersphere(zeros(4), r)
            @test CosmoHypersphere(4, r) == hsphere
            @test CosmoHypersphere(Int32(3), 1) isa CosmoSphere{Float64}
            @test CosmoHypersphere(2, 1.0f0) isa CosmoCircle{Float32}
            @test CosmoSphere(1) == CosmoSphere(zeros(3), 1.0)
            pos4in = pos4[:, CP.mask_in(pos4, hsphere)]
            @test all(sum(abs2, pos4in; dims=1) .≤ r^2)

            @test_throws "dimensional, but the positions have" CP.mask_in(pos3, hsphere)
        end

        @testset "Cylinder" begin
            scyl = CosmoStandingCylinder(0.5rand(3), 0.5, 0.5)
            @test scyl isa CosmoStandingCylinder{Float64}

            scyl = CosmoStandingCylinder([1, 2, 3] .// 10, 2 // 10, 1 // 10)
            @test scyl isa CosmoStandingCylinder{Float64}

            @test CosmoStandingCylinder(rand(3), 1, 1 // 10) isa CosmoStandingCylinder{Float64}
            @test CosmoStandingCylinder{Float32}(rand(3), 1, 1 // 10) isa CosmoStandingCylinder{Float32}
            @test_throws "the center must have length" CosmoStandingCylinder(rand(4), 1, 1 // 10)

            center = [1, 2, 3] .// 10
            h = 24 // 100
            r = 15 // 100
            scyl = CosmoStandingCylinder(center, h, r)

            @test CP.geometry_enclosing_center(scyl) ≈ center |> float
            @test all(
                CP.geometry_enclosing_corners(scyl) .≈
                ([-5, 5, 18] .// 100 |> float, [25, 35, 42] .// 100 |> float),
            )

            pos3in = pos3[:, CP.mask_in(pos3, scyl)]
            @test @views all(sum(abs2, pos3in[1:2, :] .- center[1:2]; dims=1) .≤ r^2)
            @test @views all(18 // 100 .≤ pos3in[3, :] .≤ 42 // 100)
            pos3notin = pos3[:, .~CP.mask_in(pos3, scyl)]
            @test @views all(
                vec(sum(abs2, pos3notin[1:2, :] .- center[1:2]; dims=1) .> r^2) .|
                (18 // 100 .> pos3notin[3, :]) .| (pos3notin[3, :] .> 42 // 100),
            )
            @test_throws "dimensional, but the positions have" CP.mask_in(pos2, scyl)


            cyl = CosmoCylinder(0.5rand(3), 0.5rand(3), 0.5)
            @test cyl isa CosmoCylinder{Float64}

            cyl = CosmoCylinder([1, 2, 3] .// 10, [2, 3, 4] .// 10, 1 // 10)
            @test cyl isa CosmoCylinder{Float64}

            @test CosmoCylinder(rand(3), rand(3), 1 // 10) isa CosmoCylinder{Float64}
            @test CosmoCylinder(rand(3), [0, 0, 0], 1 // 10) isa CosmoCylinder{Float64}
            @test CosmoCylinder{Float32}(rand(3), [0, 0, 0], 1 // 10) isa CosmoCylinder{Float32}
            @test_throws "the start and end positions must have length 3" CosmoCylinder(rand(4), rand(3), 0.1)
            @test_throws "the start and end positions must have length 3" CosmoCylinder(rand(3), rand(2), 0.1)

            center = center
            startpos = [10, 20, 18] .// 100
            endpos = [10, 20, 42] .// 100
            r = r
            cyl = CosmoCylinder(startpos, endpos, r)

            @test CP.geometry_enclosing_center(cyl) ≈ center |> float
            @test all(CP.geometry_enclosing_corners(cyl) .≈ ([-5, 5, 18] .// 100, [25, 35, 42] .// 100))

            # right mask for standing cylinder
            @test scyl == cyl
            @test CP.mask_in(pos3, scyl) == CP.mask_in(pos3, cyl)
            @test_throws "dimensional, but the positions have" CP.mask_in(pos2, cyl)

            @test CosmoStandingCylinder(cyl) == scyl
            @test CosmoCylinder(scyl) == cyl

            # same result switching random start and end points of the cylinder
            p1 = rand(3)
            p2 = rand(3)
            r = 0.15
            c1 = CosmoCylinder(p1, p2, r)
            c2 = CosmoCylinder(p2, p1, r)
            @test CP.geometry_enclosing_center(c1) ≈ CP.geometry_enclosing_center(c2)
            @test all(CP.geometry_enclosing_corners(c1) .≈ CP.geometry_enclosing_corners(c2))
            @test CP.mask_in(pos3, c1) == CP.mask_in(pos3, c2)

            @test_throws "the cylinder must be aligned with the z axis" CosmoStandingCylinder(c1)


            scyl = CosmoStandingCylinder([1, 2, 3] .// 10, 2 // 10, 1 // 10)
            @test scyl == CosmoStandingCylinder([1, 2, 3] .// 10, 2 // 10, 1 // 10)
            @test scyl ≈ CosmoCylinder([1, 2, 2] .// 10, [1, 2, 4] .// 10, 1 // 10)
            @test CosmoCylinder([1, 2, 2] .// 10, [1, 2, 4] .// 10, 1 // 10) ≈ scyl

            # unitful positions give the same mask as plain numbers in the same units
            cyl = CosmoCylinder([1, 2, 3] .// 10, [2, 3, 4] .// 10, 1 // 10)
            cylu = CosmoCylinder(([1, 2, 3] .// 10)u"kpc", ([2, 3, 4] .// 10)u"kpc", (1 // 10)u"kpc")
            @test CP.mask_in(pos3 * u"kpc", cylu) == CP.mask_in(pos3, cyl)
            @test any(CP.mask_in(pos3, cyl))
        end


        @testset "Filtering" begin
            p = Particles(:dm)
            p.pos = pos3
            p.mass = rand(size(pos3, 2))
            p.mass2 = fill(1.5, size(pos3, 2))

            pu = Particles(:dm)
            pu.pos = pos3 .* u"m"
            pu.mass = rand(size(pos3, 2))
            pu.mass2 = p.mass2

            center = rand(3)
            sph = CosmoSphere(center, 0.2)
            sphu = CosmoSphere(center * u"m", 0.2u"m")
            mask = CP.mask_in(pos3, sph)

            @test filter(p, sph) == p[mask]
            @test filter(pu, sphu) == pu[mask]

            pc = filter(p, sph; affect=[:pos])
            @test pc.pos == p.pos[:, mask]
            @test !haskey(pc, :mass)

            pc = deepcopy(p)
            filter!(pc, sph)
            @test pc == p[mask]

            @test delete(p, sph) == p[.~mask]
            @test delete(pu, sphu) == pu[.~mask]
            pd = delete(p, sph; affect=[:pos])
            @test pd.pos == p.pos[:, .~mask]
            @test !haskey(pd, :mass)
            pd = deepcopy(p)
            @test delete!(pd, sph) === pd
            @test pd == p[.~mask]
            p2 = copy(p)
            p2.pos2 = p.pos .+ 1
            @test delete(p2, translate(sph, ones(3)), :pos2) == p2[.~mask]


            # Particle collection
            dm = p
            gas = Particles(:gas, deepcopy(p.props))
            pc = ParticleCollection(dm, gas)

            pcc = filter(pc, sph)
            @test pcc.dm == dm[mask]

            pcc = filter(pc, sph; affect=[:pos])
            @test pcc.dm == filter(dm, sph; affect=[:pos])

            pcc = filter(pc, sph; affect=[(:dm, [:pos, :mass, :mass2])])
            @test pcc.dm == filter(dm, sph; affect=[:pos, :mass, :mass2])
            @test !haskey(pcc, :gas)

            pcc = filter(pc, sph; affect=[:dm => [:pos, :mass]])
            @test pcc.dm == filter(dm, sph; affect=[:pos, :mass])
            @test !haskey(pcc, :gas)

            pcc = deepcopy(pc)
            filter!(pcc, sph)
            @test pcc == filter(pc, sph)

            pcc = delete(pc, sph)
            @test pcc.dm == dm[.~mask]
            @test pcc.gas == gas[.~mask]
            @test delete(pc, sph; affect=[:pos]).dm == delete(dm, sph; affect=[:pos])
            pcc = delete(pc, sph; affect=[(:dm, [:pos, :mass])])
            @test pcc.dm == delete(dm, sph; affect=[:pos, :mass])
            @test !haskey(pcc, :gas)
            pcc = delete(pc, sph; affect=[:gas => [:pos]])
            @test pcc.gas == delete(gas, sph; affect=[:pos])
            @test !haskey(pcc, :dm)
            pcc = deepcopy(pc)
            @test delete!(pcc, sph) === pcc
            @test pcc == delete(pc, sph)


            ap = pc.all
            @test_throws ErrorException filter(ap, sph)
            @test_throws ErrorException filter!(ap, sph)
        end

        @testset "Immutable fields" begin
            for (g, field) in [
                (CosmoCuboid([0, 0, 0], [1, 2, 3]), :lowerleft),
                (CosmoSphere(1.0), :center),
                (CosmoCylinder([0, 0, 0], [1, 0, 0], 0.5), :endpos),
                (CosmoStandingCylinder([0, 0, 0], 2, 0.5), :center),
                (translate(CosmoEllipsoid(4.0; q=0.5), [1.0, 0.0, 0.0]), :Δx),
            ]
                @test_throws ErrorException getfield(g, field)[1] = 5
            end
        end

        @testset "Display" begin
            e = CosmoEllipsoid(4.0; q=0.5, s=0.25)
            for (g, str) in [
                (CosmoCuboid([0, 0, 0], [1, 2, 3]), "CosmoCuboid([0.0, 0.0, 0.0], [1.0, 2.0, 3.0])"),
                (CosmoRectangle([0, 0], [1, 1]), "CosmoRectangle([0.0, 0.0], [1.0, 1.0])"),
                (
                    CosmoHyperrectangle(zeros(4), ones(4)),
                    "CosmoHyperrectangle([0.0, 0.0, 0.0, 0.0], [1.0, 1.0, 1.0, 1.0])",
                ),
                (CosmoSphere(1.0), "CosmoSphere([0.0, 0.0, 0.0], 1.0)"),
                (CosmoCircle([1.0, 2.0], 3.0), "CosmoCircle([1.0, 2.0], 3.0)"),
                (CosmoHypersphere(4, 1.0), "CosmoHypersphere([0.0, 0.0, 0.0, 0.0], 1.0)"),
                (
                    CosmoCylinder([0, 0, 0], [1, 0, 0], 0.5),
                    "CosmoCylinder([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.5)",
                ),
                (
                    CosmoStandingCylinder([0, 0, 0], 2, 0.5),
                    "CosmoStandingCylinder([0.0, 0.0, 0.0], 2.0, 0.5)",
                ),
                (CosmoEllipse(2.0, 1.0), "CosmoEllipse(2.0; q=0.5)"),
                (e, "CosmoEllipsoid(4.0; q=0.5, s=0.25)"),
                (CosmoHomoeoid2D(1.0, 2.0; q=0.5), "CosmoHomoeoid2D(1.0, 2.0; q=0.5)"),
                (CosmoHomoeoid(1.0, 2.0; q=0.5, s=0.25), "CosmoHomoeoid(1.0, 2.0; q=0.5, s=0.25)"),
                (
                    translate(rotate(e, [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]), [1.0, 0.0, 0.0]),
                    "translate(rotate(CosmoEllipsoid(4.0; q=0.5, s=0.25), [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]), [1.0, 0.0, 0.0])",
                ),
                (
                    union(CosmoSphere(1.0), e),
                    "union(CosmoSphere([0.0, 0.0, 0.0], 1.0), CosmoEllipsoid(4.0; q=0.5, s=0.25))",
                ),
                (
                    intersect(CosmoSphere(1.0), e),
                    "intersect(CosmoSphere([0.0, 0.0, 0.0], 1.0), CosmoEllipsoid(4.0; q=0.5, s=0.25))",
                ),
                (
                    setdiff(CosmoSphere(2.0), CosmoSphere(1.0)),
                    "setdiff(CosmoSphere([0.0, 0.0, 0.0], 2.0), CosmoSphere([0.0, 0.0, 0.0], 1.0))",
                ),
                (CosmoSphere(Float32[0, 0, 0], 1.0f0), "CosmoSphere(Float32[0.0, 0.0, 0.0], 1.0f0)"),
                (CosmoSphere([1.0, 0.0, 0.0]u"m", 2.0u"m"), "CosmoSphere([1.0, 0.0, 0.0]u\"m\", 2.0u\"m\")"),
                (
                    CosmoSphere([1.0, 0.0, 0.0]u"m/s", 2.0u"m/s"),
                    "CosmoSphere([1.0, 0.0, 0.0]u\"m*s^-1\", 2.0u\"m*s^-1\")",
                ),
            ]
                @test repr(g) == str
                @test repr(MIME("text/plain"), g) == str
                @test repr(g; context=:fancy_exponent => true) == str # the default of Unitful on macOS
                @test eval(Meta.parse(str)) == g # the display is the call that constructs the geometry
            end
        end

        @testset "Combining geometries" begin
            rect = CosmoHyperrectangle([0, 0, 0] .// 100, [15, 25, 20] .// 100)
            sph = CosmoSphere(zeros(3), 0.5)
            cyl = CosmoCylinder(0.5rand(3), 0.5rand(3), 0.5)

            gunion = union(sph, cyl)
            gintersect = intersect(sph, cyl)
            gdiff = setdiff(sph, cyl)

            @test CP.mask_in(pos3, gunion) == CP.mask_in(pos3, sph) .| CP.mask_in(pos3, cyl)
            @test CP.mask_in(pos3, gintersect) == CP.mask_in(pos3, sph) .& CP.mask_in(pos3, cyl)
            @test CP.mask_in(pos3, gdiff) == CP.mask_in(pos3, sph) .& .~CP.mask_in(pos3, cyl)

            gunion = union(sph, cyl, rect)
            gintersect = intersect(sph, cyl, rect)
            gdiff = setdiff(sph, cyl, rect)

            @test CP.mask_in(pos3, gunion) ==
                  CP.mask_in(pos3, sph) .| CP.mask_in(pos3, cyl) .| CP.mask_in(pos3, rect)
            @test CP.mask_in(pos3, gintersect) ==
                  CP.mask_in(pos3, sph) .& CP.mask_in(pos3, cyl) .& CP.mask_in(pos3, rect)
            @test CP.mask_in(pos3, gdiff) ==
                  CP.mask_in(pos3, sph) .& .~CP.mask_in(pos3, cyl) .& .~CP.mask_in(pos3, rect)
        end

        @testset "Combining geometries checks" begin
            sph = CosmoSphere(zeros(3), 0.5)
            circ = CosmoCircle(zeros(2), 0.5)
            @test_throws "at least one geometry is required" CP.CosmoUnionGeometry(())
            @test_throws "at least one geometry is required" CP.CosmoIntersectGeometry([])
            @test_throws "at least one geometry to subtract is required" setdiff(sph)
            @test_throws "expected geometries, got a Int64" CP.CosmoUnionGeometry([sph, 1])
            @test_throws "the geometries must have the same number of dimensions, got 3, 2" union(sph, circ)
            @test_throws "the geometries must have the same number of dimensions, got 3, 2" intersect(
                sph,
                circ,
            )
            @test_throws "the geometries must have the same number of dimensions, got 2, 3" setdiff(circ, sph)
            @test union(sph) isa CP.CosmoUnionGeometry
            @test union(sph, CosmoCuboid(zeros(3), 1, 1, 1)) isa CP.CosmoUnionGeometry

            @test CosmoHyperrectangle{Float32}([0, 0], [1, 1]) isa CosmoRectangle{Float32}
            @test CosmoHyperrectangle{Float32}([0, 0, 0, 0], [1, 1, 1, 1]) isa CosmoHyperrectangle{Float32,4}
            @test CosmoHypersphere{Float32}([0, 0, 0], 1) isa CosmoSphere{Float32}
            @test CosmoHypersphere{Float32}([0, 0], 1) == CosmoCircle(zeros(2), 1)
            @test_throws "the corners must have length 2" CosmoHyperrectangle{Float32}([0, 0], [1, 1, 1])
        end

        @testset "Transforming geometries" begin
            rect = CosmoHyperrectangle([0, 0, 0] .// 100, [15, 25, 20] .// 100)
            sph = CosmoSphere(zeros(3), 0.5001)
            sph_shift = CosmoSphere([0, 0, 0.5], 0.5001)
            cyl = CosmoCylinder(0.5rand(3), 0.5rand(3), 0.5)

            rotmat = rand(RotMatrix{3})
            rotmat_inv = transpose(rotmat)
            dx = rand(3)

            rect_rot = rotate(rect, rotmat)
            sph_rot = rotate(sph, rotmat)
            sph_shift_rot = rotate(sph_shift, rotmat)
            cyl_rot = rotate(cyl, rotmat)
            pos3_rot = CP.matrix_rotate(pos3, rotmat_inv)

            @test CP.mask_in(pos3, rect_rot) == CP.mask_in(pos3_rot, rect)
            @test CP.mask_in(pos3, sph_rot) == CP.mask_in(pos3_rot, sph)
            @test CP.mask_in(pos3, sph_shift_rot) == CP.mask_in(pos3_rot, sph_shift)
            @test CP.mask_in(pos3, cyl_rot) == CP.mask_in(pos3_rot, cyl)
            @test CP.rotation_matrix(rect_rot) == rotmat
            @test CP.rotation_matrix_inv(rect_rot) == rotmat_inv
            @test sph_rot isa CosmoSphere

            rect_dx = translate(rect, dx)
            sph_dx = translate(sph, dx)
            sph_shift_dx = translate(sph_shift, dx)
            cyl_dx = translate(cyl, dx)
            pos3_dx = pos3 .- dx

            @test CP.mask_in(pos3, rect_dx) == CP.mask_in(pos3_dx, rect)
            @test CP.mask_in(pos3, sph_dx) == CP.mask_in(pos3_dx, sph)
            @test CP.mask_in(pos3, sph_shift_dx) == CP.mask_in(pos3_dx, sph_shift)
            @test CP.mask_in(pos3, cyl_dx) == CP.mask_in(pos3_dx, cyl)
        end

        @testset "Combined and transformed geometries" begin
            c1 = CosmoCuboid([0.0, 0, 0], [1.0, 2, 3])
            c2 = CosmoCuboid([0.5, -1, 1], [2.0, 1, 2])
            far = CosmoCube(fill(5.0, 3), 1.0)
            @test CP.geometry_enclosing_corners(union(c1, c2)) == ([0.0, -1, 0], [2.0, 2, 3])
            @test CP.geometry_enclosing_center(union(c1, c2)) == [1.0, 0.5, 1.5]
            @test CP.geometry_enclosing_corners(intersect(c1, c2)) == ([0.5, 0, 1], [1.0, 1, 2])
            @test CP.geometry_enclosing_center(intersect(c1, c2)) == [0.75, 0.5, 1.5]
            @test CP.geometry_enclosing_corners(intersect(c1, far)) == (zeros(3), zeros(3))
            @test CP.geometry_enclosing_corners(setdiff(c1, c2)) == CP.geometry_enclosing_corners(c1)
            @test CP.geometry_enclosing_center(setdiff(c1, c2, far)) == [0.5, 1, 1.5]

            cu, faru = CosmoCube(zeros(3)u"m", 1.0u"m"), CosmoCube(fill(5.0, 3)u"m", 1.0u"m")
            @test CP.geometry_enclosing_corners(union(cu, faru)) == (fill(-1.0, 3)u"m", fill(6.0, 3)u"m")
            @test CP.geometry_enclosing_corners(intersect(cu, faru)) == (zeros(3)u"m", zeros(3)u"m")

            @test CP.CosmoUnionGeometry(c1, c2) == union(c1, c2)
            @test CP.CosmoIntersectGeometry(c1, c2) == intersect(c1, c2)
            @test CP.CosmoDiffGeometry(c1, c2, far) == setdiff(c1, c2, far)
            for g in (union(c1, c2), intersect(c1, c2), setdiff(c1, c2))
                mask = BitVector(undef, size(pos3, 2))
                @test CP.mask_in!(mask, pos3, g) == CP.mask_in(pos3, g)
                @test mask == CP.mask_in(pos3, g)
                dx = [0.1, 0.2, 0.3]
                gdx = translate(g, dx)
                @test gdx isa typeof(g)
                @test CP.mask_in(pos3, gdx) == CP.mask_in(pos3 .- dx, g)
                @test all(
                    CP.geometry_enclosing_corners(gdx) .≈ CP.geometry_enclosing_corners(g) .|> x -> x .+ dx,
                )
            end

            # rotation by 90° around the z axis
            R = [0.0 -1 0; 1 0 0; 0 0 1]
            r = rotate(c1, R)
            @test r isa CP.Rotated
            @test CP.geometry_enclosing_corners(r) == ([-2.0, 0, 0], [0.0, 1, 3])
            @test CP.geometry_enclosing_center(r) == [-1.0, 0.5, 1.5]
            rr = rotate(r, R)
            @test rr isa CP.Rotated
            @test CP.rotation_matrix(rr) == R * R
            @test CP.geometry_enclosing_corners(rr) == ([-1.0, -2, 0], [0.0, 0, 3])
            @test CP.mask_in(pos3, rr) == CP.mask_in(CP.matrix_rotate(pos3, transpose(R * R)), c1)
            @test CP.geometry_enclosing_corners(rotate(cu, R)) == (fill(-1.0, 3)u"m", fill(1.0, 3)u"m")

            ell = CosmoEllipse(2.0; q=0.5)
            t = translate(ell, [1.0, 2.0])
            @test t isa CP.Translated
            @test CP.geometry_enclosing_corners(t) == ([-1.0, 1.0], [3.0, 3.0])
            @test CP.geometry_enclosing_center(t) == [1.0, 2.0]
            @test CP.mask_in(pos2, t) == CP.mask_in(pos2 .- [1.0, 2.0], ell)
            tt = translate(t, [1.0, 1.0])
            @test tt isa CP.Translated
            @test tt.geo === ell
            @test CP.geometry_enclosing_center(tt) == [2.0, 3.0]

            scyl = CosmoStandingCylinder([0.5, 0.5, 0.5], 0.4, 0.3)
            @test translate(scyl, [0.1, 0.2, 0.3]) == CosmoStandingCylinder([0.6, 0.7, 0.8], 0.4, 0.3)
            scyl_rot = rotate(scyl, R)
            @test scyl_rot isa CosmoCylinder
            @test CP.mask_in(pos3, scyl_rot) == CP.mask_in(CP.matrix_rotate(pos3, transpose(R)), scyl)
        end

        @testset "Type parameters" begin
            @test_throws TypeError CosmoHyperrectangle{String,2}
            @test_throws TypeError CosmoHypersphere{Symbol,3}
            @test_throws TypeError CosmoCylinder{String}
            @test_throws TypeError CosmoStandingCylinder{String}
            @test_throws TypeError CP.Rotated{Int,Matrix{Float64}}
            @test_throws TypeError CP.Rotated{CosmoSphere{Float64},Vector{Float64}}
            @test_throws TypeError CP.Translated{CosmoSphere{Float64},Float64}
        end

        @testset "Ellipsoid constructors" begin
            @test_throws "a1 must not exceed" CosmoHomoeoid(2.0, 1.0)
            @test_throws "a1 must not exceed" CosmoHomoeoid{Float64,Float64}(2.0, 1.0, 0.5, 0.5)
            @test_throws "a1 must not exceed" CosmoHomoeoid2D{Float64,Float64}(2.0, 1.0, 0.5)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoHomoeoid2D{Float64,Float64}(1.0, 2.0, 1.5)
            @test_throws "s must satisfy 0 < s ≤ q" CosmoHomoeoid{Float64,Float64}(1.0, 2.0, 0.2, 0.5)
            @test_throws "s must satisfy 0 < s ≤ q" CosmoEllipsoid{Float64,Float64}(1.0, 0.5, 0.8)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoEllipse{Float64,Float64}(1.0, -0.5)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoEllipse(1.0; q=1.5)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoEllipse(1.0, 1.5)
            @test_throws "s must satisfy 0 < s ≤ q" CosmoEllipsoid(1.0; q=0.5, s=0.8)
            @test_throws "s must satisfy 0 < s ≤ q" CosmoEllipsoid(1.0, 0.5, 0.8)
            @test_throws "a1 must not exceed" CosmoHomoeoid2D(2.0, 1.0; q=0.5)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoHomoeoid2D(1.0, 1.5; a2=2.0)
            @test_throws "s must satisfy 0 < s ≤ q" CosmoHomoeoid(1.0, 0.5, 0.8; a2=2.0)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoHomoeoid(
                1.0,
                2.0;
                q=1.2,
                s=0.5,
                constant_volume=true,
            )

            h = CosmoHomoeoid(1.0, 2.0; q=0.5, s=0.2)
            @test (h.a1, h.a2, h.q, h.s) == (1.0, 2.0, 0.5, 0.2)
            h2 = CosmoHomoeoid2D(1.0, 2.0; q=0.5)
            @test (h2.a1, h2.a2, h2.q) == (1.0, 2.0, 0.5)
            # positional arguments are lengths, axis ratios are keywords
            @test_throws MethodError CosmoHomoeoid(1.0, 2.0, 0.5, 0.2)
            @test_throws MethodError CosmoHomoeoid2D(1.0, 2.0, 0.5)

            @test_throws "q must satisfy 0 < q ≤ 1" CosmoEllipse(1.0; q=-0.5, constant_area=true)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoHomoeoid2D(1.0, 2.0; q=-0.5, constant_area=true)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoEllipse(1.0; q=0, constant_area=true)
            @test_throws "q must satisfy 0 < q ≤ 1" CosmoEllipse{Float64,Float64}(1.0, 0.0)
            @test_throws "s must satisfy 0 < s ≤ q" CosmoEllipsoid(1.0; q=0.5, s=0.0)

            e = CosmoEllipsoid(1.0; q=0.5)
            @test (e.q, e.s) == (0.5, 0.5)
            e = CosmoEllipsoid(1.0; s=0.5)
            @test (e.q, e.s) == (1.0, 0.5)
            h = CosmoHomoeoid(1.0, 2.0; q=0.5)
            @test (h.q, h.s) == (0.5, 0.5)

            e = CosmoEllipse(2.0u"km", 1.0u"m")
            @test e.q isa Float64
            @test e.q ≈ 5e-4
            @test ellipticity(e) ≈ 1 - 5e-4
            @test CosmoEllipsoid(2.0u"km", 1.0u"km", 500.0u"m").s ≈ 0.25
            @test_throws TypeError CosmoEllipse{String,Symbol}("a", :b)
            @test_throws TypeError CosmoHomoeoid{Float64,typeof(1.0u"m")}
            @test_throws TypeError AllParticles{Int}
        end

        @testset "Ellipsoid centers" begin
            km = u"km"
            @test CosmoParticles.geometry_enclosing_center(CosmoEllipse(2.0km; q=0.5)) == [0.0, 0.0]km
            @test CosmoParticles.geometry_enclosing_center(CosmoEllipsoid(2.0km; q=0.5, s=0.5)) ==
                  [0.0, 0.0, 0.0]km
            @test CosmoParticles.geometry_enclosing_center(CosmoHomoeoid2D(1.0km, 2.0km; q=0.5)) ==
                  [0.0, 0.0]km
            @test CosmoParticles.geometry_enclosing_center(CosmoHomoeoid(1.0km, 2.0km; q=0.5, s=0.5)) ==
                  [0.0, 0.0, 0.0]km
            @test CosmoParticles.geometry_enclosing_center(CosmoEllipse(2.0; q=0.5)) == [0.0, 0.0]
            @test eltype(CosmoParticles.geometry_enclosing_center(CosmoEllipse(2.0f0; q=0.5f0))) === Float32
        end

        @testset "Ellipsoid masks" begin
            @test_throws "the geometry is 2-dimensional, but the positions have 3 rows" CP.mask_in(
                rand(3, 4),
                CosmoEllipse(1.0; q=0.5),
            )
            @test_throws "the geometry is 3-dimensional, but the positions have 2 rows" CP.mask_in(
                rand(2, 4),
                CosmoHomoeoid(1.0, 2.0; q=0.5),
            )
            @test_throws "the mask has length 3, but there are 4 positions" CP.mask_in!(
                BitVector(undef, 3),
                rand(3, 4),
                CosmoEllipsoid(1.0; q=0.5),
            )

            # positions between -1 and 1
            pos2c, pos3c = 2 .* pos2 .- 1, 2 .* pos3 .- 1
            for q in (1.0, 0.5)
                mask = CP.mask_in(pos2c, CosmoEllipse(0.75; q))
                @test mask == (colnormell2(pos2c, q) .≤ 0.75^2)
                @test 0 < count(mask) < length(mask)
                mask = CP.mask_in(pos2c, CosmoHomoeoid2D(0.35, 0.75; q))
                @test mask == (0.35^2 .≤ colnormell2(pos2c, q) .≤ 0.75^2)
                @test 0 < count(mask) < length(mask)
            end
            for (q, s) in ((1.0, 1.0), (0.5, 0.4))
                mask = CP.mask_in(pos3c, CosmoEllipsoid(0.75; q, s))
                @test mask == (colnormell2(pos3c, q, s) .≤ 0.75^2)
                @test 0 < count(mask) < length(mask)
                mask = CP.mask_in(pos3c, CosmoHomoeoid(0.35, 0.75; q, s))
                @test mask == (0.35^2 .≤ colnormell2(pos3c, q, s) .≤ 0.75^2)
                @test 0 < count(mask) < length(mask)
            end
            @test CP.mask_in(pos2c, CosmoEllipse(0.75)) == CP.mask_in(pos2c, CosmoCircle(zeros(2), 0.75))
            @test CP.mask_in(pos3c * u"m", CosmoEllipsoid(0.75u"m"; q=0.5, s=0.4)) ==
                  CP.mask_in(pos3c, CosmoEllipsoid(0.75; q=0.5, s=0.4))
            @test CP.mask_in(pos3c * u"m", CosmoHomoeoid(35u"cm", 0.75u"m"; q=0.5, s=0.4)) ==
                  CP.mask_in(pos3c, CosmoHomoeoid(0.35, 0.75; q=0.5, s=0.4))
            p = Particles(:dm, :pos => pos3c)
            e = CosmoEllipsoid(0.75; q=0.5, s=0.4)
            @test filter(p, e) == p[CP.mask_in(pos3c, e)]
            @test delete(p, e) == p[.~CP.mask_in(pos3c, e)]
        end

        @testset "Ellipsoid shapes" begin
            @test CP.geometry_enclosing_corners(CosmoEllipse(2.0; q=0.5)) == ([-2.0, -1.0], [2.0, 1.0])
            @test CP.geometry_enclosing_corners(CosmoEllipsoid(2.0; q=0.5, s=0.25)) ==
                  ([-2.0, -1.0, -0.5], [2.0, 1.0, 0.5])
            @test CP.geometry_enclosing_corners(CosmoHomoeoid2D(1.0, 2.0; q=0.5)) ==
                  ([-2.0, -1.0], [2.0, 1.0])
            @test CP.geometry_enclosing_corners(CosmoHomoeoid(1.0, 2.0; q=0.5, s=0.25)) ==
                  ([-2.0, -1.0, -0.5], [2.0, 1.0, 0.5])
            @test CP.geometry_enclosing_corners(CosmoEllipse(2.0u"km"; q=0.5)) ==
                  ([-2.0, -1.0]u"km", [2.0, 1.0]u"km")

            # semi-axes
            e = CosmoEllipse(2.0, 1.0)
            @test (e.a, e.q) == (2.0, 0.5)
            e = CosmoEllipsoid(2.0, 1.0, 0.5)
            @test (e.a, e.q, e.s) == (2.0, 0.5, 0.25)
            @test CosmoEllipsoid(2.0, 1.0, nothing) == CosmoEllipse(2.0, 1.0)
            @test CosmoEllipsoid(2.0; q=0.5, s=nothing) == CosmoEllipse(2.0; q=0.5)
            h = CosmoHomoeoid2D(2.0, 1.0; a2=1.0)
            @test (h.a1, h.a2, h.q) == (1.0, 2.0, 0.5)
            h = CosmoHomoeoid(2.0, 1.0, 0.5; a2=4.0)
            @test (h.a1, h.a2, h.q, h.s) == (2.0, 4.0, 0.5, 0.25)
            @test CosmoHomoeoid(2.0, 1.0, nothing; a2=4.0) == CosmoHomoeoid2D(2.0, 1.0; a2=4.0)
            @test CosmoHomoeoid(1.0, 2.0; q=0.5, s=nothing) == CosmoHomoeoid2D(1.0, 2.0; q=0.5)

            # the same area or volume as the circle or sphere
            @test CosmoEllipse(1.0; q=0.25, constant_area=true).a ≈ 2
            @test CosmoEllipsoid(1.0; q=0.5, s=0.25, constant_volume=true).a ≈ 2
            h = CosmoHomoeoid2D(1.0, 2.0; q=0.25, constant_area=true)
            @test all((h.a1, h.a2) .≈ (2.0, 4.0))
            h = CosmoHomoeoid(1.0, 2.0; q=0.5, s=0.25, constant_volume=true)
            @test all((h.a1, h.a2) .≈ (2.0, 4.0))
            e = CosmoEllipsoid(1.0; q=0.25, s=nothing, constant_volume=true)
            @test e isa CosmoEllipse
            @test all((e.a, e.q) .≈ (2.0, 0.25))

            @test triaxiality(0.5, 0.25) ≈ 0.8
            @test triaxiality(CosmoEllipsoid(1.0; q=0.5, s=0.25)) ≈ 0.8
            @test triaxiality(CosmoHomoeoid(1.0, 2.0; q=0.5, s=0.25)) ≈ 0.8
            @test ellipticity(0.25) ≈ 0.75
            @test ellipticity(CosmoHomoeoid2D(1.0, 2.0; q=0.25)) ≈ 0.75
            @test eccentricity(0.6) ≈ 0.8
            @test eccentricity(CosmoEllipse(1.0; q=0.6)) ≈ 0.8
            @test eccentricity(CosmoHomoeoid2D(1.0, 2.0; q=0.6)) ≈ 0.8

            @test axis_lengths(CosmoEllipse(4.0, 2.0)) == (4.0, 2.0)
            @test axis_lengths(CosmoEllipse(4.0; q=0.5)) == (4.0, 2.0)
            @test axis_lengths(CosmoEllipsoid(4.0, 2.0, 1.0)) == (4.0, 2.0, 1.0)
            @test axis_lengths(CosmoEllipsoid(4.0; q=0.5, s=0.25)) == (4.0, 2.0, 1.0)
            @test axis_lengths(CosmoEllipsoid(4.0u"km"; q=0.5, s=0.25)) == (4.0, 2.0, 1.0) .* u"km"
            h2 = CosmoHomoeoid2D(2.0, 4.0; q=0.5)
            @test axis_lengths(h2) == axis_lengths(h2, :outer) == (4.0, 2.0)
            @test axis_lengths(h2, :inner) == (2.0, 1.0)
            h = CosmoHomoeoid(2.0, 4.0; q=0.5, s=0.25)
            @test axis_lengths(h) == axis_lengths(h, :outer) == (4.0, 2.0, 1.0)
            @test axis_lengths(h, :inner) == (2.0, 1.0, 0.5)
            @test_throws "the region must be :inner or :outer, got :middle" axis_lengths(h2, :middle)
            @test_throws "the region must be :inner or :outer, got :middle" axis_lengths(h, :middle)
        end

        @testset "Precision of the positions" begin
            # the values of the geometries are converted to the number type of the positions
            Random.seed!(1)
            geometries = [
                (
                    CosmoCuboid([0.1, 0.2, 0.3], [0.7, 0.9, 1.1]),
                    CosmoCuboid(Float32[0.1, 0.2, 0.3], Float32[0.7, 0.9, 1.1]),
                ),
                (
                    CosmoRectangle([0.1, 0.2], [0.7, 0.9]),
                    CosmoRectangle(Float32[0.1, 0.2], Float32[0.7, 0.9]),
                ),
                (CosmoSphere([0.1, 0.2, 0.3], 0.5), CosmoSphere(Float32[0.1, 0.2, 0.3], 0.5f0)),
                (CosmoCircle([0.1, 0.2], 0.5), CosmoCircle(Float32[0.1, 0.2], 0.5f0)),
                (
                    CosmoHypersphere([0.1, 0.2, 0.3, 0.4], 0.5),
                    CosmoHypersphere(Float32[0.1, 0.2, 0.3, 0.4], 0.5f0),
                ),
                (
                    CosmoCylinder([0.1, 0.2, 0.3], [0.7, 0.6, 0.5], 0.3),
                    CosmoCylinder(Float32[0.1, 0.2, 0.3], Float32[0.7, 0.6, 0.5], 0.3f0),
                ),
                (
                    CosmoStandingCylinder([0.1, 0.2, 0.3], 0.4, 0.3),
                    CosmoStandingCylinder(Float32[0.1, 0.2, 0.3], 0.4f0, 0.3f0),
                ),
                (CosmoEllipse(0.7; q=0.3), CosmoEllipse(0.7f0; q=0.3f0)),
                (CosmoEllipsoid(0.7; q=0.7, s=0.3), CosmoEllipsoid(0.7f0; q=0.7f0, s=0.3f0)),
                (CosmoHomoeoid2D(0.3, 0.7; q=0.3), CosmoHomoeoid2D(0.3f0, 0.7f0; q=0.3f0)),
                (CosmoHomoeoid(0.3, 0.7; q=0.7, s=0.3), CosmoHomoeoid(0.3f0, 0.7f0; q=0.7f0, s=0.3f0)),
            ]
            for (g64, g32) in geometries
                dims = length(CosmoParticles.geometry_enclosing_center(g64))
                pos = rand(Float32, dims, 10_000) .* 2 .- 0.5f0
                @test CosmoParticles.mask_in(pos, g64) == CosmoParticles.mask_in(pos, g32)
            end

            # integer positions are compared with the values as they are
            @test CosmoParticles.mask_in([1 2; 0 0; 0 0], CosmoSphere([0.5, 0.0, 0.0], 0.5)) == [true, false]
        end

        @testset "Squares outside of the range of Float32" begin
            pos3 = 2 .* rand(Float32, 3, 1000) .- 1
            c = [0.1, 0.2, 0.3]
            # geometries scaled by `s` for positions with `N` dimensions
            geometries(::Val{2}, s) = [
                CosmoCircle(0.5s),
                CosmoCircle(c[1:2] .* s, 0.5s),
                CosmoEllipse(0.7s; q=0.5),
                CosmoEllipse(0.7s; q=1),
                CosmoHomoeoid2D(0.3s, 0.7s; q=0.5),
                CosmoHomoeoid2D(0s, 0.7s; q=1),
            ]
            geometries(::Val{3}, s) = [
                CosmoSphere(0.5s),
                CosmoSphere(c .* s, 0.5s),
                CosmoEllipsoid(0.7s; q=0.5, s=0.4),
                CosmoEllipsoid(0.7s; q=1, s=1),
                CosmoHomoeoid(0.3s, 0.7s; q=0.5, s=0.4),
                CosmoHomoeoid(0s, 0.7s; q=1, s=1),
                CosmoCylinder(-c .* s, 2 .* c .* s, 0.5s),
                CosmoStandingCylinder(c .* s, 1.0s, 0.5s),
                rotate(CosmoSphere(c .* s, 0.5s), [0 -1 0; 1 0 0; 0 0 1]),
            ]
            geometries(::Val{4}, s) =
                [CosmoHypersphere(zeros(4) .* s, 0.8s), CosmoHypersphere(fill(0.1, 4) .* s, 0.8s)]

            # powers of two do not change the rounding of the positions
            for N in 2:4, s in (2.0^-100, 2.0^-70, 2.0^-35, 2.0^35, 2.0^70, 2.0^100), u in (1, u"cm")
                pos = N == 4 ? vcat(pos3, pos3[1:1, end:-1:1]) : pos3[1:N, :]
                scaled = Float32.(pos .* s) .* u
                for (geo, geo_scaled) in zip(geometries(Val(N), 1.0), geometries(Val(N), s * u))
                    mask = CP.mask_in(pos, geo)
                    @test 0 < count(mask) < 1000
                    @test CP.mask_in(scaled, geo_scaled) == mask
                end
            end

            # the radius is rounded to the type of the positions, which are exactly on the edge
            for s in (1.0, 1e21, 1e-21), geo in (CosmoSphere(0.1s), CosmoEllipsoid(0.1s; q=0.5, s=0.4))
                @test CP.mask_in(Float32[0.1s; 0; 0;;], geo) == [true]
            end
            @test @inferred(CP.mask_in(pos3 .* 1.0f21, CosmoSphere(1.0f21))) isa BitVector
        end

        @testset "Offset arrays" begin
            geos = [
                CosmoCuboid([0.5, 0.5, 0.5], 1, 1, 1),
                CosmoRectangle([0.5, 0.5], 1, 1),
                CosmoHyperrectangle(fill(0.5, 4), 1, 1, 1, 1),
                CosmoSphere(zeros(3), 1.0),
                CosmoCircle(zeros(2), 1.0),
                CosmoHypersphere(zeros(4), 1.0),
                CosmoCylinder(zeros(3), ones(3), 0.5),
                CosmoStandingCylinder(zeros(3), 1.0, 0.5),
                CosmoEllipse(1.0; q=0.5),
                CosmoEllipsoid(1.0; q=0.5, s=0.5),
                CosmoHomoeoid2D(0.5, 1.0; q=0.5),
                CosmoHomoeoid(0.5, 1.0; q=0.5, s=0.5),
            ]
            for geo in geos
                n = length(CP.geometry_enclosing_center(geo))
                pos = OffsetArray(rand(n, 10), 0:(n - 1), 0:9)
                @test_throws "offset arrays are not supported" CP.mask_in(pos, geo)
            end
        end
    end


    @testset "Properties" begin
        @testset "Norm" begin
            a2 = rand(2, 100)
            a3 = rand(3, 100)
            a4 = rand(4, 100)

            n2 = norm.(eachcol(a2))
            n3 = norm.(eachcol(a3))
            n4 = norm.(eachcol(a4))

            @test colnorm(a2) ≈ n2
            @test colnorm(a3) ≈ n3
            @test colnorm(a4) ≈ n4

            @test colnorm(a2 * u"m") ≈ n2 * u"m"
            @test colnorm(a3 * u"m") ≈ n3 * u"m"
            @test colnorm(a4 * u"m") ≈ n4 * u"m"

            @test colnorm([1 1; 1 0]) ≈ [sqrt(2), 1]
            @test colnorm([1 1; 1 0]) isa Vector{Float64}
            @test colnorm([1 1; 1 0] * u"m") ≈ [sqrt(2), 1] * u"m"
            @test colnorm([1 1; 1 0], [1, 0]) ≈ [1, 0]
            @test colnorm(Any[3 0; 4 1.0]) == [5.0, 1.0]

            @test colnorm2(a2) ≈ n2 .^ 2
            @test colnorm2(a3) ≈ n3 .^ 2
            @test colnorm2(a4) ≈ n4 .^ 2

            @test colnorm2(a2 * u"m") ≈ (n2 * u"m") .^ 2
            @test colnorm2(a3 * u"m") ≈ (n3 * u"m") .^ 2
            @test colnorm2(a4 * u"m") ≈ (n4 * u"m") .^ 2

            am2 = similar(a2, Union{Float64,Missing})
            am3 = similar(a3, Union{Float64,Missing})
            am4 = similar(a4, Union{Float64,Missing})
            am2 .= a2
            am3 .= a3
            am4 .= a4
            am2[:, 1] .= missing
            am3[:, 1] .= missing
            am4[:, 1] .= missing

            @test all(colnorm(am2) .≈ n2) |> ismissing
            @test all(colnorm(am3) .≈ n3) |> ismissing
            @test all(colnorm(am4) .≈ n4) |> ismissing

            @test all(colnorm(am2 * u"m") .≈ n2 * u"m") |> ismissing
            @test all(colnorm(am3 * u"m") .≈ n3 * u"m") |> ismissing
            @test all(colnorm(am4 * u"m") .≈ n4 * u"m") |> ismissing

            @test all(colnorm2(am2) .≈ n2 .^ 2) |> ismissing
            @test all(colnorm2(am3) .≈ n3 .^ 2) |> ismissing
            @test all(colnorm2(am4) .≈ n4 .^ 2) |> ismissing

            @test all(colnorm2(am2 * u"m") .≈ (n2 * u"m") .^ 2) |> ismissing
            @test all(colnorm2(am3 * u"m") .≈ (n3 * u"m") .^ 2) |> ismissing
            @test all(colnorm2(am4 * u"m") .≈ (n4 * u"m") .^ 2) |> ismissing
        end

        @testset "Norm around Origin" begin
            a2 = rand(2, 100)
            a3 = rand(3, 100)
            a4 = rand(4, 100)

            o2 = rand(2)
            o3 = rand(3)
            o4 = rand(4)

            n2 = norm.(eachcol(a2 .- o2))
            n3 = norm.(eachcol(a3 .- o3))
            n4 = norm.(eachcol(a4 .- o4))

            @test colnorm(a2, o2) ≈ n2
            @test colnorm(a3, o3) ≈ n3
            @test colnorm(a4, o4) ≈ n4

            @test colnorm(a2 * u"m", o2 * u"m") ≈ n2 * u"m"
            @test colnorm(a3 * u"m", o3 * u"m") ≈ n3 * u"m"
            @test colnorm(a4 * u"m", o4 * u"m") ≈ n4 * u"m"

            @test colnorm2(a2, o2) ≈ n2 .^ 2
            @test colnorm2(a3, o3) ≈ n3 .^ 2
            @test colnorm2(a4, o4) ≈ n4 .^ 2

            @test colnorm2(a2 * u"m", o2 * u"m") ≈ (n2 * u"m") .^ 2
            @test colnorm2(a3 * u"m", o3 * u"m") ≈ (n3 * u"m") .^ 2
            @test colnorm2(a4 * u"m", o4 * u"m") ≈ (n4 * u"m") .^ 2

            am2 = similar(a2, Union{Float64,Missing})
            am3 = similar(a3, Union{Float64,Missing})
            am4 = similar(a4, Union{Float64,Missing})
            am2 .= a2
            am3 .= a3
            am4 .= a4
            am2[:, 1] .= missing
            am3[:, 1] .= missing
            am4[:, 1] .= missing

            @test all(colnorm(am2, o2) .≈ n2) |> ismissing
            @test all(colnorm(am3, o3) .≈ n3) |> ismissing
            @test all(colnorm(am4, o4) .≈ n4) |> ismissing

            @test all(colnorm(am2 * u"m", o2 * u"m") .≈ n2 * u"m") |> ismissing
            @test all(colnorm(am3 * u"m", o3 * u"m") .≈ n3 * u"m") |> ismissing
            @test all(colnorm(am4 * u"m", o4 * u"m") .≈ n4 * u"m") |> ismissing

            @test all(colnorm2(am2, o2) .≈ n2 .^ 2) |> ismissing
            @test all(colnorm2(am3, o3) .≈ n3 .^ 2) |> ismissing
            @test all(colnorm2(am4, o4) .≈ n4 .^ 2) |> ismissing

            @test all(colnorm2(am2 * u"m", o2 * u"m") .≈ (n2 * u"m") .^ 2) |> ismissing
            @test all(colnorm2(am3 * u"m", o3 * u"m") .≈ (n3 * u"m") .^ 2) |> ismissing
            @test all(colnorm2(am4 * u"m", o4 * u"m") .≈ (n4 * u"m") .^ 2) |> ismissing
        end

        @testset "Dot Product" begin
            a2 = rand(2, 100)
            a3 = rand(3, 100)
            a4 = rand(4, 100)
            b2 = rand(2, 100)
            b3 = rand(3, 100)
            b4 = rand(4, 100)

            c2 = reduce(hcat, [dot(ai, bi) for (ai, bi) in zip(eachcol(a2), eachcol(b2))]) |> vec
            c3 = reduce(hcat, [dot(ai, bi) for (ai, bi) in zip(eachcol(a3), eachcol(b3))]) |> vec
            c4 = reduce(hcat, [dot(ai, bi) for (ai, bi) in zip(eachcol(a4), eachcol(b4))]) |> vec

            for (a, b, c) in zip([a2, a3, a4], [b2, b3, b4], [c2, c3, c4])
                @test coldot(a, b) ≈ c
                @test coldot(a * u"m", b) ≈ c * u"m"
                @test coldot(a, b * u"m") ≈ c * u"m"
                @test coldot(a * u"m", b * u"m") ≈ c * u"m^2"

                am = similar(a, Union{Float64,Missing})
                am .= a
                am[:, 1] .= missing
                bm = similar(b, Union{Float64,Missing})
                bm .= b
                bm[:, 1] .= missing

                @test all(coldot(am, b) .≈ c) |> ismissing
                @test all(coldot(a * u"m", bm) .≈ c * u"m") |> ismissing
                @test all(coldot(a, bm * u"m") .≈ c * u"m") |> ismissing
                @test all(coldot(am * u"m", bm) .≈ c * u"m") |> ismissing
                @test all(coldot(am * u"m", bm * u"m") .≈ c * u"m^2") |> ismissing
            end

            am = similar(a3, Union{Float64,Nothing})
            am .= a3
            @test coldot(am, b3) ≈ c3
        end

        @testset "Cross Product" begin
            a = rand(3, 100)
            b = rand(3, 100)
            au = a * u"m"
            bu = b * u"m"

            c = reduce(hcat, [cross(ai, bi) for (ai, bi) in zip(eachcol(a), eachcol(b))])

            @test colcross(a, b) ≈ c
            @test colcross(au, b) ≈ c * u"m"
            @test colcross(a, bu) ≈ c * u"m"
            @test colcross(au, bu) ≈ c * u"m^2"

            am = similar(a, Union{Float64,Missing})
            am .= a
            am[:, 1] .= missing
            bm = similar(b, Union{Float64,Missing})
            bm .= b
            bm[:, 1] .= missing

            @test all(colcross(am, b) .≈ c) |> ismissing
            @test all(colcross(au, bm) .≈ c * u"m") |> ismissing
            @test all(colcross(a, bm * u"m") .≈ c * u"m") |> ismissing
            @test all(colcross(am * u"m", bm) .≈ c * u"m") |> ismissing
            @test all(colcross(am * u"m", bm * u"m") .≈ c * u"m^2") |> ismissing

            am = similar(a, Union{Float64,Nothing})
            am .= a
            @test colcross(am, b) ≈ c
        end

        @testset "Angular momentum" begin
            a = rand(3, 100)
            b = rand(3, 100)
            au = a * u"m"
            bu = b * u"m"

            for m in [rand(), rand(100)]
                mu = m * u"kg"

                j = m' .* colcross(a, b)

                @test angmom(a, b, m) ≈ j
                @test angmom(au, b, m) ≈ j * u"m"
                @test angmom(a, bu, m) ≈ j * u"m"
                @test angmom(au, bu, m) ≈ j * u"m^2"
                @test angmom(a, b, mu) ≈ j * u"kg"
                @test angmom(au, b, mu) ≈ j * u"m*kg"
                @test angmom(a, bu, mu) ≈ j * u"m*kg"
                @test angmom(au, bu, mu) ≈ j * u"m^2*kg"

                for func in [angmomtot, stable_angmomtot]
                    @test func(a, b, m) ≈ sum(j; dims=2)
                    @test func(au, b, m) ≈ sum(j * u"m"; dims=2)
                    @test func(a, bu, m) ≈ sum(j * u"m"; dims=2)
                    @test func(au, bu, m) ≈ sum(j * u"m^2"; dims=2)
                    @test func(a, b, mu) ≈ sum(j * u"kg"; dims=2)
                    @test func(au, b, mu) ≈ sum(j * u"m*kg"; dims=2)
                    @test func(a, bu, mu) ≈ sum(j * u"m*kg"; dims=2)
                    @test func(au, bu, mu) ≈ sum(j * u"m^2*kg"; dims=2)
                end


                origin = rand(3)
                velorigin = rand(3)
                jorigin = m' .* colcross(a .- origin, b)
                @test angmom(au, bu, mu; origin=origin * u"m") ≈ jorigin * u"m^2*kg"
                @test angmomtot(au, bu, mu; origin=origin * u"m") ≈ sum(jorigin * u"m^2*kg"; dims=2)
                jorigin = m' .* colcross(a, b .- velorigin)
                @test angmom(au, bu, mu; velorigin=velorigin * u"m") ≈ jorigin * u"m^2*kg"
                @test angmomtot(au, bu, mu; velorigin=velorigin * u"m") ≈ sum(jorigin * u"m^2*kg"; dims=2)
                @test stable_angmomtot(au, bu, mu; velorigin=velorigin * u"m") ≈
                      sum(jorigin * u"m^2*kg"; dims=2)
                jorigin = m' .* colcross(a .- origin, b .- velorigin)
                @test angmom(au, bu, mu; origin=origin * u"m", velorigin=velorigin * u"m") ≈
                      jorigin * u"m^2*kg"
                @test angmomtot(au, bu, mu; origin=origin * u"m", velorigin=velorigin * u"m") ≈
                      sum(jorigin * u"m^2*kg"; dims=2)
                @test stable_angmomtot(au, bu, mu; origin=origin * u"m", velorigin=velorigin * u"m") ≈
                      sum(jorigin * u"m^2*kg"; dims=2)

                am = similar(a, Union{Float64,Missing})
                am .= a
                am[:, 1] .= missing
                bm = similar(b, Union{Float64,Missing})
                bm .= b
                bm[:, 1] .= missing

                @test all(angmom(am, b, m) .≈ j) |> ismissing
                @test all(angmom(au, bm, m) .≈ j * u"m") |> ismissing
                @test all(angmom(a, bm * u"m", m) .≈ j * u"m") |> ismissing
                @test all(angmom(am * u"m", bm, m) .≈ j * u"m") |> ismissing
                @test all(angmom(am * u"m", bm * u"m", m) .≈ j * u"m^2") |> ismissing
                @test all(angmom(am, b, mu) .≈ j * u"kg") |> ismissing
                @test all(angmom(au, bm, mu) .≈ j * u"m*kg") |> ismissing
                @test all(angmom(a, bm * u"m", mu) .≈ j * u"m*kg") |> ismissing
                @test all(angmom(am * u"m", bm, mu) .≈ j * u"m*kg") |> ismissing
                @test all(angmom(am * u"m", bm * u"m", mu) .≈ j * u"m^2*kg") |> ismissing

                am = similar(a, Union{Float64,Nothing})
                am .= a
                @test angmom(am, b, m) ≈ j
            end

            @testset "Fill masses" begin
                pos, vel = rand(3, 10) * u"m", rand(3, 10) * u"m/s"
                mfill = Fill(2.0u"kg", 10)
                @test angmomtot(pos, vel, mfill) ≈ angmomtot(pos, vel, collect(mfill))
                @test stable_angmomtot(pos, vel, mfill) ≈ angmomtot(pos, vel, collect(mfill))
                o, vo = rand(3) * u"m", rand(3) * u"m/s"
                for kwargs in ((; origin=o), (; velorigin=vo), (; origin=o, velorigin=vo))
                    @test angmomtot(pos, vel, mfill; kwargs...) ≈
                          angmomtot(pos, vel, collect(mfill); kwargs...)
                    @test stable_angmomtot(pos, vel, mfill; kwargs...) ≈
                          angmomtot(pos, vel, collect(mfill); kwargs...)
                end
                # without particles, the total is zero like for a vector of masses
                pos0, vel0 = zeros(3, 0) * u"m", zeros(3, 0) * u"m/s"
                z = zeros(3) * u"kg*m^2/s"
                for m in (Fill(2.0u"kg", 0), zeros(0) * u"kg", 2.0u"kg")
                    @test angmomtot(pos0, vel0, m) == z
                    @test stable_angmomtot(pos0, vel0, m) == z
                    @test stable_angmomtot(pos0, vel0, m; origin=o, velorigin=vo) == z
                end
                @test stable_angmomtot(Particles(:dm, :pos => pos0, :vel => vel0, :mass => 2.0u"kg")) == z
                pf = Particles(:dm, :pos => Fill(1.0u"m", 3, 10), :mass => mfill)
                @test meanprop(pf, :pos) == fill(1.0u"m", 3)
            end
        end


        @testset "Element types" begin
            allm = Matrix{Missing}(missing, 3, 4)
            b = rand(3, 4)
            @test isequal(coldot(allm, b), fill(missing, 4))
            @test colcross(allm, b) isa Matrix{Missing}
            @test angmom(allm, b, rand(4)) isa Matrix{Missing}
            @test angmom(allm, b, rand(4); origin=[1.0, 2.0, 3.0]) isa Matrix{Missing}
            @test colnorm2(allm) isa Vector{Missing}
            @test colnorm2(allm, [1.0, 2.0, 3.0]) isa Vector{Missing}
            @test colnormell(Matrix{Missing}(missing, 2, 4), 0.5) isa Vector{Missing}
            @test colnormell2(allm, 0.5, 0.5) isa Vector{Missing}

            bm = Matrix{Union{Missing,typeof(1.0u"m")}}(b * u"m")
            @test colnorm2(bm) isa Vector{Union{Missing,typeof(1.0u"m^2")}}
            @test all(colnorm2(bm, [1, 2, 3]u"cm") .≈ colnorm2(b * u"m", [0.01, 0.02, 0.03]u"m"))
            @test colnormell(bm, 0.5, 0.5) isa Vector{Union{Missing,typeof(1.0u"m")}}

            @test coldot(rand(Float32, 3, 4), rand(Float32, 3, 4)) isa Vector{Float32}
            @test colnormell2(rand(Float32, 2, 4), 1) isa Vector{Float32}
            @test colnormell2(rand(1:5, 2, 4), 1) isa Vector{Float64}
            @test colnormell(rand(Float32, 3, 4), 0.5, 0.5) isa Vector{Float64}
            @test angmom(rand(3, 4) * u"m", rand(3, 4) * u"m/s", 2.0u"kg") isa Matrix{typeof(1.0u"kg*m^2/s")}
        end

        @testset "Offset arrays and dimensions" begin
            a = rand(3, 5)
            b = rand(3, 5)
            ao = OffsetArray(a, 1:3, 0:4)
            for f in (colnorm, colnorm2)
                @test_throws "offset arrays are not supported" f(ao)
                @test_throws "offset arrays are not supported" f(ao, zeros(3))
            end
            @test_throws "offset arrays are not supported" coldot(ao, b)
            @test_throws "offset arrays are not supported" colcross(ao, b)
            for f in (angmom, angmomtot, stable_angmomtot)
                @test_throws "offset arrays are not supported" f(ao, b, 1.0)
                @test_throws "offset arrays are not supported" f(a, b, OffsetArray(rand(5), -1))
            end
            @test_throws "`origin` must have length 3" angmom(a, b, rand(5); origin=[0.0])
            @test_throws "`velorigin` must have length 3" angmomtot(a, b, 1.0; velorigin=[0.0, 0.0])
            @test_throws "`origin` must have length 3" stable_angmomtot(a, b, 1.0; origin=zeros(4))

            @test_throws "expected a matrix with 3 rows" colnormell2(ones(2, 3), 0.5, 0.5)
            @test_throws "expected a matrix with 2 rows" colnormell(ones(3, 3), 0.5)
            @test_throws "offset arrays are not supported" colnormell2(OffsetArray(ones(2, 3), 1:2, 0:2), 0.5)

            @test_throws "the origin must have length 3 like the matrix rows" colnorm(a, [0.0])
            @test_throws "the origin must have length 3 like the matrix rows" colnorm2(a, zeros(4))
            @test_throws "the matrices must have the same size" coldot(a, rand(3, 4))
            @test_throws "the matrices must have the same size" colcross(a, rand(2, 5))
            @test_throws "the matrices must have 3 rows" colcross(rand(2, 5), rand(2, 5))
            for f in (angmom, angmomtot, stable_angmomtot)
                @test_throws "the positions must have 3 rows" f(rand(2, 5), rand(2, 5), 1.0)
                @test_throws "the positions and velocities must have the same size" f(a, rand(3, 4), 1.0)
                @test_throws "the masses must have length 5 like the positions" f(a, b, rand(4))
            end
        end

        @testset "Summation accuracy" begin
            # Summing these Float32 values one after another gives a relative error of about 1e-2.
            n = 10^6
            pos = zeros(Float32, 3, n)
            pos[1, :] .= 1
            vel = zeros(Float32, 3, n)
            vel[2, :] .= 0.1f0
            jtot = [0, 0, n / 10]
            @test isapprox(stable_angmomtot(pos, vel, 1.0f0), jtot; rtol=1e-5)
            @test isapprox(stable_angmomtot(pos, vel, ones(Float32, n)), jtot; rtol=1e-5)
            @test isapprox(stable_angmomtot(pos, vel, Fill(1.0f0, n)), jtot; rtol=1e-5)

            p = Particles(:gas, :vel => vel, :j => angmom(pos, vel, 1.0f0))
            @test sumprop(p, :vel) isa Vector{Float32}
            @test isapprox(sumprop(p, :vel), [0, n / 10, 0]; rtol=1e-5)
            @test isapprox(angmomtot(p; angmomprop=:j), jtot; rtol=1e-5)
        end

        @testset "Particles properties" begin
            pf = Particles(:dm, :pos => Fill(1.5, 3, 4), :mass => rand(4))
            @test meanprop(pf, :pos) == [1.5, 1.5, 1.5]

            dm = Particles(:dm, :pos => rand(3, 100), :vel => rand(Float32, 3, 100), :mass => 2)
            gas = Particles(
                :gas,
                :pos => rand(3, 100),
                :vel => rand(Float32, 3, 100),
                :mass => rand(100),
                :temp => rand(100),
                :test => 1,
                :mass2 => Fill(2, 100),
            )

            dmu = deepcopy(dm)
            gasu = deepcopy(gas)
            dmu.pos *= u"m"
            dmu.vel *= u"km/s"
            dmu.mass *= u"kg"
            gasu.pos *= u"m"
            gasu.vel *= u"km/s"
            gasu.mass *= u"kg"
            gasu.mass2 *= u"kg"
            gasu.temp *= u"K"

            for (dm, gas) in zip([dm, dmu], [gas, gasu])
                cp = ParticleCollection(dm, gas)
                ap = cp.all
                p = Particles(ap)

                @test meanpos(dm) ≈ mean(dm.pos; dims=2)
                @test meanpos(dm; massweighted=false) ≈ mean(dm.pos; dims=2)
                @test meanpos(gas) ≈ sum(gas.pos .* gas.mass'; dims=2) / sum(gas.mass)
                @test meanpos(gas; massweighted=false) ≈ mean(gas.pos; dims=2)
                @test meanpos(ap) ≈ meanpos(p)

                @test meanprop(dm, :pos) ≈ mean(dm.pos; dims=2)
                @test meanprop(gas, :pos; massprop=:mass2) ≈ mean(gas.pos; dims=2)
                @test meanprop(gas, :temp) ≈ sum(gas.temp .* gas.mass) / sum(gas.mass)
                @test meanprop(gas, :temp; massweighted=false) ≈ mean(gas.temp)
                @test meanprop(gas, :temp; massprop=:mass2) ≈ mean(gas.temp)
                @test meanprop(dm, :mass) ≈ dm.mass[1]
                @test meanprop(dm, :mass; massweighted=false) ≈ dm.mass[1]
                @test meanprop(gas, :test) ≈ gas.test[1]
                @test meanprop(gas, :mass2) ≈ gas.mass2[1]
                @test meanprop(gas, :mass2; massweighted=false) ≈ gas.mass2[1]
                @test meanprop(gas, :mass2; massprop=:mass2) ≈ gas.mass2[1]
                @test meanprop(ap, :mass) ≈ meanvel(p, :mass)

                @test meanvel(dm) ≈ mean(dm.vel; dims=2)
                @test meanvel(dm; massweighted=false) ≈ mean(dm.vel; dims=2)
                @test meanvel(gas) ≈ sum(gas.vel .* gas.mass'; dims=2) / sum(gas.mass)
                @test meanvel(gas; massweighted=false) ≈ mean(gas.vel; dims=2)
                @test meanvel(ap) ≈ meanvel(p)

                @test sumprop(dm, :pos) ≈ vec(sum(dm.pos; dims=2))
                @test sumprop(gas, :pos) ≈ vec(sum(gas.pos; dims=2))
                @test sumprop(dm, :mass) ≈ sum(dm.mass)
                @test sumprop(gas, :mass2) ≈ sum(gas.mass2)
                @test sumprop(ap, :pos) ≈ sumprop(p, :pos)

                @test angmom(dm; angmomprop=:j) ≈ angmom(dm.pos, dm.vel, dm.mass)
                @test angmomtot(dm; angmomprop=:j) ≈ angmomtot(dm.pos, dm.vel, dm.mass)
                @test stable_angmomtot(dm; angmomprop=:j) ≈ stable_angmomtot(dm.pos, dm.vel, dm.mass)
                dm.j = angmom(dm)
                @test angmom(dm; angmomprop=:j) ≈ angmom(dm.pos, dm.vel, dm.mass)
                @test angmomtot(dm; angmomprop=:j) ≈ angmomtot(dm.pos, dm.vel, dm.mass)
                @test stable_angmomtot(dm; angmomprop=:j) ≈ stable_angmomtot(dm.pos, dm.vel, dm.mass)
                @test angmom(gas; angmomprop=:j) ≈ angmom(gas.pos, gas.vel, gas.mass)
                @test angmomtot(gas; angmomprop=:j) ≈ angmomtot(gas.pos, gas.vel, gas.mass)
                @test stable_angmomtot(gas; angmomprop=:j) ≈ stable_angmomtot(gas.pos, gas.vel, gas.mass)

                origin = 2 * dm.pos[:, 1]
                velorigin = 2 * dm.vel[:, 1]

                for func in [angmom, angmomtot, stable_angmomtot]
                    @test func(gas; origin) ≈ func(gas.pos, gas.vel, gas.mass; origin)
                    @test func(gas; velorigin) ≈ func(gas.pos, gas.vel, gas.mass; velorigin)
                    @test func(gas; origin, velorigin) ≈ func(gas.pos, gas.vel, gas.mass; origin, velorigin)
                end
            end
        end
    end


    @testset "Tables" begin
        n = 20
        p = Particles(:gas)
        p.pos = rand(3, n)
        p.temp = rand(n)
        p.mass = rand()

        @test Tables.istable(typeof(p))
        @test Tables.columnaccess(typeof(p))
        cols = Tables.columns(p)
        @test cols isa Tables.DictColumnTable
        @test collect(Tables.columnnames(cols)) == Tables.columnnames(p)
        @test Tables.schema(cols) == Tables.schema(p)
        @test all(Tables.getcolumn(cols, nm) == Tables.getcolumn(p, nm) for nm in Tables.columnnames(p))
        @test Tables.getcolumn(cols, :pos_y) isa SubArray # the columns are not copied

        @test Tables.getcolumn(p, :temp) == p.temp
        @test Tables.getcolumn(p, :mass) == fill(p.mass[1], n)
        @test Tables.getcolumn(p, :pos_y) == p.pos[2, :]
        @test_throws "its rows are the columns :pos_x, :pos_y, :pos_z" Tables.getcolumn(p, :pos)
        @test_throws "there is no table column :rho" Tables.getcolumn(p, :rho)

        names = Tables.columnnames(p)
        @test names isa Vector{Symbol}
        @test issetequal(names, [:pos_x, :pos_y, :pos_z, :temp, :mass])
        @test ncol(p) == 5
        @test nrow(p) == n
        for (i, nm) in enumerate(names)
            @test Tables.getcolumn(p, i) == Tables.getcolumn(p, nm)
            @test Tables.getcolumn(p, Float64, i, nm) == Tables.getcolumn(p, nm)
        end

        sch = Tables.schema(p)
        @test sch.names == Tuple(names)
        @test all(==(Float64), sch.types)

        ct = Tables.columntable(p)
        @test ct.pos_z == p.pos[3, :]
        @test ct.temp == p.temp
        @test ct.mass == fill(p.mass[1], n)
        rt = Tables.rowtable(p)
        @test length(rt) == n
        @test rt[2].pos_x == p.pos[1, 2]
        @test size(Tables.matrix(p)) == (n, 5)

        pn = Particles(:gas, :arr => NamedRowArray(rand(2, n), [:a, :b]), :temp => rand(n))
        @test issetequal(Tables.columnnames(pn), [:arr_a, :arr_b, :temp])
        @test Tables.getcolumn(pn, :arr_b) == pn.arr[2, :]

        p4 = Particles(:gas, :arr => rand(4, n), :ids => collect(1:n))
        @test issetequal(Tables.columnnames(p4), [:arr_1, :arr_2, :arr_3, :arr_4, :ids])
        @test Tables.columntable(p4).arr_4 == p4.arr[4, :]
        @test Tables.schema(p4).types[findfirst(==(:ids), Tables.schema(p4).names)] == Int

        pc = ParticleCollection(
            Particles(:dm, :pos => rand(3, 4), :mass => 1.0),
            Particles(:gas, :pos => rand(3, 6), :mass => rand(6)),
        )
        ap = pc.all
        ct = Tables.columntable(ap)
        @test length(ct.pos_x) == 10
        @test ct.pos_y == ap.pos[2, :]
        @test ct.mass == ap.mass

        # particles from tables: columns with the suffixes x, y, z or 1 to m become the rows of matrices
        p = Particles(
            :dm,
            :id => [1, 2],
            :pos => [1.0 2.0; 3.0 4.0; 5.0 6.0],
            :vel2d => [1.0 2.0; 3.0 4.0],
            :arr => rand(4, 2),
            :mass => Fill(1.0, 2),
        )
        @test Particles(:dm, Tables.columntable(p)) == p
        @test Particles(:dm, Tables.rowtable(p)) == p
        @test Particles(:gas, p) == Particles(:gas, CP.get_props(p))
        q = Particles(
            :dm,
            (v_1=[1, 2], v_2=[3, 4], v_3=[5, 6], v_4=[7, 8], w_x=[1, 2], w_y=[3, 4], w_w=[5, 6]),
        )
        @test collect(keys(q)) == [:v, :w, :w_w]
        @test q.v == [1 2; 3 4; 5 6; 7 8]
        @test q.w == [1 2; 3 4]
        # only consecutive columns in the order of the rows are combined
        t = (
            v_2=[1, 2],
            v_1=[3, 4],
            w_x=[1, 2],
            w_z=[3, 4],
            u_1=[1, 2],
            u_3=[3, 4],
            temp_max=[5, 6],
            b_1=[0, 0],
        )
        @test collect(keys(Particles(:dm, t))) == collect(keys(t))
        @test collect(keys(Particles(:dm, (pos_x=[1, 2], id=[1, 2], pos_y=[3, 4])))) == [:pos_x, :id, :pos_y]
        @test collect(keys(Particles(:dm, (pos_x=[1, 2], pos_y=[3, 4], pos_z=[5, 6], pos_w=[7, 8])))) ==
              [:pos, :pos_w]
        # the shortest suffix decides, and a matrix is not created if a column has its name
        q = Particles(:dm, (pos_x_1=[1, 2], pos_x_2=[3, 4]))
        @test collect(keys(q)) == [:pos_x]
        @test q.pos_x == [1 2; 3 4]
        q = Particles(:dm, (pos_x=[0, 0], pos_x_1=[1, 2], pos_x_2=[3, 4]))
        @test collect(keys(q)) == [:pos_x, :pos_x_1, :pos_x_2]
        # the rows of a `NamedRowMatrix` stay vectors
        q = Particles(:dm, Tables.columntable(Particles(:dm, :a => NamedRowArray([1 2; 3 4], [:b, :c]))))
        @test collect(keys(q)) == [:a_b, :a_c]
        @test_throws "a value of type Int64 is not a table" Particles(:dm, 1)

        # the table of a collection has the particle types and the columns of all particles
        pc = ParticleCollection(
            Particles(:dm, :id => [1, 2], :pos => [0.0 1.0; 0.0 0.0; 0.0 0.0]),
            Particles(:gas, :id => [3], :pos => [2.0; 0.0; 0.0;;], :temp => [1e4]),
        )
        @test Tables.istable(typeof(pc))
        ct = Tables.columntable(pc)
        @test keys(ct) == (:ptype, :id, :pos_x, :pos_y, :pos_z, :temp)
        @test ct.ptype == [:dm, :dm, :gas]
        @test ct.pos_x == [0.0, 1.0, 2.0]
        @test isequal(ct.temp, [missing, missing, 1e4])
        @test Tables.schema(Tables.columns(pc)).types ==
              (Symbol, Int, Float64, Float64, Float64, Union{Missing,Float64})
        @test Tables.rowtable(pc)[3] == (ptype=:gas, id=3, pos_x=2.0, pos_y=0.0, pos_z=0.0, temp=1e4)
        @test Tables.columntable(ParticleCollection()) == (ptype=Symbol[],)
        @test Tables.columntable(
            RedshiftParticleCollection(1.0, :stars_a => Particles(:stars, :id => [1])),
        ).ptype == [:stars_a]
        @test_throws "the table column :ptype is given by both the particle types and the property :ptype" Tables.columntable(
            ParticleCollection(Particles(:dm, :id => [1], :ptype => [1])),
        )

        # column names must be unique
        p = Particles(:dm, :pos => rand(3, 2), :pos_x => [1.0, 2.0])
        msg = "the table column :pos_x is given by both row 1 of the matrix property :pos and the property :pos_x"
        @test_throws msg Tables.columnnames(p)
        @test_throws msg Tables.getcolumn(p, :pos_x)
        @test_throws msg Tables.columntable(p)
        p = Particles(:dm, :pos_x => rand(4, 2), :pos_x_1 => [1.0, 2.0])
        @test_throws "the table column :pos_x_1 is given by both row 1 of the matrix property :pos_x and the property :pos_x_1" Tables.columnnames(
            p,
        )
        @test_throws DimensionMismatch Particles(:dm, (a=[1, 2], b=[1, 2, 3]))
    end
end
