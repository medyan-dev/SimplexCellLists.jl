using Test
using KernelAbstractions
using StaticArrays
using Random: Xoshiro, randperm
using Rotations: RotMatrix
using SimplexCellLists
using SimplexCellLists: dist_sqr, nl_edge_forces!, NeighborListEdge

flat_force(force_energy) = reinterpret(Float64, get_force(force_energy))

"""
Error if the collide force and energy violates a property
`a` and `b` are vectors of three vectors
"""
function check_collide_props(a, b)
    policy = DefaultCollidePolicy()
    positions = SVector{3, Float64}[]
    a_i, b_i = map((a,b)) do y
        local idxs = UInt32[]
        if rand(Bool)
            # Add padding
            push!(positions, SA[NaN,NaN,NaN])
        end
        for x in y
            while rand(Bool)
                # Add padding
                push!(positions, SA[NaN,NaN,NaN])
            end
            push!(positions, x)
            push!(idxs, UInt32(length(positions)))
        end
        if rand(Bool)
            # Add padding
            push!(positions, SA[NaN,NaN,NaN])
        end
        if length(y) == 1
            PointIdxPart(idxs...)
        elseif length(idxs) == 2
            LineIdxPart(idxs...)
        elseif length(idxs) == 3
            TriangleIdxPart(idxs...)
        else
            error("unsupported shape")
        end
    end
    k = 10f0
    dcl = sqrt(dist_sqr(SVector((a...,)), SVector((b...,))))
    # Out of range should have zero energy
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, positions, NeighborListEdge(a_i, b_i, Float32(dcl*0.9), DefaultPairParams(k)), policy, Float64)
    @test iszero(get_energy(force_energy))
    @test all(iszero, get_force(force_energy))

    # in range should have non zero energy proportional to k
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, positions, NeighborListEdge(a_i, b_i, Float32(dcl*1.5), DefaultPairParams(k)), policy, Float64)
    e1 = get_energy(force_energy)
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, positions, NeighborListEdge(a_i, b_i, Float32(dcl*1.5), DefaultPairParams(10*k)), policy, Float64)
    e2 = get_energy(force_energy)
    @test e1 > 0
    @test 10*e1 ≈ e2

    # Finite difference test
    L = Float32(dcl*1.5)
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, positions, NeighborListEdge(a_i, b_i, L, DefaultPairParams(k)), policy, Float64)
    e0 = get_energy(force_energy)
    f = flat_force(force_energy)
    for i in 1:length(positions)*3
        local new_pos = copy(positions)
        local Δx = 1E-5
        reinterpret(Float64, new_pos)[i] += Δx
        local force_energy = ForceEnergyFloat64(length(positions))
        nl_edge_forces!(force_energy, new_pos, NeighborListEdge(a_i, b_i, L, DefaultPairParams(k)), policy, Float64)
        local Δe = get_energy(force_energy) - e0
        @test abs(f[i]*Δx + Δe) < 1.5E-7
    end

    # Translation invariance
    L = Float32(dcl*1.5)
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, positions, NeighborListEdge(a_i, b_i, L, DefaultPairParams(k)), policy, Float64)
    e0 = get_energy(force_energy)
    f = flat_force(force_energy)
    new_pos = positions .+ (SA[3.0, 2.0, 1.0],)
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, new_pos, NeighborListEdge(a_i, b_i, L, DefaultPairParams(k)), policy, Float64)
    @test e0 ≈ get_energy(force_energy)
    @test f ≈ flat_force(force_energy)

    # Rotation invariance
    L = Float32(dcl*1.5)
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, positions, NeighborListEdge(a_i, b_i, L, DefaultPairParams(k)), policy, Float64)
    e0 = get_energy(force_energy)
    f0 = get_force(force_energy)
    R = rand(RotMatrix{3})
    new_pos = (R,) .* positions
    force_energy = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(force_energy, new_pos, NeighborListEdge(a_i, b_i, L, DefaultPairParams(k)), policy, Float64)
    @test e0 ≈ get_energy(force_energy)
    @test (R,) .* f0 ≈ get_force(force_energy)
    return
end


@testset "collide forces" begin
    x = SA[1.0, 0.0, 0.0]
    y = SA[0.0, 1.0, 0.0]
    z = SA[0.0, 0.0, 1.0]
    check_collide_props(
        SA[0z],
        SA[x],
    )
    check_collide_props(
        SA[z],
        SA[x],
    )
    check_collide_props(
        SA[0z],
        SA[x, 2x],
    )
    check_collide_props(
        SA[0z],
        SA[x, 1.001x],
    )
    check_collide_props(
        SA[1.002x],
        SA[x, 1.001x],
    )
    check_collide_props(
        SA[2y],
        SA[-6x, 6x],
    )
    for i in 1:5000
        check_collide_props(
            SA[0.1*y + randn()*x + randn()*z],
            SA[randn()*x + randn()*z, randn()*x + randn()*z, randn()*x + randn()*z],
        )
    end
    check_collide_props(
        SA[0*x, -1x],
        SA[x, 2x],
    )
    check_collide_props(
        SA[0y, -1y],
        SA[x, 2x],
    )
    check_collide_props(
        SA[0.1y+x, 0.1y+2x],
        SA[x, 2x],
    )
    check_collide_props(
        SA[0.1y+2x, 0.1y+x],
        SA[x, 2x],
    )
    check_collide_props(
        SA[0.1y-2z, 0.1y+2z],
        SA[-2x, 2x],
    )
    check_collide_props(
        SA[20y-2z, 20y+2z],
        SA[-2x, 2x],
    )
    for i in 1:5000
        check_collide_props(
            SA[0.1*y + randn()*x + randn()*z, 0.1*y + randn()*x + randn()*z],
            SA[randn()*x + randn()*z, randn()*x + randn()*z],
        )
    end
end

@testset "Float32 deep overlap of large simplexes" begin
    # The force laws use `d2` from `dist_sqr_r_s_t` as is, so it must stay
    # accurate in `Float32` when the simplexes are much larger than their
    # separation, here 0.01.
    x = SA[1.0, 0.0, 0.0]
    y = SA[0.0, 1.0, 0.0]
    z = SA[0.0, 0.0, 1.0]
    w = x/2 + sqrt(3)/2*y
    for (positions, a, b) in (
            ([-37x, 63x, 0.01z - 41w, 0.01z + 59w], LineIdxPart(1, 2), LineIdxPart(3, 4)),
            ([0.01z + 3x + 2y, -23x - 7y, 31x - 9y, 2x + 27y], PointIdxPart(1), TriangleIdxPart(2, 3, 4)),
        )
        edge = NeighborListEdge(a, b, 6f0, DefaultPairParams(10f0))
        fe32 = ForceEnergyFloat64(length(positions))
        nl_edge_forces!(fe32, positions, edge, DefaultCollidePolicy(), Float32)
        fe64 = ForceEnergyFloat64(length(positions))
        nl_edge_forces!(fe64, positions, edge, DefaultCollidePolicy(), Float64)
        @test all(f -> all(isfinite, f), get_force(fe32))
        @test get_energy(fe32) ≈ get_energy(fe64) rtol=1e-4
        @test flat_force(fe32) ≈ flat_force(fe64) rtol=1e-3
    end
end

@testset "$T parallel diagonal line segments" for T in (Float32, Float64)
    # `P×P` with `cross3` is a rounding residual, not zero, which switched
    # over in `Float32` and gave about 21% too little force.
    positions = [SA[0.0, 0.0, 0.0], SA[100.1, 100.1, 0.0], SA[0.0, 0.0, 1e-6], SA[100.1, 100.1, 1e-6]]
    edge = NeighborListEdge(LineIdxPart(1, 2), LineIdxPart(3, 4), 2f-6, DefaultPairParams(1f0))
    fe = ForceEnergyFloat64(length(positions))
    nl_edge_forces!(fe, positions, edge, DefaultCollidePolicy(), T)
    @test get_energy(fe) ≈ 1e-12 rtol=1e-4
    @test get_force(fe) ≈ [SA[0, 0, -1e-6], SA[0, 0, -1e-6], SA[0, 0, 1e-6], SA[0, 0, 1e-6]] rtol=1e-4
end

@testset "$T no force along parallel line segments" for T in (Float32, Float64)
    # The line segments are parallel and separated along z, so the forces
    # must point along z. The switchover gradient written as `c*P - b*Q`
    # cancels to a rounding of `‖P‖*‖Q‖` even when `P×Q` is zero, which gave
    # a force of 3.8e-6 along the line segments, in y, in `Float32`, larger
    # than the 1e-6 force along z that pushes them apart.
    for (Q1, f) in (
            (SA[3.0, 26.0, 1e-6], [-1, -1, 1, 1]*1e-6),
            (SA[6.0, 52.0, 1e-6], [-1, -0.5, 1.25, 0.25]*1e-6),
        )
        positions = [SA[0.0, 0.0, 0.0], SA[3.0, 26.0, 0.0], SA[0.0, 0.0, 1e-6], Q1]
        edge = NeighborListEdge(LineIdxPart(1, 2), LineIdxPart(3, 4), 2f-6, DefaultPairParams(1f0))
        fe = ForceEnergyFloat64(length(positions))
        nl_edge_forces!(fe, positions, edge, DefaultCollidePolicy(), T)
        @test get_force(fe) ≈ [SA[0, 0, fz] for fz in f] rtol=1e-4
    end
end

@testset "collide_forces! integration" begin
    policy = DefaultCollidePolicy()
    # 3×3×4 grid, spacing 0.4: with radius 0.3 overlaps are guaranteed, but
    # no two objects touch exactly, so all forces stay finite
    positions = [0.4*SA[mod(i-1, 3), mod((i-1)÷3, 3), (i-1)÷9] for i in 1:30]
    params = DefaultObjectParams(10.0f0, UInt32(1), UInt32(0))
    inputs = NeighborListInputs(policy;
        points = [PointIdxPart(i) for i in 1:10],
        p_radius = fill(0.3f0, 10),
        p_params = fill(params, 10),
        lines = [LineIdxPart(i, i + 1) for i in 11:2:21],
        l_radius = fill(0.3f0, 6),
        l_params = fill(params, 6),
        triangles = [TriangleIdxPart(23, 24, 25)],
        t_radius = [0.5f0],
        t_params = [params],
    )
    nl = NeighborLists(policy)
    setup_neighbors_sort_sweep!(nl, positions, inputs)
    # every edge type participates
    for list in (nl.PPNL, nl.PLNL, nl.PTNL, nl.LLNL)
        @test !isempty(list)
    end

    fe = ForceEnergyFloat64(length(positions))
    collide_forces!(fe, positions, nl, Float64)
    @test get_energy(fe) > 0
    @test all(f -> all(isfinite, f), get_force(fe))

    # matches summing nl_edge_forces! over every edge
    fe_manual = ForceEnergyFloat64(length(positions))
    for list in (nl.PPNL, nl.PLNL, nl.PTNL, nl.LLNL)
        for edge in list
            nl_edge_forces!(fe_manual, positions, edge, policy, Float64)
        end
    end
    @test get_energy(fe_manual) == get_energy(fe)
    @test get_force(fe_manual) == get_force(fe)

    # the scalar fallback works for other calc types
    fe_big = DebugForceEnergy{BigFloat}(length(positions))
    collide_forces!(fe_big, positions, nl, BigFloat)
    @test get_energy(fe_big) ≈ get_energy(fe)
    @test get_force(fe_big) ≈ get_force(fe)

    # the chunked path visits every edge exactly once
    for nthreads in (1, 2, 3, 7, 100)
        local fe_chunked = ForceEnergyFloat64(length(positions))
        for chunk in 1:nthreads
            collide_forces!(fe_chunked, positions, nl, Float64; chunk, nthreads)
        end
        @test get_energy(fe_chunked) ≈ get_energy(fe)
        @test get_force(fe_chunked) ≈ get_force(fe)
    end

    # empty neighbor lists are fine for any chunk
    empty_nl = NeighborLists(policy)
    fe_empty = ForceEnergyFloat64(length(positions))
    for chunk in 1:3
        collide_forces!(fe_empty, positions, empty_nl, Float64; chunk, nthreads=3)
    end
    @test iszero(get_energy(fe_empty))
    @test all(iszero, get_force(fe_empty))
end

const NL_FIELDS = (:PPNL, :PLNL, :PTNL, :LLNL)

make_part(::Type{PointIdxPart}, v) = PointIdxPart(v[1])
make_part(::Type{LineIdxPart}, v) = LineIdxPart(v[1], v[2])
make_part(::Type{TriangleIdxPart}, v) = TriangleIdxPart(v[1], v[2], v[3])

# `nedges` edges of every type between random beads, with no bead shared by
# the two simplexes of an edge.
function random_neighbor_lists(rng, policy, nbeads, nedges, make_params)
    nl = NeighborLists(policy)
    for f in NL_FIELDS
        list = getfield(nl, f)
        A = fieldtype(eltype(list), :a)
        B = fieldtype(eltype(list), :b)
        for _ in 1:nedges
            v = UInt32.(randperm(rng, nbeads)[1:6])
            push!(list, NeighborListEdge(make_part(A, v[1:3]), make_part(B, v[4:6]), 3*rand(rng, Float32), make_params()))
        end
    end
    nl
end

# Check that `collide_forces!` gives exactly the forces and energy of the
# scalar path, and return the energy.
function check_matches_scalar(pos, nl, T; nthreads)
    fe = ForceEnergyFloat64(length(pos))
    fe_scalar = ForceEnergyFloat64(length(pos))
    for chunk in 1:nthreads
        collide_forces!(fe, pos, nl, T; chunk, nthreads)
        for f in NL_FIELDS
            SimplexCellLists.nl_forces_scalar!(fe_scalar, pos, getfield(nl, f), nl.policy, T, chunk, nthreads)
        end
    end
    @test get_energy(fe) == get_energy(fe_scalar)
    @test get_force(fe) == get_force(fe_scalar)
    get_energy(fe)
end

# A policy with params that aren't isbits.
struct BoxedPairParams
    k::Vector{Float32}
end
struct BoxedPolicy <: SimplexCellLists.CollidePolicy{DefaultObjectParams, BoxedPairParams} end
@inline function SimplexCellLists.nl_edge_force(::BoxedPolicy, x, y, drst, L, params::BoxedPairParams)
    SimplexCellLists.nl_edge_force(DefaultCollidePolicy(), x, y, drst, L, DefaultPairParams(params.k[1]))
end

@testset "vectorized path matches the scalar path" begin
    rng = Xoshiro(1234)
    nbeads = 300
    # No group, one group, and several flushes with a last group and edges
    # left over.
    for P in (Float64, Float32), nedges in (0, 5, 8, 203)
        pos = [SVector{3, P}(4 .* rand(rng, 3)) for _ in 1:nbeads]
        nl = random_neighbor_lists(rng, DefaultCollidePolicy(), nbeads, nedges, () -> DefaultPairParams(10*rand(rng, Float32)))
        for T in (Float32, Float64), nthreads in (1, 3)
            E = check_matches_scalar(pos, nl, T; nthreads)
            nedges == 203 && @test E > 0
        end
    end
    pos = [SVector{3, Float64}(4 .* rand(rng, 3)) for _ in 1:nbeads]
    boxed_nl = random_neighbor_lists(rng, BoxedPolicy(), nbeads, 203, () -> BoxedPairParams([10*rand(rng, Float32)]))
    for T in (Float32, Float64)
        @test check_matches_scalar(pos, boxed_nl, T; nthreads=1) > 0
    end
end

# A user's kernel, that adds its own forces in the same launch.
@kernel function user_forces!(fe, @Const(pos), @Const(list), policy, @Const(pulls))
    i = @index(Global, Linear)
    if i <= length(list)
        nl_edge_forces!(fe, pos, list[i], policy, Float32)
    else
        bead = i - length(list)
        add_bead_force!(fe, bead, pulls[bead])
    end
end

@testset "nl_edge_forces! in a kernel" begin
    rng = Xoshiro(1)
    nbeads = 50
    policy = DefaultCollidePolicy()
    nl = random_neighbor_lists(rng, policy, nbeads, 1000, () -> DefaultPairParams(10*rand(rng, Float32)))
    pos = [3*rand(rng, SVector{3, Float32}) for _ in 1:nbeads]
    pulls = [rand(rng, SVector{3, Float32}) for _ in 1:nbeads]
    for f in NL_FIELDS
        list = getfield(nl, f)
        fe = AtomicForceNoEnergyFixedPoint{30}(nbeads)
        user_forces!(CPU(), 64)(fe, pos, list, policy, pulls; ndrange=length(list) + nbeads)
        KernelAbstractions.synchronize(CPU())
        ref = ForceNoEnergyFixedPoint{30}(nbeads)
        SimplexCellLists.nl_forces_scalar!(ref, pos, list, policy, Float32, 1, 1)
        @test !all(iszero, get_force(ref))
        foreach(i -> add_bead_force!(ref, i, pulls[i]), 1:nbeads)
        # Not bit-exact, as the kernel's compiler can round differently.
        @test get_force(fe) ≈ get_force(ref) rtol=1e-5
    end
end
nothing
