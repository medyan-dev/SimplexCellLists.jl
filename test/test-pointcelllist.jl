using SimplexCellLists
using LinearAlgebra
using StaticArrays
using Test

# Helper to collect all entries from a PointCellList as (ix,iy,iz) => Vector{CellPointEntry}
function collect_entries(pcl::PointCellList{T,F}) where {T,F}
    result = Dict{NTuple{3,Int}, Vector{CellPointEntry{T,F}}}()
    sz = pcl.size
    cells3 = reshape(pcl.cells, sz[1], sz[2], sz[3])
    for iz in 0:sz[3]-1, iy in 0:sz[2]-1, ix in 0:sz[1]-1
        cs = cells3[ix+1,iy+1,iz+1]
        if cs.len > 0
            result[(ix,iy,iz)] = collect(view(cs.list, 1:cs.len))
        end
    end
    result
end

"""
Brute-force O(n) version of `map_nearby_points` for testing.
"""
function map_nearby_points_naive(
        f,
        positions::AbstractVector{SVector{3,Float32}},
        ids::AbstractVector{Int64},
        pos::SVector{3,Float32},
        cutoff::Float32,
        out,
    )
    cutoff ≤ 0 && return out
    cutoff2 = cutoff * cutoff
    for i in eachindex(positions, ids)
        sep = positions[i] - pos
        dist2 = sep ⋅ sep
        if dist2 ≤ cutoff2
            out, cont = f(CellPointEntry{Int64,Float32}(positions[i], ids[i]), sep, out)
            cont || return out
        end
    end
    out
end

total_entries(pcl::PointCellList) = sum(pcl.cells[i].len for i in 1:prod(pcl.size))

@testset "pointcelllist" begin
    # Grid (4,4,4) with spacing 2.0 is centered at origin:
    # x: [-4, 4), y: [-4, 4), z: [-4, 4)
    # Cell (0,0,0) covers [-4,-2) × [-4,-2) × [-4,-2)
    # Cell (2,2,2) covers [0,2) × [0,2) × [0,2)
    # Cell (3,3,3) covers [2,4) × [2,4) × [2,4)

    @testset "invalid and degenerate sizes" begin
        @test_throws ArgumentError PointCellList{Int64,Float32}((-1,4,4), 2.0f0)
        for h in (0.0f0, -1.0f0, Inf32, NaN32)
            @test_throws ArgumentError PointCellList{Int64,Float32}((4,4,4), h)
        end
        # at most maxintfloat cells along each axis
        @test_throws ArgumentError PointCellList{Int64,Float32}((2^24+1,1,1), 2.0f0)
        @test_throws ArgumentError PointCellList{Int64,Float32}((1,1,typemax(Int)), 2.0f0)
        @test_throws ArgumentError PointCellList{Int64,Float64}((1,2^53+1,1), 2.0)
        @test PointCellList{Int64,Float32}((2^24,0,1), 2.0f0) isa PointCellList
        # the number of cells overflows Int, wrapping around to zero
        @test_throws OverflowError PointCellList{Int64,Float32}((2^24,2^24,2^24), 2.0f0)
        @test_throws OverflowError PointCellList{Int64,Float64}((2^32,2^32,1), 2.0)
        # a very large grid spacing is allowed
        @test PointCellList{Int64,Float32}((4,4,4), 1f20) isa PointCellList
        # A zero-size axis makes an empty grid: queries find nothing.
        pcl = PointCellList{Int64,Float32}((0,4,4), 2.0f0)
        count = map_nearby_points(pcl, SA[0.5f0, 0.5f0, 0.5f0], 1.0f0, 0) do entry, sep, out
            out + 1, true
        end
        @test count == 0
    end

    @testset "single point" begin
        pcl = PointCellList{Int64, Float32}((4,4,4), 2.0f0)
        cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
        @test total_entries(pcl) == 1
        entries = collect_entries(pcl)
        @test haskey(entries, (2,2,2))
        e = entries[(2,2,2)][1]
        @test e.id == 1
        @test e.pos == SA[0.5f0, 0.5f0, 0.5f0]
    end

    @testset "point in corner cell" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        cell_point_add!(pcl, SA[-3.5f0, -3.5f0, -3.5f0], Int64(2))
        @test total_entries(pcl) == 1
        entries = collect_entries(pcl)
        @test haskey(entries, (0,0,0))
        e = entries[(0,0,0)][1]
        @test e.id == 2
    end

    @testset "point in last cell" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        cell_point_add!(pcl, SA[3.5f0, 3.5f0, 3.5f0], Int64(3))
        @test total_entries(pcl) == 1
        entries = collect_entries(pcl)
        @test haskey(entries, (3,3,3))
    end

    @testset "multiple points in same cell" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
        cell_point_add!(pcl, SA[1.5f0, 1.5f0, 1.5f0], Int64(2))
        @test total_entries(pcl) == 2
        entries = collect_entries(pcl)
        @test issetequal(entries[(2,2,2)], [
            CellPointEntry{Int64,Float32}(SA[0.5f0, 0.5f0, 0.5f0], Int64(1)),
            CellPointEntry{Int64,Float32}(SA[1.5f0, 1.5f0, 1.5f0], Int64(2)),
        ])
    end

    @testset "points in different cells" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        cell_point_add!(pcl, SA[-3.5f0, -3.5f0, -3.5f0], Int64(1))
        cell_point_add!(pcl, SA[3.5f0, 3.5f0, 3.5f0], Int64(2))
        @test total_entries(pcl) == 2
        entries = collect_entries(pcl)
        @test haskey(entries, (0,0,0))
        @test haskey(entries, (3,3,3))
        @test entries[(0,0,0)][1].id == 1
        @test entries[(3,3,3)][1].id == 2
    end

    @testset "point on cell boundary" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        # x=0 is boundary between cells 1 and 2; floor(0/2 + 2) = floor(2.0) = 2
        cell_point_add!(pcl, SA[0.0f0, -3.5f0, -3.5f0], Int64(1))
        @test total_entries(pcl) == 1
        entries = collect_entries(pcl)
        # Cells are half-open [lo, hi), so a point exactly on a boundary
        # deterministically belongs to the upper cell.
        @test haskey(entries, (2,0,0))
    end

    @testset "non-cubic grid" begin
        # (2,4,6) grid with spacing 1.0
        # x: [-1,1), y: [-2,2), z: [-3,3)
        pcl = PointCellList{Int64,Float32}((2,4,6), 1.0f0)
        cell_point_add!(pcl, SA[-0.5f0, -1.5f0, -2.5f0], Int64(1))  # cell (0,0,0)
        cell_point_add!(pcl, SA[0.5f0, 1.5f0, 2.5f0], Int64(2))     # cell (1,3,5)
        entries = collect_entries(pcl)
        @test haskey(entries, (0,0,0))
        @test haskey(entries, (1,3,5))
        @test total_entries(pcl) == 2
    end

    @testset "many points in one cell" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        n = 100
        for i in 1:n
            cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(i))
        end
        entries = collect_entries(pcl)
        es = entries[(2,2,2)]
        @test length(es) == n
        @test issetequal(map(e->e.id, es), 1:n)
        @test total_entries(pcl) == n
    end

    @testset "multiple points same position different IDs" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        pos = SA[0.5f0, 0.5f0, 0.5f0]
        cell_point_add!(pcl, pos, Int64(10))
        cell_point_add!(pcl, pos, Int64(20))
        count = map_nearby_points(pcl, pos, 0.1f0, 0) do entry, sep, out
            out + 1, true
        end
        @test count == 2
    end

    @testset "cell_points_clear!" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
        cell_point_add!(pcl, SA[-3.5f0, -3.5f0, -3.5f0], Int64(2))
        @test total_entries(pcl) == 2
        cell_points_clear!(pcl)
        @test total_entries(pcl) == 0
    end

    @testset "points outside the grid are clamped to boundary cells" begin
        pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
        # Grid covers [-4,4)^3
        cell_point_add!(pcl, SA[100.0f0, 0.5f0, 0.5f0], Int64(1))   # beyond +x
        cell_point_add!(pcl, SA[-100.0f0, 0.5f0, 0.5f0], Int64(2))  # beyond -x
        cell_point_add!(pcl, SA[1.0f10, -1.0f10, 3.0f0], Int64(3))  # far outside in x and y
        cell_point_add!(pcl, SA[4.0f0, 0.5f0, 0.5f0], Int64(4))     # exactly on the upper bound
        cell_point_add!(pcl, SA[-4.0f0, 0.5f0, 0.5f0], Int64(5))    # exactly on the lower bound
        @test total_entries(pcl) == 5
        entries = collect_entries(pcl)
        @test map(e->e.id, entries[(3,2,2)]) == [1, 4]
        @test map(e->e.id, entries[(0,2,2)]) == [2, 5]
        @test entries[(3,0,3)][1].id == 3
    end

    @testset "map_nearby_points" begin
        @testset "empty" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            count = map_nearby_points(pcl, SA[0.5f0, 0.5f0, 0.5f0], 0.5f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 0
        end

        @testset "single point found" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
            count = map_nearby_points(pcl, SA[0.5f0, 0.5f0, 0.5f0], 0.5f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 1
        end

        @testset "no matches - outside cutoff" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
            count = map_nearby_points(pcl, SA[-3.0f0, -3.0f0, -3.0f0], 0.5f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 0
        end

        @testset "early exit" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
            cell_point_add!(pcl, SA[0.6f0, 0.5f0, 0.5f0], Int64(2))
            count = map_nearby_points(pcl, SA[0.5f0, 0.5f0, 0.5f0], 1.0f0, 0) do entry, sep, out
                out + 1, false
            end
            @test count == 1
        end

        @testset "point across cell boundary within cutoff" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            # Point just inside cell (1,2,2), query just inside cell (2,2,2)
            cell_point_add!(pcl, SA[-0.1f0, 0.5f0, 0.5f0], Int64(1))
            count = map_nearby_points(pcl, SA[0.1f0, 0.5f0, 0.5f0], 0.5f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 1
        end

        @testset "query from outside grid finds nearby point" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            # Grid covers [-4,4). Point near edge.
            cell_point_add!(pcl, SA[3.5f0, 3.5f0, 3.5f0], Int64(1))
            # Query from outside grid, distance = 1.0
            count = map_nearby_points(pcl, SA[4.5f0, 3.5f0, 3.5f0], 2.0f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 1
        end

        @testset "query from outside grid finds points also outside grid" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            # Grid covers [-4,4). Point and query are both beyond the +x face.
            cell_point_add!(pcl, SA[10.0f0, 0.5f0, 0.5f0], Int64(1))
            count = map_nearby_points(pcl, SA[11.0f0, 0.5f0, 0.5f0], 2.0f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 1
            # The same query must not return an outside point beyond the cutoff.
            cell_point_add!(pcl, SA[11.0f0, 0.5f0, 30.0f0], Int64(2))
            count = map_nearby_points(pcl, SA[11.0f0, 0.5f0, 0.5f0], 2.0f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 1
        end

        @testset "query near grid edge with cutoff extending outside" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            # Points near the low-x boundary of the grid
            cell_point_add!(pcl, SA[-3.5f0, 0.5f0, 0.5f0], Int64(1))
            # Query with large cutoff that extends past grid boundary on -x side
            count = map_nearby_points(pcl, SA[-2.5f0, 0.5f0, 0.5f0], 3.0f0, 0) do entry, sep, out
                out + 1, true
            end
            @test count == 1
        end

        @testset "zero cutoff returns out" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            cell_point_add!(pcl, SA[0.5f0, 0.5f0, 0.5f0], Int64(1))
            result = map_nearby_points(pcl, SA[0.5f0, 0.5f0, 0.5f0], 0.0f0, 42) do entry, sep, out
                out + 1, true
            end
            @test result == 42
        end

        @testset "sep argument" begin
            pcl = PointCellList{Int64,Float32}((4,4,4), 2.0f0)
            p = SA[0.5f0, 0.25f0, -0.75f0]
            cell_point_add!(pcl, p, Int64(1))
            q = SA[0.25f0, 0.5f0, -0.5f0]
            seps = map_nearby_points(pcl, q, 1.0f0, SVector{3,Float32}[]) do entry, sep, out
                push!(out, sep)
                out, true
            end
            @test seps == [p - q]
        end

        @testset "grid spacing much larger than the coordinates" begin
            # A cutoff just above the distance must find the point, even across
            # a cell boundary: rounding must not scale with the grid spacing.
            count_near(pcl, y, cutoff) = map_nearby_points((entry, sep, n) -> (n + 1, true), pcl, y, cutoff, 0)
            for h in (1f0, 1f3, 1f6), d in (0.0031f0, 0.00754f0, 0.0177f0), a in 1:3, s in (-1, 1)
                pcl = PointCellList{Int64,Float32}((2,2,2), h)
                p = zero(SVector{3,Float32})
                q = Base.setindex(p, s*d, a)
                for (x, y) in ((p, q), (q, p))
                    cell_points_clear!(pcl)
                    cell_point_add!(pcl, x, Int64(1))
                    cutoff = d*(1 + 8*eps(Float32))
                    @test count_near(pcl, y, cutoff) == 1
                    cutoff = d*(1 - 8*eps(Float32))
                    @test count_near(pcl, y, cutoff) == 0
                end
            end
        end

        @testset "brute force comparison" begin
            for trial in 1:10000
                pcl = PointCellList{Int64,Float32}((10,10,10), 2.0f0)
                # Grid covers [-10,10)^3, but points and queries are sampled in
                # [-12,12)^3 so some fall outside the grid and get clamped.
                n_pts = 500
                positions = [rand(SVector{3,Float32}) .* 24f0 .- 12f0 for _ in 1:n_pts]
                for i in 1:n_pts
                    cell_point_add!(pcl, positions[i], Int64(i))
                end

                function collect_id(entry, sep, out)
                    push!(out, entry.id)
                    out, true
                end
                for _ in 1:20
                    cutoff = Float32(rand()) * 8f0
                    cutoff2 = cutoff * cutoff
                    q = rand(SVector{3,Float32}) .* 24f0 .- 12f0
                    cell_ids = map_nearby_points(collect_id, pcl, q, cutoff, Int64[])
                    @test allunique(cell_ids)
                    brute_ids = map_nearby_points_naive(collect_id, positions, Int64(1):n_pts, q, cutoff, Int64[])
                    # Any id in one set but not the other must be right on the cutoff boundary.
                    for id in symdiff(cell_ids, brute_ids)
                        diff = q - positions[id]
                        d2 = diff ⋅ diff
                        @test d2 ≈ cutoff2 rtol=1e-6
                    end
                end
            end
        end
    end

    @testset "show" begin
        pcl = PointCellList{Int,Float32}((4,3,2), 0.5f0)
        cell_point_add!(pcl, SA[0.1f0, 0.1f0, 0.1f0], 1)
        cell_point_add!(pcl, SA[0.2f0, 0.1f0, 0.1f0], 2)
        cell_point_add!(pcl, SA[-0.6f0, 0.1f0, 0.1f0], 3)
        @test repr(MIME"text/plain"(), pcl) == """
            PointCellList{Int64, Float32} with 3 points:
              size: 4×3×2 cells
              grid spacing: 0.5
              most points in one cell: 2"""
        cell_points_clear!(pcl)
        @test repr(MIME"text/plain"(), pcl) == """
            PointCellList{Int64, Float32} with 0 points:
              size: 4×3×2 cells
              grid spacing: 0.5
              most points in one cell: 0"""
    end
end
nothing
