module SimplexCellLists

using StaticArrays: StaticArrays, @SVector, SA, SVector
using ArgCheck: @argcheck
using SIMD: SIMD

const Vec3 = SVector{3}
const Simplex{N,T} = SVector{N, Vec3{T}}
const Point = Simplex{1}
const LineSeg = Simplex{2}
const Triangle = Simplex{3}
public Vec3, Simplex, Point, LineSeg, Triangle

include("util.jl")
public dot3, cross3, scale3, norm_fast

include("distances.jl")
export dist_sqr
export dist_sqr_r_s_t

include("pointcelllist.jl")
export cell_add!
export map_nearby
export cell_clear!
export PointCellList
export CellPointEntry
export cell_point_add!
export map_nearby_points
export cell_points_clear!

include("linesegcelllist.jl")
export LineSegCellList
export CellLineSegEntry
export cell_line_seg_add!
export cell_line_seg_is_end
export cell_line_seg_tmax
export map_nearby_line_segs
export cell_line_segs_clear!

include("trianglecelllist.jl")
export TriangleCellList
export CellTriangleEntry
export cell_triangle_add!
export map_nearby_triangles
export cell_triangles_clear!

# The mapping functions are not precompiled because they must be specialized
# on the caller's callback function anyway.
let T = Int64, F = Float32
    precompile(PointCellList{T,F}, (SVector{3,Int}, F))
    precompile(PointCellList{T,F}, (NTuple{3,Int}, F))
    precompile(cell_clear!, (PointCellList{T,F},))
    precompile(cell_points_clear!, (PointCellList{T,F},))
    precompile(cell_add!, (PointCellList{T,F}, SVector{3,F}, T))
    precompile(cell_point_add!, (PointCellList{T,F}, SVector{3,F}, T))
    precompile(LineSegCellList{T,F}, (SVector{3,Int}, F))
    precompile(LineSegCellList{T,F}, (NTuple{3,Int}, F))
    precompile(cell_clear!, (LineSegCellList{T,F},))
    precompile(cell_line_segs_clear!, (LineSegCellList{T,F},))
    precompile(cell_add!, (LineSegCellList{T,F}, SVector{3,F}, SVector{3,F}, T))
    precompile(cell_line_seg_add!, (LineSegCellList{T,F}, SVector{3,F}, SVector{3,F}, T))
    precompile(TriangleCellList{T,F}, (SVector{3,Int}, F))
    precompile(TriangleCellList{T,F}, (NTuple{3,Int}, F))
    precompile(cell_clear!, (TriangleCellList{T,F},))
    precompile(cell_triangles_clear!, (TriangleCellList{T,F},))
    precompile(cell_add!, (TriangleCellList{T,F}, SVector{3,F}, SVector{3,F}, SVector{3,F}, T))
    precompile(cell_triangle_add!, (TriangleCellList{T,F}, SVector{3,F}, SVector{3,F}, SVector{3,F}, T))
end

include("force-energy.jl")
export ForceEnergy
export ForceEnergyT
export ForceEnergyFloat64
export ForceEnergyFloat32
export ForceEnergyFixedPoint
export ForceNoEnergyFixedPoint
export DebugForceEnergy
export NullForceEnergy
export add_bead_force!
export zero_bead_force!
export add_energy!
export zero_energy!
export get_nbeads
export zero_force_energy!
export get_force!
export get_bead_force
export get_energy
export get_force
export combine_force_energy!

# Other fixed point fractional bit choices must be specialized on the
# caller's parameters.
for (FE, T) in (
        (ForceEnergyFloat64, Float64),
        (ForceEnergyFixedPoint{30, 30}, Float64),
        (ForceNoEnergyFixedPoint{30}, Float64),
    )
    precompile(FE, (Int,))
    precompile(zero_force_energy!, (FE,))
    precompile(add_bead_force!, (FE, Int, SVector{3,T}))
    precompile(zero_bead_force!, (FE, Int))
    precompile(add_energy!, (FE, T))
    precompile(zero_energy!, (FE,))
    precompile(get_force!, (FE, Vector{SVector{3,T}}))
    precompile(get_bead_force, (FE, Int))
    precompile(get_force, (FE,))
    precompile(combine_force_energy!, (FE, FE))
end
# ForceNoEnergyFixedPoint has no get_energy method.
precompile(get_energy, (ForceEnergyFloat64,))
precompile(get_energy, (ForceEnergyFixedPoint{30, 30},))

include("neighbor-lists.jl")
export can_collide
export PointIdxPart
export CLineIdxPart
export LineIdxPart
export TriangleIdxPart
export load_positions
export CollidePairs
export CollidePoint_Point
export CollidePoint_CLine
export CollidePoint_Line
export CollidePoint_Triangle
export CollideLinePoint_Triangle
export CollideTrianglePoint_Triangle
export CollideCLine_CLine
export CollideCLine_Line
export CollideCLine_TriangleLine
export CollideLine_Line
export CollideLine_TriangleLine
export CollideTriangleLine_TriangleLine
export N_COLLIDE_PAIRS
export empty_no_collide_pairs
export CollideObjectTypes
export CollidePoint
export CollideCLine
export CollideLine
export CollideLinePoint
export CollideTriangle
export CollideTriangleLine
export CollideTrianglePoint
export N_COLLIDE_OBJECT_TYPES
public CollidePolicy
public filter_object
public filter_pair
public mix_params
export DefaultObjectParams
export DefaultPairParams
export DefaultCollidePolicy
export NeighborListInputs
export NeighborLists
export NeighborListEdge
export is_neighbor_list_subset
export setup_neighbors_naive!
export setup_neighbors_sort_sweep!

include("neighbor-lists-grid.jl")
export setup_neighbors_grid!
export GridWorkspace

# Precompile the neighbor list builds for the default policy
precompile(NeighborLists, (DefaultCollidePolicy,))
let NL = NeighborLists{DefaultCollidePolicy, DefaultPairParams},
        Inputs = NeighborListInputs{DefaultCollidePolicy, DefaultObjectParams},
        Pos = Vector{SVector{3, Float64}}
    precompile(setup_neighbors_naive!, (NL, Pos, Inputs))
    precompile(setup_neighbors_grid!, (NL, Pos, Inputs))
end

include("collide-forces.jl")
export collide_forces!
public nl_edge_forces!
public nl_edge_force

# Precompile the collide forces for the default policy
let NL = NeighborLists{DefaultCollidePolicy, DefaultPairParams},
        Pos = Vector{SVector{3, Float64}}
    for FE in (ForceEnergyFloat64, ForceEnergyFixedPoint{30, 30}, ForceNoEnergyFixedPoint{30})
        precompile(collide_forces!, (FE, Pos, NL, Type{Float64}))
    end
end

include("show.jl")

end
