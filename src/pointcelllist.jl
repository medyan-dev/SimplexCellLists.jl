"""
    map_nearby(f, cell_list, pos::SVector{3, F}, cutoff::F, out) -> out

Call `f` for every object in `cell_list` whose closest point to `pos` is within
`cutoff` distance, subject to the rounding error described under Accuracy below.
Each object is reported at most once, even if it is stored in many cells.

The objects and the type of `entry` passed to `f` depend on the type of `cell_list`:

- [`PointCellList{T,F}`](@ref PointCellList): points, as [`CellPointEntry{T,F}`](@ref CellPointEntry).
- [`LineSegCellList{T,F}`](@ref LineSegCellList): line segments, as [`CellLineSegEntry{T,F}`](@ref CellLineSegEntry).
- [`TriangleCellList{T,F}`](@ref TriangleCellList): triangles, as [`CellTriangleEntry{T,F}`](@ref CellTriangleEntry).

# Arguments
- `f(entry, sep::SVector{3,F}, out) -> (out, cont::Bool)`: callback called for each
  nearby object, in an unspecified order that depends only on `cell_list`, `pos`, and
  `cutoff`. `sep` is the separation vector from `pos` to the closest point on the object.
  Return `(new_out, true)` to continue, or `(new_out, false)` to stop early.
- `cell_list`: the cell list to query.
- `pos`: query point.
- `cutoff`: maximum distance. If zero, returns `out` immediately.
- `out`: initial accumulator value, threaded through `f` and returned.

# Accuracy

Because of rounding, `f` may be called for an object slightly farther than
`cutoff`, or not called for one slightly nearer. Here an object is one stored
point, line segment, or triangle, with the coordinates it was added with.

For each object, let

- `d` be the exact distance from `pos` to the object,
- `ℓ` be the largest absolute coordinate of `pos` and the object, and
- `E = 64*eps(F)*ℓ + floatmin(F)^(1/4)` be the error bound.

If the query does not stop early, `f` is called for the object

- exactly once if `d < cutoff - E`,
- at most once if `abs(d - cutoff) ≤ E`, and
- never if `d > cutoff + E`.

Whenever `f` is called, the length of `sep` is within `E` of `d`, and the
point `pos + sep`, computed exactly, is within `E` of the object.

Neither `sep` nor which objects
near `cutoff` are found has to match [`dist_sqr`](@ref) exactly.

These guarantees hold only within the following limits:

- The coordinates of `pos` and the object are finite, with absolute values
  below `floatmax(F)^(1/4)/4` (about 1e9 for `Float32` and 3e76 for `Float64`).
  They may be outside the grid.
- The grid spacing `h` of the list satisfies
  `floatmin(F)^(1/4) ≤ h ≤ floatmax(F)^(1/4)/4`.
- Each axis of the grid has at least 1 and at most `maxintfloat(F)` cells.

The constructor throws if an axis has more than `maxintfloat(F)` cells, but
it does not check all of the other limits. Outside the limits, a query may
throw or give wrong results, but it never accesses memory out of bounds.
"""
function map_nearby end

"""
    cell_add!(pcl::PointCellList{T,F}, p0::SVector{3, F}, id::T)::Nothing
    cell_add!(scl::LineSegCellList{T,F}, p0::SVector{3, F}, p1::SVector{3, F}, id::T)::Nothing
    cell_add!(tcl::TriangleCellList{T,F}, p0::SVector{3, F}, p1::SVector{3, F}, p2::SVector{3, F}, id::T)::Nothing
    cell_add!(cell_list, x, id::T)::Nothing

Insert an object into a cell list, to be found by [`map_nearby`](@ref). The vertices of
the object are separate arguments, or an `SVector` `x` of all of them, such as `SA[p0, p1]`
for a line segment.

The cells an entry is added to depend on the type of the cell list:

- [`PointCellList`](@ref): a [`CellPointEntry`](@ref) is added to the cell containing the
  point.
- [`LineSegCellList`](@ref): a [`CellLineSegEntry`](@ref) is added to every cell the line
  segment passes through.
- [`TriangleCellList`](@ref): a [`CellTriangleEntry`](@ref) is added to every cell the
  axis-aligned bounding box of the triangle touches.

Vertices are not required to be within the grid bounds: parts of the object outside the
grid are stored in the nearest boundary cells, and queries account for this. Objects far
outside the grid accumulate in boundary cells, which can slow down queries near those
boundaries.

Throws an `ArgumentError` if a coordinate of a line segment or triangle is NaN or Inf, or
if the squared length of a line segment overflows `F`.

# Arguments
- `pcl`, `scl`, `tcl`, `cell_list`: the cell list to insert into.
- `p0`, `p1`, `p2`: vertices of the object.
- `x`: `SVector` of the vertices of the object.
- `id`: ID for this object. IDs need not be unique: each call adds a new object,
  even if one with the same ID and coordinates is already stored. It never
  replaces or updates a stored object.
"""
function cell_add! end

"""
    cell_clear!(cell_list)::Nothing

Remove all objects from `cell_list`, a [`PointCellList`](@ref),
[`LineSegCellList`](@ref), or [`TriangleCellList`](@ref). The memory of the
cells is kept, so that adding objects again allocates less.
"""
function cell_clear! end

"""
    CellPointEntry{T,F}

A single point's entry in one voxel cell. Created by [`cell_add!`](@ref)
and read by [`map_nearby`](@ref).

# Fields
- `pos::SVector{3,F}`: point position.
- `id::T`: point ID.
"""
struct CellPointEntry{T,F}
    pos::SVector{3,F}
    id::T
end

struct CellPoint{T,F}
    list::Memory{CellPointEntry{T,F}}
    len::Int
end
CellPoint{T,F}() where{T,F} = CellPoint{T,F}(Memory{CellPointEntry{T,F}}(), 0)

function _cell_push_entry!(old::CELLTYPE, entry::ENTRYTYPE) where {CELLTYPE,ENTRYTYPE}
    old_list = old.list
    cap = length(old_list)
    len = old.len
    list = if cap ≤ len
        new_cap = max(cap<<1, 1)
        @assert new_cap > len
        new_list = Memory{ENTRYTYPE}(undef, new_cap)
        unsafe_copyto!(new_list, 1, old_list, 1, cap)
        new_list
    else
        old_list
    end
    # len+1 ≤ length(list) because the branch above grows the list past len.
    @inbounds list[len+1] = entry
    CELLTYPE(list, len+1)
end

"""
    PointCellList{T,F}(size::SVector{3, Int}, grid_spacing::F)
    PointCellList{T,F}(size::NTuple{3, Int}, grid_spacing::F)

An origin-centered 3D voxel grid for spatial queries on points. The grid spans
`[-size * grid_spacing/2, size * grid_spacing/2)` in each dimension.

Insert points with [`cell_add!`](@ref) and query with
[`map_nearby`](@ref). Use [`cell_clear!`](@ref) to reset.

Positions are not required to be within the grid bounds: points outside the
grid are stored in the nearest boundary cell, and queries account for this.
Points far outside the grid accumulate in boundary cells, which can slow down
queries near those boundaries.

# Arguments
- `size`: number of cells along each axis (x, y, z), at most `maxintfloat(F)`.
- `grid_spacing::F`: side length of each cubic cell.
"""
struct PointCellList{T,F}
    cells::Memory{CellPoint{T,F}}
    size::SVector{3, Int}
    inv_half_grid_spacing::F
end
function PointCellList{T,F}(size::SVector{3, Int}, grid_spacing::F) where {T,F}
    @argcheck all(≥(0), size)
    # The integer coordinates of the cell faces must be exact in F.
    @argcheck all(≤(maxintfloat(F)), size)
    @argcheck grid_spacing > 0
    @argcheck isfinite(grid_spacing)
    inv_half_grid_spacing = 2*inv(grid_spacing)
    @argcheck isfinite(inv_half_grid_spacing)
    # Checked, as a wrapped around length would make the inbounds accesses
    # of cells out of bounds.
    n = Base.checked_mul(Base.checked_mul(size[1], size[2]), size[3])
    cells = Memory{CellPoint{T,F}}(undef, n)
    fill!(cells, CellPoint{T,F}())
    PointCellList{T,F}(cells, size, inv_half_grid_spacing)
end
PointCellList{T,F}(size::NTuple{3, Int}, grid_spacing::F) where {T,F} = PointCellList{T,F}(SVector{3,Int}(size...), grid_spacing)

function cell_clear!(pcl::PointCellList{T,F})::Nothing where {T,F}
    for i in eachindex(pcl.cells)
        pcl.cells[i] = CellPoint{T,F}(pcl.cells[i].list, 0)
    end
end

"""
    cell_points_clear!(pcl::PointCellList)::Nothing

Remove all points. Same as [`cell_clear!`](@ref) with a [`PointCellList`](@ref).
"""
cell_points_clear!(pcl::PointCellList)::Nothing = cell_clear!(pcl)

function cell_add!(pcl::PointCellList{T,F}, pos::SVector{3, F}, id::T)::Nothing where {T,F}
    h2_inv = pcl.inv_half_grid_spacing
    sz = pcl.size
    @argcheck all(>(0), sz)
    strides = SVector(1, sz[1], sz[1]*sz[2])
    # Work in doubled coordinates 2*pos/h so the origin-centering offset is
    # added exactly in Int after the floor, keeping cell assignment accurate
    # for any grid size. Clamp in F before converting to Int so far away
    # positions don't overflow Int; the prevfloat upper bound keeps the
    # resulting index ≤ size - 1.
    pos_norm = clamp.(pos*h2_inv, -F.(sz), prevfloat.(F.(sz)))
    i = round2grid(pos_norm, sz)
    li = dot3(i, strides)
    entry = CellPointEntry{T,F}(pos, id)
    # li is inbounds because pos_norm is clamped to the grid, and cells has
    # length prod(sz).
    @inbounds pcl.cells[begin + li] = _cell_push_entry!(pcl.cells[begin + li], entry)
    nothing
end
@inline cell_add!(pcl::PointCellList{T,F}, x::Point{F}, id::T) where {T,F} = cell_add!(pcl, x[1], id)

"""
    cell_point_add!(pcl::PointCellList{T,F}, pos::SVector{3, F}, id::T)::Nothing

Insert the point at `pos` into the cell list.

Same as [`cell_add!`](@ref) with a [`PointCellList`](@ref), see there for the details.
"""
cell_point_add!(pcl::PointCellList{T,F}, pos::SVector{3, F}, id::T) where {T,F} = cell_add!(pcl, pos, id)

function map_nearby(
        f,
        pcl::PointCellList{T,F},
        pos::SVector{3, F},
        cutoff::F,
        out,
    ) where {T,F}
    cutoff ≤ 0 && return out
    sz = pcl.size
    all(>(0), sz) || return out
    cutoff2 = cutoff * cutoff
    h2_inv = pcl.inv_half_grid_spacing
    strides = SVector(1, sz[1], sz[1]*sz[2])
    # Clamping the query into the grid box makes the cube test below treat
    # boundary cells as extending outward to infinity, so points clamped into
    # boundary cells by cell_add! are never pruned away. For any stored
    # point q in cell c, dist(clamped pos_norm, cube of c) ≤ |pos - q| * 2/h,
    # so the test stays conservative. Clamping in F before converting to Int
    # also keeps far away queries and huge cutoffs from overflowing Int.
    pos_norm = clamp.(pos * h2_inv, -F.(sz), prevfloat.(F.(sz)))
    r_cells = cutoff * h2_inv
    lo = round2grid(max.(pos_norm .- r_cells, -F.(sz)), sz)
    hi = round2grid(min.(pos_norm .+ r_cells, prevfloat.(F.(sz))), sz)
    r2_cells = r_cells * r_cells
    # The per-axis terms of the ball-to-cube distance test are hoisted to
    # their loop levels so the z and y contributions are not recomputed for
    # every cell.
    # Distances are from the faces of the cube, which are exact integers, and
    # not from its center, so that their rounding scales with the coordinates
    # and not with the grid spacing. At most one of the two relu is not zero.
    for iz in lo[3]:hi[3]
        liz = iz*strides[3]
        face_z = 2*iz - sz[3]
        dz2 = (relu(F(face_z) - pos_norm[3]) + relu(pos_norm[3] - F(face_z + 2)))^2
        for iy in lo[2]:hi[2]
            liy = iy*strides[2]
            face_y = 2*iy - sz[2]
            dyz2 = dz2 + (relu(F(face_y) - pos_norm[2]) + relu(pos_norm[2] - F(face_y + 2)))^2
            for ix in lo[1]:hi[1]
                face_x = 2*ix - sz[1]
                dxyz2 = dyz2 + (relu(F(face_x) - pos_norm[1]) + relu(pos_norm[1] - F(face_x + 2)))^2
                dxyz2 ≤ r2_cells || continue
                li = ix + liy + liz
                # li is inbounds because lo and hi are clamped to the grid,
                # and cells has length prod(sz). cs.len ≤ length(cs.list) is
                # a _cell_push_entry! invariant.
                cs = @inbounds pcl.cells[begin + li]
                for j in 1:cs.len
                    entry = @inbounds cs.list[j]
                    sep = entry.pos - pos
                    d2 = dot3(sep, sep)
                    d2 ≤ cutoff2 || continue
                    out, cont = f(entry, sep, out)
                    cont || return out
                end
            end
        end
    end
    out
end

"""
    map_nearby_points(f, pcl::PointCellList{T,F}, pos::SVector{3, F}, cutoff::F, out) -> out

Call `f` for every point in `pcl` within `cutoff` distance of `pos`.

Same as [`map_nearby`](@ref) with a [`PointCellList`](@ref), see there for the
arguments and accuracy.
"""
@inline function map_nearby_points(
        f::Func,
        pcl::PointCellList{T,F},
        pos::SVector{3, F},
        cutoff::F,
        out,
    ) where {Func,T,F}
    # Func makes Julia specialize on f, which it may not do for a function
    # argument that is only passed on.
    map_nearby(f, pcl, pos, cutoff, out)
end
