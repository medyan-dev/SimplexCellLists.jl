# Defines `pos` and `inputs` for the ring of line segment chains.
using SimplexCellLists
using StaticArrays

function load_cylinders()
    data = read(joinpath(@__DIR__, "ring-system-line-segs-f32.bin"))
    cylinders = collect(reinterpret(SimplexCellLists.LineSeg{Float32}, data))
    # center
    cylinders .+= (SA[SA[-2000,-2000,-200], SA[-2000,-2000,-200]],)
    cylinders
end

# Convert the line segments into positions and Lines,
# merging neighboring end points that match.
function load_line_system()
    cylinders = load_cylinders()
    pos = SimplexCellLists.Vec3{Float32}[]
    lines = LineIdxPart[]
    for cyl in cylinders
        if isempty(pos) || last(pos) != cyl[1]
            push!(pos, cyl[1])
        end
        push!(pos, cyl[2])
        push!(lines, LineIdxPart(length(pos) - 1, length(pos)))
    end
    pos, lines
end

pos, lines = load_line_system()

radius = 3.0f0
skin = 7.0f0
stiffness = 500.0f0

# Exclude adjacent pairs: consecutive lines that share a merged point
no_collide_pairs = empty_no_collide_pairs()
for k in 1:length(lines)-1
    if lines[k].j == lines[k+1].i
        push!(no_collide_pairs[Int(SimplexCellLists.CollideLine_Line)], UInt32(k) => UInt32(k+1))
    end
end

policy = DefaultCollidePolicy()
inputs = NeighborListInputs(policy;
    lines,
    l_radius = fill(radius, length(lines)),
    l_params = fill(DefaultObjectParams(stiffness, UInt32(1), UInt32(0)), length(lines)),
    no_collide_pairs,
    skin,
)
