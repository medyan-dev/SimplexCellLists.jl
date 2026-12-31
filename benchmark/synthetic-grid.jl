# Run with julia --threads=4,0 --project=benchmark benchmark/synthetic-grid.jl
using SimplexCellLists, Random, StaticArrays

function synthetic_segments(n)
    rng = Xoshiro(123)
    pos = SVector{3, Float64}[]
    for _ in 1:n
        start = 1000 * rand(rng, SVector{3, Float64})
        direction = randn(rng, SVector{3, Float64})
        len = rand(rng, (4.0, 16.0, 64.0, 128.0))
        push!(pos, start, start + len * direction / sqrt(sum(abs2, direction)))
    end
    inputs = NeighborListInputs(DefaultCollidePolicy();
        clines = CLineIdxPart.(1:2:2n),
        c_radius = fill(2f0, n),
        c_params = fill(DefaultObjectParams(1f0, UInt32(1), UInt32(0)), n),
        skin = 1f0)
    pos, inputs
end

function measure_grid()
    pos, inputs = synthetic_segments(20_000)
    lists = [NeighborLists(inputs.policy) for _ in 1:3]
    ws = GridWorkspace(pos, inputs.policy)
    times = zeros(31, 3)
    bytes = zeros(Int, 31, 3)
    # Rotate the order and discard the warm-up round.
    for round in 0:31
        for j in 1:3
            i = mod1(j + round, 3)
            inputs.nthreads = i == 3 ? 4 : 1
            result = @timed if i == 1
                setup_neighbors_grid!(lists[i], pos, inputs)
            else
                setup_neighbors_grid!(lists[i], pos, inputs, ws)
            end
            if round > 0
                times[round, i] = result.time * 1000
                bytes[round, i] = result.bytes
            end
        end
        @assert lists[1].CCNL == lists[2].CCNL == lists[3].CCNL
    end
    println(length(lists[1].CCNL), " edges, ", Threads.nthreads(:default), " available threads")
    for (i, label) in enumerate(("serial", "serial reuse", "parallel reuse"))
        println(label, " median ms ", sort(times[:, i])[16], ", median bytes ", sort(bytes[:, i])[16])
    end
end

measure_grid()
