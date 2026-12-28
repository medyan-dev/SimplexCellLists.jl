# Check the rules in the docstring of `map_nearby` for all
# three cell lists, against exact distances from `Rational{BigInt}` coordinates.
using SimplexCellLists
using SimplexCellLists: Simplex, Point
using StaticArrays
using Random
using Test

# An empty cell list for objects of type `Simplex{N,F}`.
contract_list(::Type{Simplex{1,F}}, sz, h) where F = PointCellList{Int,F}(sz, h)
contract_list(::Type{Simplex{2,F}}, sz, h) where F = LineSegCellList{Int,F}(sz, h)
contract_list(::Type{Simplex{3,F}}, sz, h) where F = TriangleCellList{Int,F}(sz, h)

# The `(id, sep)` of each call, stopping early at call number `stop_at`.
function contract_calls(l, pos::SVector{3,F}, cutoff::F, stop_at=typemax(Int)) where F
    map_nearby(l, pos, cutoff, Tuple{Int,SVector{3,F}}[]) do entry, sep, out
        push!(out, (entry.id, sep))
        out, length(out) < stop_at
    end
end

exact(p::SVector{3,<:Real}) = SVector{3,Rational{BigInt}}(p)
exact(x::Simplex{N}) where N = SVector{N}(map(exact, x))
exact_dist(p::SVector{3}, x::Simplex) = sqrt(BigFloat(dist_sqr(SA[exact(p)], exact(x))))

# The largest error allowed, `E`.
function contract_error(pos::SVector{3,F}, x::Simplex{N,F}) where {N,F}
    l = max(maximum(abs, pos), maximum(p -> maximum(abs, p), x))
    64*big(eps(F))*big(l) + big(floatmin(F))^(1//4)
end

# Descriptions of the rules broken by a query of `l`, which holds `objects`
# with their indices as IDs. `ds` and `Es` are the `d` and `E` of each object.
function contract_violations(l, objects, ds, Es, pos, cutoff)
    broken = String[]
    calls = contract_calls(l, pos, cutoff)
    for (i, x) in pairs(objects)
        n = count(c -> c[1] == i, calls)
        d, E = ds[i], Es[i]
        case = "object $i, $x, pos = $pos, cutoff = $cutoff, size = $(l.size), inv_half_grid_spacing = $(l.inv_half_grid_spacing)"
        d < cutoff - E && n != 1 && push!(broken, "rule 1, $n calls: $case")
        d > cutoff + E && n != 0 && push!(broken, "rule 2, $n calls: $case")
        n > 1 && push!(broken, "rule 3, $n calls: $case")
        for (id, sep) in calls
            id == i || continue
            abs(sqrt(BigFloat(sum(abs2, exact(sep)))) - d) ≤ E || push!(broken, "rule 4, sep = $sep: $case")
            exact_dist(exact(pos) + exact(sep), x) ≤ E || push!(broken, "rule 5, sep = $sep: $case")
        end
    end
    for k in eachindex(calls)
        contract_calls(l, pos, cutoff, k) == calls[1:k] || push!(broken, "stopping at call $k: pos = $pos, cutoff = $cutoff")
    end
    broken
end

# A random number between `lo` and `hi`, uniform in its logarithm.
log_rand(rng, lo::F, hi::F) where F = clamp(F(exp(log(lo) + rand(rng)*(log(hi) - log(lo)))), lo, hi)
rand_vec(rng, ::Type{F}) where F = 2*rand(rng, SVector{3,F}) .- 1

# Random grid, objects, and query point inside the limits of the rules.
function contract_case(rng, ::Type{Simplex{N,F}}) where {N,F}
    hmin = floatmin(F)^F(1/4)
    hmax = floatmax(F)^F(1/4)/4
    limit = prevfloat(hmax)
    # Mostly ordinary coordinates, but also up to the limit and down to underflow.
    scale = rand(rng, Bool) ? log_rand(rng, F(1e-2), F(1e3)) : rand(rng, Bool) ? limit : log_rand(rng, hmin, limit)
    # Mostly a few cells per object, but also any other spacing.
    h = rand(rng) < 0.7 ? clamp(scale*log_rand(rng, F(1e-3), F(1e3)), hmin, hmax) : log_rand(rng, hmin, hmax)
    sz = rand(rng) < 0.1 ? SVector{3,Int}(shuffle(rng, [1000, 1, 2])) : rand(rng, SVector{3,Int64}) .& 7 .+ 1
    # Sometimes put coordinates on the faces of cells.
    function fix(p)
        p = map(x -> rand(rng) < 0.1 ? round(2*x/h)*(h/2) : x, p)
        clamp.(p, -limit, limit)
    end
    center = rand_vec(rng, F)*scale
    spread = scale*log_rand(rng, F(1e-6), F(1))
    objects = map(1:3) do _
        x = MVector{N,SVector{3,F}}(ntuple(_ -> fix(center + spread*rand_vec(rng, F)), N))
        if N > 1 && rand(rng) < 0.1
            x[2] = x[1] # degenerate
        end
        if N > 1 && rand(rng) < 0.2
            a = rand(rng, 1:3) # parallel to an axis plane
            x[2] = Base.setindex(x[2], x[1][a], a)
        end
        Simplex{N,F}(x)
    end
    push!(objects, objects[1]) # added twice
    pos = if rand(rng) < 0.1
        objects[1][1] # touching
    else
        fix(rand(rng, objects)[1] + spread*log_rand(rng, F(1e-3), F(10))*rand_vec(rng, F))
    end
    sz, h, objects, pos
end

# Run `f`, which may reject coordinates that are not finite or too large.
# Return true if it did not throw. Any other error is rethrown.
function allow_throw(f)
    try
        f()
        true
    catch e
        e isa Union{ArgumentError, InexactError} || rethrow()
        false
    end
end

@testset "cell list contract $N vertices $F" for N in 1:3, F in (Float32, Float64)
    S = Simplex{N,F}
    @testset "random cases" begin
        rng = Xoshiro(1234)
        broken = String[]
        n_found = 0
        n_not_found = 0
        for trial in 1:3000
            sz, h, objects, pos = contract_case(rng, S)
            l = contract_list(S, sz, h)
            for (i, x) in pairs(objects)
                cell_add!(l, x, i)
            end
            ds = [exact_dist(pos, x) for x in objects]
            Es = [contract_error(pos, x) for x in objects]
            # The hardest cutoffs are the first ones where the object must be
            # found, and where it must not be.
            cutoffs = F[]
            for i in 1:3
                push!(cutoffs, nextfloat(F(ds[i] + Es[i], RoundUp)))
                push!(cutoffs, prevfloat(F(ds[i] - Es[i], RoundDown)))
            end
            push!(cutoffs, F(2*rand(rng)*maximum(ds)))
            for cutoff in cutoffs
                cutoff > 0 || continue
                append!(broken, contract_violations(l, objects, ds, Es, pos, cutoff))
                n_found += count(ds .< cutoff .- Es)
                n_not_found += count(ds .> cutoff .+ Es)
            end
        end
        @test first(broken, 5) == String[]
        # The cases must check both rules 1 and 2 many times.
        @test n_found > 10_000
        @test n_not_found > 10_000
    end

    @testset "cell_add! with separate vertices" begin
        a = contract_list(S, SVector(3, 3, 3), F(1))
        b = contract_list(S, SVector(3, 3, 3), F(1))
        x = S(ntuple(i -> SVector{3,F}(i == 1, i == 2, i == 3), N))
        @test cell_add!(a, x, 1) === nothing
        @test cell_add!(b, x..., 1) === nothing
        entries(l) = [c.list[1:c.len] for c in l.cells]
        @test entries(a) == entries(b)
        @test sum(length, entries(a)) > 0
    end

    @testset "cell_clear!" begin
        l = contract_list(S, SVector(3, 3, 3), F(1))
        x = S(ntuple(i -> SVector{3,F}(i == 1, i == 2, i == 3), N))
        pos = zero(SVector{3,F})
        cell_add!(l, x, 1)
        @test first.(contract_calls(l, pos, F(2))) == [1]
        @test cell_clear!(l) === nothing
        @test isempty(contract_calls(l, pos, F(2)))
        cell_add!(l, x, 2)
        @test first.(contract_calls(l, pos, F(2))) == [2]
    end

    @testset "no out of bounds access outside the limits" begin
        # Pkg.test runs with --check-bounds=yes, so an access out of bounds throws.
        rng = Xoshiro(1234)
        special = F[0, 1, -1, floatmin(F), 1/floatmin(F), floatmax(F), -floatmax(F), Inf, -Inf, NaN]
        spacings = F[8*inv(floatmax(F)), floatmin(F), 1, floatmax(F)]
        n_queries = 0
        for trial in 1:3000
            l = contract_list(S, SVector{3}(rand(rng, 1:5, 3)), rand(rng, spacings))
            for i in 1:3
                x = S(ntuple(_ -> SVector{3,F}(rand(rng, special, 3)), N))
                allow_throw(() -> cell_add!(l, x, i))
            end
            allow_throw(() -> contract_calls(l, SVector{3,F}(rand(rng, special, 3)), rand(rng, special))) && (n_queries += 1)
        end
        @test n_queries > 1000
    end
end
