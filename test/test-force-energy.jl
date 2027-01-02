using SimplexCellLists
using Adapt: adapt
using Test
using StaticArrays

@testset "ForceEnergy" begin
    @testset "ForceEnergyT{Float64}" begin
        nbeads = 4
        fe = ForceEnergyFloat64(nbeads)

        # Initially zero on every bead.
        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end

        # Single push picks up on get_bead_force.
        add_bead_force!(fe, 2, SA[1.5, -2.0, 3.25])
        @test get_bead_force(fe, 1) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 2) === SA[1.5, -2.0, 3.25]
        @test get_bead_force(fe, 3) === SA[0.0, 0.0, 0.0]

        # Accumulates across multiple pushes to the same bead.
        add_bead_force!(fe, 2, SA[0.5, 1.0, -0.25])
        @test get_bead_force(fe, 2) === SA[2.0, -1.0, 3.0]

        # Matches get_force! output for the same index.
        out = zeros(SVector{3, Float64}, nbeads)
        get_force!(fe, out)
        for i in 1:nbeads
            @test get_bead_force(fe, i) === out[i]
        end

        # Allocating get_force matches, in the requested element type.
        @test get_force(fe) == out
        @test get_force(fe) isa Vector{SVector{3, Float64}}
        @test get_force(fe, Float32) isa Vector{SVector{3, Float32}}

        # Energy accumulates, and zero_energy! resets only the energy.
        add_energy!(fe, 1.5)
        add_energy!(fe, -0.25)
        @test get_energy(fe) === 1.25
        zero_energy!(fe)
        @test get_energy(fe) === 0.0
        @test get_bead_force(fe, 2) === SA[2.0, -1.0, 3.0]

        # zero_bead_force! wipes only that bead.
        add_bead_force!(fe, 3, SA[1.0, 1.0, 1.0])
        zero_bead_force!(fe, 2)
        @test get_bead_force(fe, 2) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 3) === SA[1.0, 1.0, 1.0]

        # zero_force_energy! wipes everything.
        add_energy!(fe, 1.0)
        zero_force_energy!(fe)
        @test get_energy(fe) === 0.0
        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end
    end

    @testset "ForceEnergyT{Float32}" begin
        # Returned type is Float64 even when the backing storage is Float32.
        fe = ForceEnergyFloat32(2)
        add_bead_force!(fe, 1, SA{Float32}[1.0f0, 2.0f0, -3.0f0])
        f = get_bead_force(fe, 1)
        @test f isa SVector{3, Float64}
        @test f == SA[1.0, 2.0, -3.0]
    end

    @testset "ForceEnergyFixedPoint" begin
        nbeads = 3
        fe = ForceEnergyFixedPoint{30, 30}(nbeads)

        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end

        add_bead_force!(fe, 1, SA[0.25, -0.5, 1.0])
        add_bead_force!(fe, 3, SA[2.0, 0.0, -1.5])
        add_bead_force!(fe, 1, SA[0.125, 0.25, 0.0])

        f1 = get_bead_force(fe, 1)
        @test f1 isa SVector{3, Float64}
        @test f1 ≈ SA[0.375, -0.25, 1.0]
        @test get_bead_force(fe, 2) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 3) ≈ SA[2.0, 0.0, -1.5]

        # Matches get_force! output.
        out = zeros(SVector{3, Float64}, nbeads)
        get_force!(fe, out)
        for i in 1:nbeads
            @test get_bead_force(fe, i) ≈ out[i]
        end

        # get_force! converts to the output vector's element type.
        out32 = zeros(SVector{3, Float32}, nbeads)
        get_force!(fe, out32)
        for i in 1:nbeads
            @test out32[i] ≈ SVector{3, Float32}(get_bead_force(fe, i))
        end

        # Energy accumulates in fixed point, and zero_energy! resets it.
        add_energy!(fe, 1.5)
        add_energy!(fe, -0.25)
        @test get_energy(fe) ≈ 1.25
        @test get_energy(fe, Float32) isa Float32
        zero_energy!(fe)
        @test get_energy(fe) === 0.0

        # zero_bead_force! wipes only that bead.
        zero_bead_force!(fe, 1)
        @test get_bead_force(fe, 1) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 3) ≈ SA[2.0, 0.0, -1.5]

        # Zeroing wipes per-bead view too.
        add_energy!(fe, 1.0)
        zero_force_energy!(fe)
        @test get_energy(fe) === 0.0
        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end

        # Quantization truncates toward zero symmetrically: adding a
        # contribution and its exact negation cancels exactly, even for values
        # that don't quantize exactly.
        v = SA[0.3, -1e-9, 7.123456789]
        add_bead_force!(fe, 1, v)
        add_bead_force!(fe, 1, -v)
        add_energy!(fe, 0.3)
        add_energy!(fe, -0.3)
        @test get_bead_force(fe, 1) === SA[0.0, 0.0, 0.0]
        @test get_energy(fe) === 0.0
    end

    @testset "$FE" for FE in (ForceNoEnergyFixedPoint{30}, AtomicForceNoEnergyFixedPoint{30})
        nbeads = 3
        fe = FE(nbeads)

        @test get_nbeads(fe) == nbeads
        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end

        add_bead_force!(fe, 1, SA[0.25, -0.5, 1.0])
        add_bead_force!(fe, 3, SA[2.0, 0.0, -1.5])
        add_bead_force!(fe, 1, SA[0.125, 0.25, 0.0])
        @test get_bead_force(fe, 1) ≈ SA[0.375, -0.25, 1.0]
        @test get_bead_force(fe, 2) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 3) ≈ SA[2.0, 0.0, -1.5]

        # Energy is discarded: add_energy!/zero_energy! are no-ops, and reading
        # the energy errors instead of returning a made-up value.
        add_energy!(fe, 5.0)
        zero_energy!(fe)
        @test_throws MethodError get_energy(fe)

        # Matches get_force! output.
        out = zeros(SVector{3, Float64}, nbeads)
        get_force!(fe, out)
        for i in 1:nbeads
            @test get_bead_force(fe, i) ≈ out[i]
        end

        # zero_bead_force! wipes only that bead.
        zero_bead_force!(fe, 1)
        @test get_bead_force(fe, 1) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 3) ≈ SA[2.0, 0.0, -1.5]

        zero_force_energy!(fe)
        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end
    end

    @testset "combine_force_energy! bit-exact for matching $FE" for FE in (ForceNoEnergyFixedPoint{30}, AtomicForceNoEnergyFixedPoint{30})
        nbeads = 4
        a = FE(nbeads)
        b = FE(nbeads)
        ref = FE(nbeads)

        contribs_a = [(1, SA[0.25, -0.5, 1.0]), (3, SA[2.0, 0.0, -1.5]), (1, SA[0.125, 0.25, 0.0])]
        contribs_b = [(2, SA[0.5, 0.5, 0.5]), (3, SA[-1.0, 1.0, 0.0]), (4, SA[0.75, -0.25, 0.125])]

        for (i, f) in contribs_a
            add_bead_force!(a, i, f)
            add_bead_force!(ref, i, f)
        end
        for (i, f) in contribs_b
            add_bead_force!(b, i, f)
            add_bead_force!(ref, i, f)
        end

        combine_force_energy!(a, b)

        # Underlying Int64 storage matches bit-for-bit.
        @test a.forces == ref.forces
    end

    @testset "AtomicForceNoEnergyFixedPoint adds from many threads" begin
        n = 100_000
        fe = AtomicForceNoEnergyFixedPoint{30}(2)
        Threads.@threads for i in 1:n
            add_bead_force!(fe, 2, SA[1.0, -2.0, 0.5*i])
        end
        @test get_force(fe) == [SA[0.0, 0.0, 0.0], SA[1.0*n, -2.0*n, 0.25*n*(n + 1)]]

        # Out-of-range index is rejected.
        @test_throws BoundsError add_bead_force!(fe, 3, SA[1.0, 0.0, 0.0])
    end

    @testset "adapt AtomicForceNoEnergyFixedPoint" begin
        fe = AtomicForceNoEnergyFixedPoint{20}(view(zeros(Int64, 8), 1:6))
        add_bead_force!(fe, 1, SA[1.0, 2.0, 3.0])
        copied = adapt(Array, fe)
        @test copied isa AtomicForceNoEnergyFixedPoint{20}
        @test get_force(copied) == get_force(fe) == [SA[1.0, 2.0, 3.0], SA[0.0, 0.0, 0.0]]
    end

    @testset "combine_force_energy! bit-exact for matching FixedPoint" begin
        # Combining two ForceEnergyFixedPoint buffers with matching F,E should
        # produce results identical (bit-for-bit) to accumulating every
        # contribution into a single buffer from the start.
        nbeads = 4
        F, E = 30, 30
        a = ForceEnergyFixedPoint{F, E}(nbeads)
        b = ForceEnergyFixedPoint{F, E}(nbeads)
        ref = ForceEnergyFixedPoint{F, E}(nbeads)

        contribs_a = [(1, SA[0.25, -0.5, 1.0]), (3, SA[2.0, 0.0, -1.5]), (1, SA[0.125, 0.25, 0.0])]
        contribs_b = [(2, SA[0.5, 0.5, 0.5]), (3, SA[-1.0, 1.0, 0.0]), (4, SA[0.75, -0.25, 0.125])]

        for (i, f) in contribs_a
            add_bead_force!(a, i, f)
            add_bead_force!(ref, i, f)
        end
        add_energy!(a, 1.5)
        add_energy!(ref, 1.5)

        for (i, f) in contribs_b
            add_bead_force!(b, i, f)
            add_bead_force!(ref, i, f)
        end
        add_energy!(b, -0.75)
        add_energy!(ref, -0.75)

        combine_force_energy!(a, b)

        # Underlying Int64 storage matches bit-for-bit.
        @test a.forces == ref.forces
        @test a.energy === ref.energy
    end

    @testset "combine_force_energy! generic path on FixedPoint" begin
        # Using the generic combine_force_energy! (e.g. via differing F,E or a
        # mixed-type combine) goes through float round-tripping. Sanity-check
        # that the result still agrees on the values we use here, but is *not*
        # guaranteed bit-exact.
        nbeads = 2
        a = ForceEnergyFixedPoint{30, 30}(nbeads)
        b = ForceEnergyFixedPoint{20, 30}(nbeads)
        add_bead_force!(a, 1, SA[0.25, 0.5, -1.0])
        add_bead_force!(b, 1, SA[0.125, -0.25, 2.0])
        combine_force_energy!(a, b)
        @test get_bead_force(a, 1) ≈ SA[0.375, 0.25, 1.0]
    end

    @testset "combine_force_energy! generic path on ForceEnergyT" begin
        nbeads = 3
        a = ForceEnergyFloat64(nbeads)
        b = ForceEnergyFloat64(nbeads)
        add_bead_force!(a, 1, SA[1.0, 2.0, 3.0])
        add_energy!(a, 0.5)
        add_bead_force!(b, 1, SA[0.5, -1.0, 0.25])
        add_bead_force!(b, 2, SA[1.0, 0.0, 0.0])
        add_energy!(b, 0.25)

        @test combine_force_energy!(a, b) === a
        @test get_bead_force(a, 1) === SA[1.5, 1.0, 3.25]
        @test get_bead_force(a, 2) === SA[1.0, 0.0, 0.0]
        @test get_bead_force(a, 3) === SA[0.0, 0.0, 0.0]
        @test get_energy(a) === 0.75

        # The input accumulator is unchanged.
        @test get_bead_force(b, 1) === SA[0.5, -1.0, 0.25]
        @test get_energy(b) === 0.25

        # Mismatched bead counts are rejected.
        @test_throws Exception combine_force_energy!(a, ForceEnergyFloat64(nbeads + 1))
    end

    @testset "DebugForceEnergy" begin
        nbeads = 3
        fe = DebugForceEnergy{Float64}(nbeads)

        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end

        add_bead_force!(fe, 2, SA[1.0, 2.0, 3.0])
        add_bead_force!(fe, 2, SA[0.5, -1.0, 0.0])
        add_bead_force!(fe, 3, SA[-1.0, 0.0, 0.0])

        @test get_bead_force(fe, 1) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 2) === SA[1.5, 1.0, 3.0]
        @test get_bead_force(fe, 3) === SA[-1.0, 0.0, 0.0]

        # Matches get_force! output.
        out = zeros(SVector{3, Float64}, nbeads)
        get_force!(fe, out)
        for i in 1:nbeads
            @test get_bead_force(fe, i) === out[i]
        end

        # Energy sums the recorded contributions, zero_energy! clears them.
        add_energy!(fe, 1.5)
        add_energy!(fe, -0.25)
        @test get_energy(fe) === 1.25
        zero_energy!(fe)
        @test get_energy(fe) === 0.0

        # zero_bead_force! wipes only that bead.
        zero_bead_force!(fe, 2)
        @test get_bead_force(fe, 2) === SA[0.0, 0.0, 0.0]
        @test get_bead_force(fe, 3) === SA[-1.0, 0.0, 0.0]

        # Out-of-range index is rejected.
        @test_throws Exception get_bead_force(fe, 0)
        @test_throws Exception get_bead_force(fe, nbeads + 1)
        @test_throws Exception add_bead_force!(fe, nbeads + 1, SA[1.0, 0.0, 0.0])
        @test_throws Exception zero_bead_force!(fe, nbeads + 1)

        add_energy!(fe, 1.0)
        zero_force_energy!(fe)
        @test get_energy(fe) === 0.0
        for i in 1:nbeads
            @test get_bead_force(fe, i) === SA[0.0, 0.0, 0.0]
        end
    end

    @testset "NullForceEnergy" begin
        nbeads = 4
        fe = NullForceEnergy(nbeads)

        @test get_nbeads(fe) == nbeads

        # All writes are no-ops.
        add_bead_force!(fe, 2, SA[1.0, 2.0, 3.0])
        add_energy!(fe, 1.5)
        zero_bead_force!(fe, 2)
        zero_energy!(fe)
        zero_force_energy!(fe)

        # Nothing is accumulated, so reading results errors.
        @test_throws MethodError get_energy(fe)
        @test_throws MethodError get_bead_force(fe, 1)
        @test_throws MethodError get_force!(fe, zeros(SVector{3, Float64}, nbeads))
        @test_throws MethodError get_force(fe)
    end

    @testset "show" begin
        plain(x; kwargs...) = repr(MIME"text/plain"(), x; kwargs...)
        fe = ForceEnergyFloat64(3)
        add_bead_force!(fe, 2, SA[1.0, -2/3, 0.0])
        add_energy!(fe, 0.5)
        @test plain(fe) == """
            ForceEnergyFloat64 with 3 beads:
              energy: 0.5
              forces:
                1: [0.0, 0.0, 0.0]
                2: [1.0, -0.666667, 0.0]
                3: [0.0, 0.0, 0.0]"""
        @test plain(ForceEnergyFloat32(0)) == """
            ForceEnergyFloat32 with 0 beads:
              energy: 0.0"""

        # A limited display shows only the first and last beads.
        limited = IOContext(devnull, :limit => true, :displaysize => (12, 80))
        @test plain(ForceEnergyFloat64(1000); context=limited) == """
            ForceEnergyFloat64 with 1000 beads:
              energy: 0.0
              forces:
                   1: [0.0, 0.0, 0.0]
                   2: [0.0, 0.0, 0.0]
                   3: [0.0, 0.0, 0.0]
                   ⋮
                 999: [0.0, 0.0, 0.0]
                1000: [0.0, 0.0, 0.0]"""

        # Fixed point shows converted values, not the raw integers.
        fx = ForceEnergyFixedPoint{30, 30}(2)
        add_bead_force!(fx, 1, SA[0.5, 0.25, -1.0])
        add_energy!(fx, 2.5)
        @test plain(fx) == """
            ForceEnergyFixedPoint{30, 30} with 2 beads:
              energy: 2.5
              forces:
                1: [0.5, 0.25, -1.0]
                2: [0.0, 0.0, 0.0]"""

        nfx = ForceNoEnergyFixedPoint{30}(1)
        add_bead_force!(nfx, 1, SA[0.5, 0.25, -1.0])
        @test plain(nfx) == """
            ForceNoEnergyFixedPoint{30} with 1 bead and no energy:
              forces:
                1: [0.5, 0.25, -1.0]"""
        afx = AtomicForceNoEnergyFixedPoint{30}(1)
        add_bead_force!(afx, 1, SA[0.5, 0.25, -1.0])
        @test plain(afx) == """
            AtomicForceNoEnergyFixedPoint{30, Vector{Int64}} with 1 bead and no energy:
              forces:
                1: [0.5, 0.25, -1.0]"""
        # With one header line, one more bead fits than above.
        @test plain(ForceNoEnergyFixedPoint{30}(1000); context=limited) == """
            ForceNoEnergyFixedPoint{30} with 1000 beads and no energy:
              forces:
                   1: [0.0, 0.0, 0.0]
                   2: [0.0, 0.0, 0.0]
                   3: [0.0, 0.0, 0.0]
                   ⋮
                 998: [0.0, 0.0, 0.0]
                 999: [0.0, 0.0, 0.0]
                1000: [0.0, 0.0, 0.0]"""

        dfe = DebugForceEnergy{Rational{Int}}(2)
        add_bead_force!(dfe, 1, SA[1//3, 0, 0])
        add_bead_force!(dfe, 1, SA[1//3, 0, 0])
        add_energy!(dfe, 1//7)
        @test plain(dfe) == """
            DebugForceEnergy{Rational{Int64}} with 2 beads:
              1 energy contribution, 2 force contributions
              energy: 1//7
              forces:
                1: [2//3, 0, 0]
                2: [0, 0, 0]"""
        # With three header lines, one less bead fits than above.
        @test plain(DebugForceEnergy{Float64}(1000); context=limited) == """
            DebugForceEnergy{Float64} with 1000 beads:
              0 energy contributions, 0 force contributions
              energy: 0.0
              forces:
                   1: [0.0, 0.0, 0.0]
                   2: [0.0, 0.0, 0.0]
                   ⋮
                 999: [0.0, 0.0, 0.0]
                1000: [0.0, 0.0, 0.0]"""

        @test plain(NullForceEnergy(1)) == "NullForceEnergy with 1 bead, discarding all forces and energy"
    end
end
nothing
