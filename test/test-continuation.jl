using Test, xDDPhaseSpace, QuadGK
const PS = xDDPhaseSpace
include("distinct-branches.jl")

@testset "Transported Dalitz contours" begin
    ms = (m1=0.13957039, m2=1.86483, m3=1.86483)
    r = BW(m=2.0102558, Γ=83.4e-6)
    d = πDD(ms, r, r)
    m = r.m + ms.m3 + 0.0005 - 0.001im
    @test_throws DomainError ρ_thr(d, conj(m))
    @test_throws DomainError discontinuity(d, conj(m))

    # Independent reference from separated two-dimensional cubature.
    ref = (2.82470967 - 1.70904965im)*1e-4
    value = ρ_thr(d, m)
    @test value ≈ ref rtol=2e-7
    # Prescribe a second contour to check that deforming the path preserves the density.
    t = PS._topology(first(PS._pairs(d)))
    points = [complex(ms.m1+ms.m2), r.m+0.0015, m-ms.m3]
    @test 2*PS._outer_integral(t, m, points, 1e-8) ≈ value rtol=2e-7

    @testset "Two turns with $(typeof(shape))" for shape in (
        r, BW_Swave(m=r.m, g=0.047, ma=ms.m1, mb=ms.m2),
    )
        ch = πDD(ms, shape, shape)
        b = first(branch_points(ch))
        @test ρ_thr(ch, real(m)-1e-10im) ≈ ρ_thr(ch, real(m)) rtol=3e-5
        z = b-1e-5im
        @test ρ_thr(ch, z-1e-10)-ρ_thr(ch, z+1e-10) ≈ discontinuity(ch, z) rtol=1e-5

        # Lift the root continuously by choosing the nearest sign at each step.
        n = 6
        turns = ((0:2n) .+ 0.25) ./ n
        path = b .+ 9e-6 .* cispi.(2 .* turns)
        root = sqrt(first(path)-b)
        vals = ComplexF64[]
        for (z, turn) in zip(path, turns)
            chart = cispi(0.25)*sqrt(-im*(z-b))
            root = abs(chart-root) < abs(chart+root) ? chart : -chart
            base, jump = ρ_thr(ch, z), discontinuity(ch, z)
            push!(vals, root == chart ? base : base+jump)
            @test last(vals) ≈ (0.75 < turn < 1.75 ? base+jump : base)
        end
        @test abs(vals[n+1]-vals[1]) > 0.1abs(vals[1])
        @test vals[end] ≈ vals[1] rtol=1e-8
    end

    neutral = BW(m=2.00685, Γ=55.2e-6)
    ms0 = (m1=0.1349768, m2=1.86965, m3=ms.m3)
    distinct = πDD(ms0, r, neutral)
    @test_throws ArgumentError discontinuity(distinct, m)
    for ch in (
        distinct,
        πDD(ms0, BW_Swave(m=r.m, g=0.047, ma=ms0.m1, mb=ms0.m2),
            BW_Swave(m=neutral.m, g=0.047, ma=ms0.m1, mb=ms0.m3)),
        γDD((m1=0.0, m2=ms0.m2, m3=ms0.m3), r, neutral, 2.3, -0.8),
    )
        check_branches(ch)
    end
    single = πDD(ms0, ZeroBW(m=r.m, Γ=r.Γ), neutral)
    @test discontinuity(single, m) ≈ discontinuity(single, m, :R13)
    @test_throws ArgumentError discontinuity(single, m, :R12)
end

@testset "Direct continuation through a table" begin
    r = BW(m=2.0102558, Γ=83.4e-6)
    channel = πDD((m1=0.13957039, m2=1.86483, m3=1.86483), r, r)
    table = interpolated(channel, 3.876; mstep=0.001)
    z = 3.8755 - 0.001im
    @test ρ_thr(table, z; rtol=1e-5) == ρ_thr(channel, z; rtol=1e-5)
    @test discontinuity(table, z, :R12) == discontinuity(channel, z)
end
