# A smooth mass-parametric density, independent of any Tcc reference mass.
struct MassTestChannel <: AbstractxDD
    ms::NamedTuple{(:m1, :m2, :m3),Tuple{Float64,Float64,Float64}}
end
xDDPhaseSpace.ρ_thr(d::MassTestChannel, m::Real) = m <= sum(d.ms) ? 0.0 : 1 - (sum(d.ms) / m)^2
xDDPhaseSpace.ρ_thr(d::MassTestChannel, m::Complex) = 1 - (sum(d.ms) / m)^2
xDDPhaseSpace.ρ_tb(d::MassTestChannel, m::Real) = ρ_thr(d, m)

# The threshold must never be passed to the numerical sampler.
struct ThresholdTrap <: AbstractxDD
    ms::NamedTuple{(:m1, :m2, :m3),Tuple{Float64,Float64,Float64}}
    proxy::Float64
    density::Float64
end
xDDPhaseSpace.ρ_thr(d::ThresholdTrap, m::Real) = m == sum(d.ms) ? error("sampled threshold") : d.density
xDDPhaseSpace.ρ_tb(d::ThresholdTrap, m::Real) = d.proxy

@testset "Mass-parametric interpolation and exact cutoff matching" begin
    for threshold in (2.0, 4.7)
        channel = MassTestChannel((m1=0.2, m2=0.8, m3=threshold - 1))
        cutoff = threshold + 0.10025 # deliberately off the regular grid
        cached = interpolated(channel, cutoff; mstep=0.0005)
        knots = cached.itr.knots[1]
        @test first(knots) == threshold
        @test knots[2] - knots[1] ≈ 0.0005
        @test last(knots) == cutoff
        @test all(diff(knots) .> 0)
        @test cached.itr.coefs[1] == 0
        @test cached.itr.coefs[end] == ρ_thr(channel, cutoff)
        @test ρ_thr(cached, threshold - 0.01) == 0
        @test ρ_thr(cached, threshold) == 0
        for m in (threshold + 0.02525, cutoff, cutoff + 0.2, 10threshold)
            @test isapprox(ρ_thr(cached, m), ρ_thr(channel, m); rtol=2e-5)
        end
        @test ρ_thr(cached, prevfloat(cutoff)) ≈ ρ_thr(cached, cutoff) rtol=1e-12
        for z in (cutoff - 0.01im, cutoff + 0.01im, threshold - 0.01 + 0im)
            @test ρ_thr(cached, z) == ρ_thr(channel, z)
        end
        coarse = interpolated(channel, cutoff; mstep=1.0)
        @test coarse.itr.knots[1] == [threshold, cutoff]
        for step in (0, -0.1, NaN, Inf, eps(threshold) / 4)
            @test_throws ArgumentError interpolated(channel, cutoff; mstep=step)
        end
        for badcutoff in (threshold, threshold - 0.1, NaN, Inf)
            @test_throws ArgumentError interpolated(channel, badcutoff)
        end
    end
    ms = (m1=0.2, m2=0.8, m3=1.0)
    cached = interpolated(ThresholdTrap(ms, 1.0, 1.0), 2.1; mstep=0.03)
    @test cached.itr.coefs[1] == 0
    @test last(cached.itr.knots[1]) == 2.1
    for proxy in (0.0, -1.0, NaN, Inf)
        @test_throws ArgumentError interpolated(ThresholdTrap(ms, proxy, 1.0), 2.1)
    end
    for density in (-1.0, NaN, Inf)
        @test_throws ArgumentError interpolated(ThresholdTrap(ms, 1.0, density), 2.1)
    end
    @test_throws ArgumentError interpolated(ThresholdTrap(ms, 1e-310, 1e10), 2.1)
end

@testset "Physical real thresholds with non-nominal masses" begin
    ms = (m1=0.15, m2=1.8, m3=1.9)
    shape = BW(m=2.1, Γ=0.001)
    for channel in (πDD(ms, shape, shape), γDD(ms, shape, shape, 2.3, -0.8))
        threshold = sum(ms)
        @test ρ_thr(channel, threshold) == 0
        @test ρ_thr(channel, threshold - 0.1) == 0
        @test ρ_tb(channel, shape.m + ms.m2) == 0
        @test ρ_tb(channel, shape.m + ms.m2 - 0.1) == 0
        cached = interpolated(channel, 4.1; mstep=0.04)
        @test cached.itr.coefs[1] == 0
        @test ρ_thr(cached, prevfloat(4.1)) ≈ ρ_thr(channel, 4.1) rtol=1e-12
    end
end
