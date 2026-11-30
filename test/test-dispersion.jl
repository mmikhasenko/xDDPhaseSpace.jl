@testset "Analytic dispersion and regulator convergence" begin
    for threshold in (2.0, 4.7)
        channel = MassTestChannel((m1=0.2, m2=0.8, m3=threshold - 1))
        cutoff = threshold + 0.1
        cached = interpolated(channel, cutoff; mstep=0.0005)
        exact(m) = (1 + (threshold^2 / m^2 - 1) * log(1 - m^2 / threshold^2)) / π
        for z in (threshold - 0.1 + 0im, cutoff + 0.03im, cutoff - 0.03im)
            @test dispersive(cached, z) ≈ exact(z) rtol=2e-5
        end
        @test dispersive(cached, 0.0 + 0im) == 0
        values = [dispersive(cached, cutoff; regulator=ε) for ε in (1e-6, 1e-7, 1e-8, 1e-9)]
        for (ε, value) in zip((1e-6, 1e-7, 1e-8, 1e-9), values)
            @test value == dispersive(cached, cutoff + ε*im)
            @test value ≈ exact(cutoff + ε*im) rtol=2e-5
        end
        @test dispersive(cached, cutoff) == last(values)
        @test imag(last(values)) ≈ ρ_thr(cached, cutoff) rtol=2e-5
        @test abs(imag(last(values)) - ρ_thr(cached, cutoff)) <
            abs(imag(first(values)) - ρ_thr(cached, cutoff)) / 100
        # Further regulator reduction should be stable, not presumed monotonic
        # once quadrature roundoff competes with the finite-regulator error.
        @test dispersive(cached, cutoff; regulator=1e-10) ≈ last(values) rtol=2e-6
        # Tighten quadrature separately from changing the interpolation grid.
        z = cutoff + 0.03im
        tight = dispersive(cached, z; rtol=1e-10, atol=1e-12)
        @test tight ≈ dispersive(cached, z) rtol=2e-7
        coarse = interpolated(channel, cutoff; mstep=0.002)
        @test abs(tight - exact(z)) < abs(dispersive(coarse, z) - exact(z))
        for ε in (0.0, -1e-9, NaN, Inf)
            @test_throws ArgumentError dispersive(cached, cutoff; regulator=ε)
        end
    end
    @test xDDPhaseSpace.iϵ == 1e-6im
end
