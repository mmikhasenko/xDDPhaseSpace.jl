@testset "Simple pole and continuous logarithm" begin
    # The upper endpoint circles the origin once. Query the branch out of order.
    bounds(x) = (1.0, cispi(2x))
    phase = xDDPhaseSpace._track_phase(bounds, 0.0; initial_phase = 2π)
    for x in (1.0, 0.37, 0.0, 0.83)
        @test xDDPhaseSpace._continuous_log(cispi(2x), phase(x)) ≈ 2π*im*(1+x)
    end

    # The midpoint is exactly the pole. The two bypasses differ by 2πi R.
    f(z) = 1 + z^2 + 3/z
    for θ in (-π, π)
        value = xDDPhaseSpace._integrate_pole(f, -1.0, 1.0, 0.0, 3.0, θ; rtol=1e-8)
        @test value ≈ 8/3 + 3im*θ
    end
end
