# Independent Cauchy integral of the full matrix element. Hold the inner
# bounds at the pole while circling it in the outer squared mass. Analytic
# terms integrate to zero. No split kernel, residue method or hook is used.
function matrix_cycle(d, m, pair12)
    s = m^2
    p = pole_position(pair12 ? d.R12 : d.R13)
    bounds = pair12 ? PS.σ2of3_pm : PS.σ3of2_pm
    a, b = bounds(p, d.ms^2, s)
    function circle(v)
        sum(0:23) do j
            δ = abs(imag(p))/4 * cispi(j/12)
            x, y = pair12 ? (p+δ, v) : (v, p+δ)
            2π*im*δ/24 * PS.decay_matrix_element_squared(d, s, x, y)
        end
    end
    first(quadgk(circle, a, b; rtol=1e-9)) / (2π*s*(8π)^2)
end

function check_branches(ch)
    expected = (sqrt(pole_position(ch.R12))+ch.ms.m3, sqrt(pole_position(ch.R13))+ch.ms.m2)
    @test branch_points(ch) == expected
    for (i, b) in enumerate(expected)
        z = b-1e-5im
        Δ = discontinuity(ch, z, b)
        @test Δ ≈ matrix_cycle(ch, z, i == 1) rtol=1e-7
        @test ρ_thr(ch, z-1e-10)-ρ_thr(ch, z+1e-10) ≈ Δ rtol=1e-4
        @test discontinuity(ch, b, b) == 0
        loop = [b^2 + 7e-5*cispi((j+0.25)/4) for j in 0:16]
        values = transport_reference(ch, loop)
        @test values[9]-values[1] ≈ discontinuity(ch, sqrt(first(loop)), b) rtol=1e-7
        @test last(values) ≈ first(values) rtol=1e-8
    end
end
