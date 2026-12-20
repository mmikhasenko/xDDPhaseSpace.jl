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
        pair = (:R12, :R13)[i]
        Δ = discontinuity(ch, z, pair)
        @test Δ ≈ matrix_cycle(ch, z, i == 1) rtol=1e-7
        @test ρ_thr(ch, z-1e-10)-ρ_thr(ch, z+1e-10) ≈ Δ rtol=1e-4
        @test discontinuity(ch, b, pair) == 0
    end
end
