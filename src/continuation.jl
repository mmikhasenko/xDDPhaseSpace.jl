const _CONTOUR_RTOL = 2e-7

# The hook prescription is defined only on or below the real axis.
_check_half_plane(m) = imag(m) > 0 &&
    throw(DomainError(m, "upper half-plane not supported; continuation is defined for imag(m) ≤ 0"))

# k is the spectator index. q is the outer pair mass, v the inner invariant.
function _pairs(d)
    p12, p13 = pole_position(d.R12), pole_position(d.R13)
    function pair(k, outer, inner, p, other)
        threshold = isnothing(p) ? nothing : d.ms[k] + sqrt(p)
        (; d, k, outer, inner, p, other, threshold)
    end
    (pair(3, d.R12, d.R13, p12, p13), pair(2, d.R13, d.R12, p13, p12))
end

"""
    branch_points(d)

Lower complex masses in GeV for pairs (12, 13), in that order. Each is
the square root of the pair pole plus its spectator mass, or `nothing`
for an absent resonance. Pass the pair name (:R12 or :R13) to `discontinuity`.
"""
branch_points(d::Union{πDD,γDD}) = map(pair -> pair.threshold, _pairs(d))

# Validate the lower poles and derive the inner partner from the line-shape identity.
function _topology(pair)
    for z in (pair.p, pair.other)
        isnothing(z) ||
            (isfinite(z) && imag(z) < 0) ||
            throw(ArgumentError("expected a simple lower half-plane pole"))
    end
    upper = isnothing(pair.other) ? nothing : conj(pair.other)
    residue = isnothing(upper) ? 0.0 : conj(pole_residue(pair.inner))
    return (; pair..., upper, residue)
end

# Return the limits of the inner invariant at fixed outer mass q.
_bounds(t, s, q) = t.k == 3 ? σ2of3_pm(q^2, t.d.ms^2, s) : σ3of2_pm(q^2, t.d.ms^2, s)

# Pass only the factors used by this topology. In particular, never evaluate
# the singular outer Jᴵᴵ when computing its residue.
function _kernel(t, s, u, v, upper_outer, upper_inner)
    d, k = t.d, t.k
    x, y = k == 3 ? (u, v) : (v, u)
    kin = (; s, s12 = x, s13 = y, msq = d.ms^2)
    # Extract the coefficient of the outer Jᴵᴵ from the real-axis kernel.
    # Each tuple is (Jᴵ, Jᴵᴵ). Only the outer Jᴵᴵ multiplies this row.
    outer, inner = (upper_outer, 1), (upper_inner, 0)
    if d isa πDD
        k == 3 && return πDD_𝔐²_nonana3(kin, outer, inner)
        return πDD_𝔐²_nonana2(kin, inner, outer)
    end
    k == 3 && return γDD_𝔐²_nonana3(kin, outer, inner, d.μ12, d.μ13)
    γDD_𝔐²_nonana2(kin, inner, outer, d.μ12, d.μ13)
end

# Integrate the inner invariant v at fixed q, isolating the pole of Jᴵ.
function _inner_integral(t, s, q, phase, rtol)
    u = q^2
    a, b = _bounds(t, s, q)
    a == b && return zero(complex(s))
    outer = Jᴵ(u, t.outer)
    f(v) = _kernel(t, s, u, v, outer, Jᴵ(v, t.inner))
    p = t.upper
    isnothing(p) && return _checked_integral(f, a, b, rtol)
    residue = _kernel(t, s, u, p, 0, t.residue)
    branch_point = _has_cut(t.inner) ? (t.d.ms[1]+t.d.ms[t.k])^2 : nothing
    _integrate_pole(f, a, b, p, residue, phase; rtol, branch_point)
end

# Common three-body normalization for the density and the residue cycle.
_phase_space_factor(s) = inv(2π*s*(8π)^2)

# Integrate Jᴵᴵ(q²) times the inner integral with du = 2q dq on each leg.
function _outer_integral(t, m, points, rtol)
    s = m^2
    total = zero(s)
    phase = 0.0
    for (a, b) in zip(points, Iterators.drop(points, 1))
        a == b && continue
        if !isnothing(t.p) && _hits_pole((sqrt(t.p)-a)/(b-a))
            throw(DomainError(m, "outer path hits the pole"))
        end
        bounds(x) = _bounds(t, s, a+x*(b-a))
        θ = isnothing(t.upper) ? zero : _track_phase(bounds, t.upper; initial_phase = phase)
        phase = θ(1.0)
        total += _checked_integral(0.0, 1.0, rtol) do x
            q = a+x*(b-a)
            2q*(b-a)*Jᴵᴵ(q^2, t.outer)*_inner_integral(t, s, q, θ(x), rtol/5)
        end
    end
    abs(phase) < π || throw(DomainError(m, "inner contour fails to close at the outer endpoint"))
    _phase_space_factor(s)*total
end

"""
    ρ_thr(d::Union{πDD,γDD}, m::Complex; rtol)

Evaluate the density at mass `m` in GeV. A real-valued argument uses physical
cubature. Below the real axis each lower pole has its own outer contour.
Complex masses require `imag(m) ≤ 0`. Add `discontinuity` for the adjacent sheet.
"""
function ρ_thr(d::Union{πDD,γDD}, m::Complex; rtol = isreal(m) ? Cuba.RTOL : _CONTOUR_RTOL)
    _check_rtol(rtol)
    isreal(m) && return complex(ρ_thr(d, real(m); rtol))
    _check_half_plane(m)
    real(m) > sum(d.ms) || throw(DomainError(m, "start above the three-body threshold"))
    sum(_pairs(d)) do pair
        t = _topology(pair)
        _outer_integral(t, m, _hook_points(t, m), rtol)
    end
end
