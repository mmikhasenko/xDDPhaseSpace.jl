const _CONTOUR_RTOL = 2e-7
const _QUAD_ATOL = 1e-13
const _QUAD_MAXEVALS = 100_000
const _PHASE_SLICES = 32
const _PHASE_MAX_DEPTH = 48
const _MAX_RAY_STEP = 0.35
const _SMOOTH_RADIUS = 1e-8
const _SMOOTH_STEP = 1e-7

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

function _topology(pair)
    for z in (pair.p, pair.other)
        isnothing(z) ||
            (isfinite(z) && imag(z) < 0) ||
            throw(ArgumentError("expected a simple lower half-plane pole"))
    end
    # The inner factor is Jᴵ, so reflect both pole and residue.
    upper = isnothing(pair.other) ? nothing : conj(pair.other)
    residue = isnothing(upper) ? 0.0 : conj(pole_residue(pair.inner))
    return (; pair..., upper, residue)
end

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

function _checked_integral(f, a, b, rtol; atol = _QUAD_ATOL)
    value, err = quadgk(f, a, b; rtol = rtol, atol = atol, maxevals = _QUAD_MAXEVALS)
    isfinite(value) && err <= max(atol, rtol*abs(value)) ||
        error("contour quadrature failed to converge (estimated error $err)")
    value
end

# Bound the change in each endpoint ray relative to its distance from the pole.
function _needs_refinement(left, mid, right)
    step = max(abs(left-mid), abs(right-mid))
    step > _MAX_RAY_STEP * min(abs(left), abs(mid), abs(right))
end

# The lifted angle is tabulated before quadrature, whose samples can arrive in
# any order. Resolve both endpoints separately to avoid cancelling rotations.
function _phase_table(t, s, a, b)
    p = t.upper
    function rays(x)
        l, h = _bounds(t, s, a+x*(b-a))
        min(abs(l-p), abs(h-p)) > _ENDPOINT_ULPS * eps(abs(p)) || throw(DomainError(x, "inner endpoint at a pole"))
        (l-p, h-p)
    end
    xs = Float64[0]
    z = rays(0)
    phases = Float64[angle(z[2]/z[1])]
    function advance(x, y, left, right, depth)
        mid = (x+y)/2
        center = rays(mid)
        if any(i -> _needs_refinement(left[i], center[i], right[i]), 1:2)
            depth < _PHASE_MAX_DEPTH || throw(DomainError(mid, "unresolved endpoint near pole"))
            advance(x, mid, left, center, depth+1)
            advance(mid, y, center, right, depth+1)
        else
            push!(xs, y)
            push!(phases, last(phases)+angle(right[2]/left[2])-angle(right[1]/left[1]))
        end
    end
    for i = 1:_PHASE_SLICES
        w = rays(i/_PHASE_SLICES)
        advance((i-1)/_PHASE_SLICES, i/_PHASE_SLICES, z, w, 0)
        z = w
    end
    xs, phases
end

# Pick the logarithm closest to the phase carried along the outer path.
function _continuous_log(z, phase)
    θ = angle(z)
    turns = round(Int, (phase-θ)/(2π))
    log(abs(z)) + im*(θ + 2π*turns)
end

# Subtract the inner pole before quadrature, then restore its logarithm on
# the transported branch. An extra turn contributes exactly 2πi times res.
function _inner(t, s, q, phase, rtol)
    u = q^2
    a, b = _bounds(t, s, q)
    a == b && return zero(complex(s))
    outer = Jᴵ(u, t.outer)
    f(v) = _kernel(t, s, u, v, outer, Jᴵ(v, t.inner))
    p = t.upper
    isnothing(p) && return _checked_integral(f, a, b, rtol)
    r = _kernel(t, s, u, p, 0, t.residue)
    logarithm = _continuous_log((b-p)/(a-p), phase)
    # Use symmetric samples near p to avoid subtracting two large pole terms.
    regular(v) = f(v) - r/(v-p)
    function smooth(v)
        abs(v-p) > _SMOOTH_RADIUS*abs(p) && return regular(v)
        h = _SMOOTH_STEP*abs(p)
        (regular(v+h)+regular(v-h))/2
    end
    if _has_cut(t.inner)
        threshold = (t.d.ms[1]+t.d.ms[t.k])^2
        # The right half of the threshold-root plane stays on the chosen
        # analytic branch. Its image avoids the backward cut in v.
        l, h = sqrt(a-threshold), sqrt(b-threshold)
        return _checked_integral(w -> 2w*smooth(threshold+w^2), l, h, rtol) + r*logarithm
    end
    _checked_integral(smooth, a, b, rtol) + r*logarithm
end

_norm(s) = inv(2π*s*(8π)^2)

function _integrate_hook(t, m, corners, rtol)
    s = m^2
    total = zero(s)
    phase = 0.0
    for (a, b) in zip(corners, corners[2:end])
        a == b && continue
        if !isnothing(t.p)
            y = (sqrt(t.p)-a)/(b-a)
            _hits_pole(y) &&
                throw(DomainError(m, "outer path hits the pole"))
        end
        xs, angles = isnothing(t.upper) ? ([0.0], [0.0]) : _phase_table(t, s, a, b)
        angles .+= 2π*round((phase-first(angles))/(2π))
        phase = last(angles)
        function integrand(x)
            q = a+x*(b-a)
            θ = angles[searchsortedlast(xs, x)]
            2q*(b-a)*Jᴵᴵ(q^2, t.outer)*_inner(t, s, q, θ, rtol/5)
        end
        total += _checked_integral(integrand, 0.0, 1.0, rtol)
    end
    abs(phase) < π || throw(DomainError(m, "inner contour fails to close at the outer endpoint"))
    _norm(s)*total
end

function _hook(t, m, rtol)
    points = _hook_points(t, m)
    _integrate_hook(t, m, points, rtol)
end

function _density(d, m, rtol)
    real(m) > sum(d.ms) || throw(DomainError(m, "start above the three-body threshold"))
    sum(_hook(_topology(pair), m, rtol) for pair in _pairs(d))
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
    _density(d, m, rtol)
end
