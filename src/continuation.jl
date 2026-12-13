# Work in the lower half-plane. The upper chart is its Schwarz reflection.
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
for an absent resonance. Pass an active entry to `discontinuity`.
"""
branch_points(d::Union{πDD,γDD}) = map(pair -> pair.threshold, _pairs(d))

function _topology(pair)
    p, h = pair.p, pair.other
    for z in (p, h)
        isnothing(z) ||
            (isfinite(z) && imag(z) < 0) ||
            throw(ArgumentError("expected a simple lower half-plane pole"))
    end
    upper = isnothing(h) ? nothing : conj(h)
    residue = isnothing(h) ? 0.0 : conj(pole_residue(pair.inner))
    return (; pair..., upper, residue)
end

_bounds(t, s, q) = t.k == 3 ? σ2of3_pm(q^2, t.d.ms^2, s) : σ3of2_pm(q^2, t.d.ms^2, s)

# Pass only the factors used by this topology. In particular, never evaluate
# the singular outer Jᴵᴵ when computing its residue.
function _kernel(t, s, u, v, upper_outer, upper_inner)
    d, k = t.d, t.k
    x, y = k == 3 ? (u, v) : (v, u)
    kin = (; s, s12 = x, s13 = y, msq = d.ms^2)
    a, b = (upper_outer, 1), (upper_inner, 0)
    if d isa πDD
        return k == 3 ? πDD_𝔐²_nonana3(kin, a, b) : πDD_𝔐²_nonana2(kin, b, a)
    end
    k == 3 ? γDD_𝔐²_nonana3(kin, a, b, d.μ12, d.μ13) : γDD_𝔐²_nonana2(kin, b, a, d.μ12, d.μ13)
end

function _checked_integral(f, a, b, rtol; atol = 1e-13)
    value, err = quadgk(f, a, b; rtol = rtol, atol = atol, maxevals = 100000)
    isfinite(value) && err <= max(atol, rtol*abs(value)) ||
        error("contour quadrature failed to converge (estimated error $err)")
    value
end

# The lifted angle is tabulated before quadrature, whose samples can arrive in
# any order. Resolve both endpoints separately to avoid cancelling rotations.
function _phase_table(t, s, a, b)
    p = t.upper
    function rays(x)
        l, h = _bounds(t, s, a+x*(b-a))
        min(abs(l-p), abs(h-p)) > 64eps(abs(p)) || throw(DomainError(x, "inner endpoint at a pole"))
        (l-p, h-p)
    end
    xs = Float64[0]
    z = rays(0)
    phases = Float64[angle(z[2]/z[1])]
    function advance(x, y, left, right, depth)
        mid = (x+y)/2
        center = rays(mid)
        if any(
            i ->
                max(abs(left[i]-center[i]), abs(right[i]-center[i])) >
                0.35min(abs(left[i]), abs(center[i]), abs(right[i])),
            1:2,
        )
            depth < 48 || throw(DomainError(mid, "unresolved endpoint near pole"))
            advance(x, mid, left, center, depth+1)
            advance(mid, y, center, right, depth+1)
        else
            push!(xs, y)
            push!(phases, last(phases)+angle(right[2]/left[2])-angle(right[1]/left[1]))
        end
    end
    for i = 1:32
        w = rays(i/32)
        advance((i-1)/32, i/32, z, w, 0)
        z = w
    end
    xs, phases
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
    z = (b-p)/(a-p)
    θ = angle(z)
    turns = round(Int, (phase-θ)/(2π))
    logarithm = log(abs(z)) + im*(θ + 2π*turns)
    # A divided difference avoids evaluating either singular summand at p.
    regular(v) = f(v) - r/(v-p)
    function smooth(v)
        abs(v-p) > 1e-8*abs(p) && return regular(v)
        h = 1e-7*abs(p)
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
            0 <= real(y) <= 1 &&
                abs(imag(y)) < 1e-12 &&
                throw(DomainError(m, "outer path hits the pole; choose a different corner"))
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

# A running width has a threshold touch at the lower inner boundary.
# Set the inner pair to its threshold to obtain the corresponding outer q.
_has_cut(::Union{BW,BW_norm,ZeroBW,NamedTuple{(:m, :Γ)}}) = false
_has_cut(r) = true
function _touch(t, s)
    a, b, c = t.d.ms[1], t.d.ms[5-t.k], t.d.ms[t.k]
    sqrt(a^2 + b^2 + a/(a+c)*(s-(a+c)^2-b^2))
end

# Invert the Dalitz boundary at the inner upper pole. The two solutions
# are logarithmic branch points in the outer pair mass q.
function _projected(t, m)
    bounds = t.k == 3 ? σ3of2_pm : σ2of3_pm
    sqrt.(bounds(t.upper, t.d.ms^2, m^2))
end

# Keep each projected endpoint on its physical side of the outgoing hook.
# Only handle isolated crossings within a leg. Confine the deformation to
# a strip that excludes the outer pole and the other projected endpoint.
function _avoid_endpoints!(points, t, m)
    isnothing(t.upper) && return
    initial, current = _projected(t, real(m)), _projected(t, m)
    for i in (length(points)-2):-1:1
        a, b = points[i], points[i+1]
        a == b && continue
        offsets = map(q -> (q-a)/(b-a), current)
        # Insert from right to left so both detours retain contour order.
        for j in (real(offsets[1]) > real(offsets[2]) ? (1, 2) : (2, 1))
            side = sign(imag(initial[j]))
            z = offsets[j]
            x = real(z)
            0 < x < 1 && side*imag(z) <= 0 || continue
            gap = min(x, 1-x, abs(x-real(offsets[3-j])))
            if !isnothing(t.p)
                gap = min(gap, abs(x-real((sqrt(t.p)-a)/(b-a))))
            end
            side != 0 && gap > 64eps() || throw(DomainError(m, "unresolved projected endpoint"))
            h = min(gap/3, abs(imag(t.upper))/(2abs(sqrt(t.upper))*abs(b-a)))
            detour = (x-h, z-im*side*h, x+h)
            splice!(points, i+1:i, [a+u*(b-a) for u in detour])
        end
    end
end

function _hook(t, m, rtol; corner = nothing)
    ms = t.d.ms
    start = complex(ms[1]+ms[5-t.k])
    stop = m-ms[t.k]
    turn = isnothing(corner) ? real(stop) : corner
    if isnothing(corner) && !isnothing(t.p)
        pole = sqrt(t.p)
        # Keep a finite separation on the selected side of the downward ray.
        δ = real(m-(ms[t.k]+pole))
        gap = min(-imag(pole)/4, (real(stop)-real(start))/8)
        if abs(δ) < gap && imag(stop) < imag(pole)
            turn = real(pole) + (δ < 0 ? -gap : gap)
        end
    end
    points = [start, complex(turn), stop]
    if _has_cut(t.inner) && ms[1] > 0
        touch = _touch(t, m^2)
        real(start) < real(touch) < real(stop) ||
            throw(DomainError(m, "threshold touch outside the local continuation region"))
        insert!(points, 2, touch)
    end
    isnothing(corner) && _avoid_endpoints!(points, t, m)
    _integrate_hook(t, m, points, rtol)
end

function _density(d, m, rtol)
    real(m) > sum(d.ms) || throw(DomainError(m, "start above the three-body threshold"))
    sum(_hook(_topology(pair), m, rtol) for pair in _pairs(d))
end

_check_rtol(rtol) = isfinite(rtol) && rtol > 0 ||
    throw(ArgumentError("rtol must be finite and positive"))

function ρ_thr(d::Union{πDD,γDD}, m::Complex; rtol = isreal(m) ? Cuba.RTOL : 2e-7)
    _check_rtol(rtol)
    isreal(m) && return complex(ρ_thr(d, real(m); rtol))
    imag(m) > 0 ? conj(_density(d, conj(m), rtol)) : _density(d, m, rtol)
end
