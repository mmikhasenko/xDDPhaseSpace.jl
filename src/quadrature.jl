const _QUAD_ATOL = 1e-13
const _QUAD_MAXEVALS = 100_000
# The regular part after pole subtraction usually needs only seven nodes.
const _INNER_ORDER = 3
const _ENDPOINT_ULPS = 64
const _PHASE_SLICES = 32
const _PHASE_MAX_DEPTH = 48
const _MAX_RAY_STEP = 0.35
const _SMOOTH_RADIUS = 1e-8
const _SMOOTH_STEP = 1e-7

# Reject nonfinite results and quadratures that exhaust their error budget.
function _checked_integral(f, a, b, rtol; atol = _QUAD_ATOL, order = 7)
    value, err = quadgk(f, a, b; rtol, atol, order, maxevals = _QUAD_MAXEVALS)
    isfinite(value) && err <= max(atol, rtol * abs(value)) ||
        error("contour quadrature failed to converge (estimated error $err)")
    value
end

# Choose the branch of log(z) whose imaginary part is closest to phase.
function _continuous_log(z, phase)
    θ = angle(z)
    turns = round(Int, (phase - θ) / (2π))
    log(abs(z)) + im * (θ + 2π * turns)
end

# Track arg((b(x)-p)/(a(x)-p)) on [0,1] before quadrature visits x out of order.
# The returned phase is a branch reference. _continuous_log uses the exact ratio.
function _track_phase(bounds, p; initial_phase = 0.0)
    # Follow the two endpoint rays separately so their rotations cannot cancel.
    function rays(x)
        a, b = bounds(x)
        min(abs(a-p), abs(b-p)) > _ENDPOINT_ULPS * eps(float(abs(p))) ||
            throw(DomainError(x, "endpoint at a pole"))
        (a-p, b-p)
    end
    xs = [0.0]
    z = rays(0.0)
    phases = [imag(_continuous_log(z[2]/z[1], initial_phase))]

    # Subdivide until each ray moves only a fraction of its distance to the pole.
    function advance(x, y, left, right, depth)
        mid = (x+y)/2
        center = rays(mid)
        refine = any(1:2) do i
            a, b, c = left[i], center[i], right[i]
            max(abs(a-b), abs(c-b)) > _MAX_RAY_STEP * min(abs(a), abs(b), abs(c))
        end
        if refine
            depth < _PHASE_MAX_DEPTH || throw(DomainError(mid, "unresolved endpoint near pole"))
            advance(x, mid, left, center, depth+1)
            advance(mid, y, center, right, depth+1)
        else
            push!(xs, y)
            push!(phases, last(phases) + angle(right[2]/left[2]) - angle(right[1]/left[1]))
        end
    end
    for i in 1:_PHASE_SLICES
        w = rays(i/_PHASE_SLICES)
        advance((i-1)/_PHASE_SLICES, i/_PHASE_SLICES, z, w, 0)
        z = w
    end
    x -> phases[searchsortedlast(xs, x)]
end

# ∫ f(z) dz = ∫ [f(z) - R/(z-p)] dz + R log((b-p)/(a-p)) on the tracked branch.
function _integrate_pole(f, a, b, p, residue, phase; rtol, branch_point = nothing)
    logarithm = _continuous_log((b-p)/(a-p), phase)
    scale = iszero(p) ? abs(b-a) : abs(p)
    regular(z) = f(z) - residue/(z-p)
    # Average symmetric samples near p to avoid catastrophic cancellation.
    function smooth(z)
        abs(z-p) > _SMOOTH_RADIUS * scale && return regular(z)
        h = _SMOOTH_STEP * scale
        (regular(z+h) + regular(z-h))/2
    end
    integral = if isnothing(branch_point)
        _checked_integral(smooth, a, b, rtol; order = _INNER_ORDER)
    else
        # A straight segment in w = √(z-c) avoids the leftward cut from c.
        c = branch_point
        _checked_integral(w -> 2w*smooth(c+w^2), sqrt(a-c), sqrt(b-c), rtol; order = _INNER_ORDER)
    end
    integral + residue * logarithm
end
