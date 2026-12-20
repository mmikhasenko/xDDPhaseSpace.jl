# Geometry in q, the square root of the outer pair invariant.
# A running width has a threshold touch at the lower inner boundary.
_has_cut(r) = false
_has_cut(::BW_Swave) = true

const _SEGMENT_POLE_TOL = 1e-10

# Test whether the pole lies on the segment in its unit-interval coordinate.
_hits_pole(z) = 0 <= real(z) <= 1 && abs(imag(z)) < _SEGMENT_POLE_TOL

# Set the inner pair to its threshold to obtain the corresponding outer q.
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
        order = real(offsets[1]) > real(offsets[2]) ? (1, 2) : (2, 1)
        for j in order
            side = sign(imag(initial[j]))
            z = offsets[j]
            x = real(z)
            0 < x < 1 && side*imag(z) <= 0 || continue
            gap = min(x, 1-x, abs(x-real(offsets[3-j])))
            if !isnothing(t.p)
                gap = min(gap, abs(x-real((sqrt(t.p)-a)/(b-a))))
            end
            side != 0 && gap > _ENDPOINT_ULPS * eps() || throw(DomainError(m, "unresolved projected endpoint"))
            h = min(gap/3, abs(imag(t.upper))/(2abs(sqrt(t.upper))*abs(b-a)))
            detour = (x-h, z-im*side*h, x+h)
            splice!(points, i+1:i, [a+u*(b-a) for u in detour])
        end
    end
end

# Route the outer path around the pole and projected inner endpoints.
function _hook_points(t, m)
    ms = t.d.ms
    start = complex(ms[1]+ms[5-t.k])
    stop = m-ms[t.k]
    turn = real(stop)
    if !isnothing(t.p)
        pole = sqrt(t.p)
        # Keep a finite separation on the selected side of the downward ray.
        δ = real(m-t.threshold)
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
    _avoid_endpoints!(points, t, m)
    points
end
