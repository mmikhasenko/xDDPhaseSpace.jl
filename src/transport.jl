# At the outer pole the q Jacobian cancels the change of residue from σ
# to q. Only the inner integral and the residue in σ remain.
function _cycle(t, m, rtol)
    q = sqrt(t.p)
    a, b = _bounds(t, m^2, q)
    if !isnothing(t.upper)
        # This local chart ends at the next projected logarithmic cut.
        z = (t.upper-a)/(b-a)
        if 0 <= real(z) <= 1 && abs(imag(z)) < 1e-10
            throw(DomainError(m, "residue contour meets another pole"))
        end
    end
    2π*im*_norm(m^2)*pole_residue(t.outer)*_inner(t, m^2, q, 0.0, rtol)
end

# The hook uses a downward cut. The endpoint formula in _bounds uses the
# principal sqrt(m-b). Compare the transported root with both conventions.
function _hookroot(m, b)
    z = m-b
    real(z) < 0 && imag(z) < 0 ? -sqrt(z) : sqrt(z)
end

# The pole cycle changes orientation when the hook root and the principal
# root used for the residue endpoints are on opposite branches.
function _difference(t, m, rtol)
    b = t.threshold
    m == b && return zero(complex(m))
    orientation = real(_hookroot(m, b) / sqrt(complex(m-b))) < 0 ? -1 : 1
    orientation * _cycle(t, complex(m), rtol)
end

"""
    discontinuity(d, m[, threshold]; rtol=2e-7)

Add this to `ρ_thr(d, m)` to reach the adjacent sheet around the isolated
branch point `threshold`. Both `m` and `threshold` are masses in GeV. Supply a value from
`branch_points(d)` when the lower thresholds are distinct. Coincident thresholds
contribute together. Upper-half-plane masses use the reflected threshold.

The difference is defined off the cut too. On the right rim it equals
the left rim value minus the right rim value.
"""
function discontinuity(d::Union{πDD,γDD}, m::Number, threshold::Number; rtol = 2e-7)
    _check_rtol(rtol)
    imag(m) > 0 && return conj(discontinuity(d, conj(m), threshold; rtol = rtol))
    real(m) > sum(d.ms) || throw(DomainError(m, "expected a mass above threshold"))
    selected = filter(pair -> pair.threshold == threshold, _pairs(d))
    isempty(selected) && throw(ArgumentError("choose a lower threshold from branch_points(d)"))
    sum(_difference(_topology(pair), m, rtol) for pair in selected)
end

function discontinuity(d::Union{πDD,γDD}, m::Number; rtol = 2e-7)
    points = unique(filter(!isnothing, branch_points(d)))
    length(points) == 1 ||
        throw(ArgumentError("specify one of the active thresholds from branch_points(d)"))
    discontinuity(d, m, only(points); rtol = rtol)
end
