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

"""
    cut_discontinuity(d, m; rtol=2e-7)

Right minus left rim at complex mass m on a vertical isobar-spectator cut.
The lower ray points down, the reflected upper ray up. Coincident channels
contribute together. Use the negative for the opposite local sheet.
"""
function cut_discontinuity(d::Union{πDD,γDD}, m::Complex; rtol = 2e-7)
    _check_rtol(rtol)
    imag(m) > 0 && return conj(cut_discontinuity(d, conj(m); rtol = rtol))
    jump = zero(m)
    found = false
    for (k, b) in zip((3, 2), branch_points(d))
        isnothing(b) && continue
        if abs(real(m-b)) <= 8eps(real(b)) && imag(m-b) < 0
            jump -= _cycle(_topology(d, k), m, rtol)
            found = true
        end
    end
    found || throw(DomainError(m, "expected a mass on a complex threshold cut"))
    jump
end

# The hook uses a downward cut. The endpoint formula in _bounds uses the
# principal sqrt(m-b). Compare the transported root with both conventions.
function _hookroot(m, b)
    z = m-b
    real(z) < 0 && imag(z) < 0 ? -sqrt(z) : sqrt(z)
end

# The pole cycle changes orientation when the hook root and the principal
# root used for the residue endpoints are on opposite branches.
function _difference(t, m, b, rtol)
    m == b && return zero(complex(m))
    orientation = real(_hookroot(m, b) / sqrt(complex(m-b))) < 0 ? -1 : 1
    orientation * _cycle(t, complex(m), rtol)
end

"""
    discontinuity(d, m[, b]; rtol=2e-7)

Add this to `ρ_thr(d, m)` to reach the adjacent sheet around the isolated
threshold of mass `b`. Both arguments are masses in GeV. Supply a value from
`branch_points(d)` when the lower thresholds are distinct. Coincident poles
contribute together. Upper-half-plane masses use the reflected threshold.

The difference is defined off the cut too. On the right rim it equals
minus the right-minus-left jump returned by `cut_discontinuity`.
"""
function discontinuity(d::Union{πDD,γDD}, m::Number, b::Number; rtol = 2e-7)
    _check_rtol(rtol)
    imag(m) > 0 && return conj(discontinuity(d, conj(m), b; rtol = rtol))
    real(m) > sum(d.ms) || throw(DomainError(m, "expected a mass above threshold"))
    points = branch_points(d)
    b in points || throw(ArgumentError("choose a lower threshold from branch_points(d)"))
    sum(_difference(_topology(d, k), m, b, rtol)
        for (k, point) in zip((3, 2), points) if point == b)
end

function discontinuity(d::Union{πDD,γDD}, m::Number; rtol = 2e-7)
    points = unique(filter(!isnothing, branch_points(d)))
    length(points) == 1 ||
        throw(ArgumentError("specify one of the active thresholds from branch_points(d)"))
    discontinuity(d, m, only(points); rtol = rtol)
end
