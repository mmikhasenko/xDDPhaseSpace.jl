# At the outer pole the q Jacobian cancels the change of residue from σ
# to q. Only the inner integral and the residue in σ remain.
function _cycle(t, m, rtol)
    q = sqrt(t.p)
    a, b = _bounds(t, m^2, q)
    if !isnothing(t.upper)
        # This local chart ends at the next projected logarithmic cut.
        z = (t.upper-a)/(b-a)
        if _hits_pole(z)
            throw(DomainError(m, "residue contour meets another pole"))
        end
    end
    2π*im*_phase_space_factor(m^2)*pole_residue(t.outer)*_inner_integral(t, m^2, q, 0.0, rtol)
end

# The hook cuts downward, while the residue bounds use the principal root.
# Their signs differ only in the lower-left quadrant relative to the branch.
function _difference(t, m, rtol)
    z = m - t.threshold
    iszero(z) && return zero(complex(m))
    orientation = real(z) < 0 && imag(z) < 0 ? -1 : 1
    orientation * _cycle(t, complex(m), rtol)
end

"""
    discontinuity(d, m[, pair]; rtol=2e-7)

Add this to `ρ_thr(d, m)` to reach the adjacent sheet. The mass in GeV
must satisfy `imag(m) ≤ 0`. For distinct thresholds select `:R12` or
`:R13`. Coincident thresholds contribute together.

The difference is defined off the cut too. On the right rim it equals
the left rim value minus the right rim value.
"""
function discontinuity(d::Union{πDD,γDD}, m::Number, pair::Union{Nothing,Symbol}=nothing;
                       rtol = _CONTOUR_RTOL)
    _check_half_plane(m)
    _check_rtol(rtol)
    real(m) > sum(d.ms) || throw(DomainError(m, "expected a mass above threshold"))
    pairs = _pairs(d)
    if !isnothing(pair)
        index = pair === :R12 ? 1 : pair === :R13 ? 2 :
            throw(ArgumentError("choose :R12 or :R13"))
        isnothing(pairs[index].threshold) && throw(ArgumentError("inactive pair $pair"))
    end
    active = filter(p -> !isnothing(p.threshold), pairs)
    isempty(active) && throw(ArgumentError("no active resonance"))
    if length(active) == 2 && active[1].threshold != active[2].threshold
        isnothing(pair) && throw(ArgumentError("choose :R12 or :R13 for distinct thresholds"))
        return _difference(_topology(pairs[index]), m, rtol)
    end
    sum(_difference(_topology(p), m, rtol) for p in active)
end
