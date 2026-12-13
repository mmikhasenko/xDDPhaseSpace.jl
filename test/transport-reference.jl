# Test-only cross-check for the explicit sheet choices in the two-turn example.
# Lift the endpoint root along the s path without using the known crossing angles.
# Rotate the principal cut to the downward ray independently of _difference.
reference_root(m, b) = cispi(0.25) * sqrt(-im * (m-b))

function _transport(t, masses, rtol)
    isnothing(t.p) && return [PS._hook(t, m, rtol) for m in masses]
    b = t.d.ms[t.k]+sqrt(t.p)
    mprev = first(masses)
    root = reference_root(mprev, b)
    values = similar(masses, ComplexF64)
    for (i, m) in enumerate(masses)
        # Lift the endpoint factor along the supplied s segment. The second
        # factor m+b stays in the right half-plane in this chart.
        ds = (m-b)*(m+b)
        prev = (mprev-b)*(mprev+b)
        abs(m-b) > 8eps(abs(b)) || throw(DomainError(m, "path hits a branch point"))
        Δ = angle(ds/prev)
        abs(Δ) < π-1e-9 || throw(DomainError(m, "path crosses a branch point"))
        root *= sqrt(abs((m-b)/(mprev-b))) * cis((Δ-angle((m+b)/(mprev+b)))/2)
        values[i] = PS._hook(t, m, rtol)
        chart = reference_root(m, b)
        if real(root/chart) < 0
            # The difference between the two outer contours is a pole cycle.
            values[i] += PS._difference(t, m, rtol)
        end
        mprev = m
    end
    values
end

function transport_reference(d::Union{πDD,γDD}, s_path; rtol = 2e-7)
    PS._check_rtol(rtol)
    isempty(s_path) && throw(ArgumentError("empty continuation path"))
    if any(z -> imag(z)>0, s_path)
        all(z -> imag(z)>=0, s_path) || throw(ArgumentError("use one half-plane per path"))
        return conj.(transport_reference(d, conj.(s_path); rtol = rtol))
    end
    masses = sqrt.(complex.(collect(s_path)))
    all(m -> isfinite(m) && real(m)>sum(d.ms), masses) ||
        throw(DomainError(s_path, "expected masses above the three-body threshold"))
    sum(_transport(PS._topology(pair), masses, rtol) for pair in PS._pairs(d))
end
