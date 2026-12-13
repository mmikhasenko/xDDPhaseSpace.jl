"""
    interpolated{T<:AbstractxDD,F1<:Real,F2<:Real,V}

Wrapper around an `AbstractxDD` channel that tabulates `ρ_thr` from the
three-body threshold up to a chosen absolute-mass `cutoff` and uses linear interpolation in
that region.

Above the cutoff, the threshold density is continued with the two-body proxy
`ρ_tb`, rescaled so that the interpolated and asymptotic descriptions match at
`cutoff`.
"""
struct interpolated{T<:AbstractxDD,F1<:Real,F2<:Real,V}
    channel::T
    cutoff::F1
    cutoffratio::F2
    itr::V
end

"""
    interpolated(d::AbstractxDD, cutoff::Real; mstep=0.01e-3)

Construct an interpolated representation of the threshold phase-space density
for channel `d`.

The function samples `ρ_thr(d, m)` at spacing `mstep` from the threshold
`sum(masses(d))` and appends `cutoff` as the final knot (the last interval may
be shorter). The threshold sample is exactly zero. It builds a linear interpolant and
stores a matching factor

```julia
real(ρ_thr(d, cutoff)) / ρ_tb(d, cutoff)
```

so that for `m >= cutoff` the interpolated channel follows `ρ_tb(d, m)` with a
continuous normalization.

# Arguments
- `d`: underlying decay channel.
- `cutoff`: upper end of the interpolation window in GeV.

# Keywords
- `mstep`: spacing of the interpolation grid in GeV.
"""
function interpolated(d::AbstractxDD, cutoff::Real; mstep=0.01e-3)
    mth = sum(masses(d))
    isfinite(mstep) && mstep > 0 && mth + mstep > mth ||
        throw(ArgumentError("mstep must be positive, finite, and resolvable at the threshold (GeV)"))
    isfinite(cutoff) && cutoff > mth ||
        throw(ArgumentError("cutoff must be finite and exceed the channel threshold (GeV)"))
    proxy = ρ_tb(d, cutoff)
    isfinite(proxy) && proxy > 0 ||
        throw(ArgumentError("two-body matching density must be positive and finite at cutoff"))
    mv = collect(mth:mstep:cutoff)
    last(mv) == cutoff || push!(mv, cutoff)
    # Avoid evaluating the degenerate Dalitz map at the physical threshold.
    calv = [0.0; ρ_thr.(Ref(d), mv[2:end])]
    all(isfinite, calv) || throw(ArgumentError("interpolation samples must be finite"))
    cutoffratio = real(last(calv)) / proxy
    isfinite(cutoffratio) && cutoffratio >= 0 ||
        throw(ArgumentError("matching normalization must be finite and nonnegative"))
    itr = interpolate((mv,), calv, Gridded(Linear()))
    return interpolated(d, cutoff, cutoffratio, itr)
end

"""
    ρ_thr(d::interpolated, m::Real)

Evaluate the threshold phase-space density for an interpolated channel.

- For `m <= sum(masses(d.channel))`, the result is `0.0`.
- For threshold `< m < d.cutoff`, the value is taken from the stored linear
  interpolant.
- For `m >= d.cutoff`, the function returns `ρ_tb(d.channel, m) *
  d.cutoffratio`, which preserves the normalization at the cutoff.
"""
function ρ_thr(d::interpolated, m::Real)
    mth = masses(d.channel) |> sum
    m <= mth && return 0.0
    m < d.cutoff ?
    d.itr(m) :
    ρ_tb(d.channel, m) * d.cutoffratio
end
# Complex inputs bypass the table even when the imaginary part is zero.
ρ_thr(d::interpolated, m::Complex; kwargs...) = ρ_thr(d.channel, m; kwargs...)
masses(d::interpolated) = masses(d.channel)
branch_points(d::interpolated) = branch_points(d.channel)
discontinuity(d::interpolated, m::Number; kwargs...) =
    discontinuity(d.channel, m; kwargs...)
discontinuity(d::interpolated, m::Number, threshold::Number; kwargs...) =
    discontinuity(d.channel, m, threshold; kwargs...)


"""
    dispersive(d::interpolated, m::Real; regulator=1e-9, rtol=√eps(), atol=0)
    dispersive(d::interpolated, m::Complex; rtol=√eps(), atol=0)

Once-subtracted dispersion integral in `s = m²`, subtracted at `s = 0`.
All masses are absolute GeV. The threshold comes from the channel masses.

Real masses are evaluated at `m + regulator*im`, with a positive finite
regulator in GeV. A smaller regulator reduces boundary-value bias but makes
the kernel harder to integrate. Check convergence for the channel's mass and
width scales. This setting is independent of the global `iϵ`.

Complex masses are used unchanged. `rtol` and `atol` control QuadGK's error
estimate for the whole complex integral; `atol` applies before multiplication
by `s/π`. They do not include interpolation error or finite-regulator bias.
A finite regulator approximates the upper-rim boundary, so `imag(dispersive(d,m))`
approaches (but need not equal exactly) `ρ_thr(d,m)` as it is reduced.
"""
function dispersive(d::interpolated, m; rtol=sqrt(eps(Float64)), atol=0)
    s = m^2
    mth = sum(masses(d.channel))
    function integrand(s′)
        m′ = sqrt(s′)
        ρ_thr(d, m′) / s′ / (s′ - s)
    end
    return s / π * quadgk(integrand, mth^2, Inf; rtol, atol)[1]
end

function dispersive(d::interpolated, m::Real; regulator::Real=1e-9,
        rtol=sqrt(eps(Float64)), atol=0)
    isfinite(regulator) && regulator > 0 ||
        throw(ArgumentError("dispersion regulator must be positive and finite (GeV)"))
    return dispersive(d, m + regulator * im; rtol, atol)
end
