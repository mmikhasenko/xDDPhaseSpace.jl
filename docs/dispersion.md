# Dispersion integral

`dispersive(channel, m)` reconstructs the dispersive function from the channel's
interpolated spectral density. It evaluates a once-subtracted integral,

```math
D(m) = \frac{s}{\pi}\int_{m_{\mathrm{th}}^2}^{\infty}
\frac{\rho(\sqrt{t})}{t(t-s)}\,dt, \qquad s=m^2,
```

where `m_th` is the sum of the channel masses. The subtraction is at `s = 0`.
Mass arguments and the real-axis regulator are in GeV.

## Real-axis prescription

For real masses the integration kernel has a pole on the integration contour
above threshold. Evaluating at `m + regulator*im` approaches the upper rim,
where `imag(D(m+i0)) = ρ(m)` at positive masses above threshold.
Complex mass arguments are evaluated directly, without an additional shift.

`regulator=1e-9` GeV is a small positive mass displacement (1 eV), chosen to
limit boundary-value bias while keeping the numerical integral resolvable.
A larger regulator smooths narrow features; a smaller one makes the kernel
harder to integrate and can amplify numerical error. This is a practical
default, not a universal scale: check convergence for the channel's masses,
widths, and interpolation spacing. The regulator must be positive and finite.

## Quadrature accuracy

`rtol=sqrt(eps(Float64)) ≈ 1.49e-8` and `atol=0` control adaptive quadrature.
These are the usual Float64 QuadGK defaults. For the unscaled integral `I`,
the target for the estimated integration error is

```math
E \leq \max(\mathrm{atol},\;\mathrm{rtol}\,|I|).
```

The relative tolerance balances useful Float64 accuracy against computation
cost. With `atol=0`, there is no fixed absolute error floor, so rescaling the
spectral density does not change the relative accuracy target. For a nearly
zero integral or strong cancellations, set a positive `atol` appropriate to
the density's normalization. The absolute tolerance applies before the
multiplication by `s/π`.

Quadrature tolerances control the error estimate for the whole complex
integral, not the relative accuracy of its real and imaginary parts separately.
They do not include interpolation error or finite-regulator bias. Check these
independently: refine `mstep`, tighten quadrature tolerances, and decrease the
regulator while monitoring stability and `imag(D) ≈ ρ`.
