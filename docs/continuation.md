# Continuing the three-body density

For a pion or photon channel, `ρ_thr(d, m)` on the real axis uses the physical
Dalitz integral. At complex mass the package separates the two isobar
contributions. Each uses its own pair mass as the outer variable. Complex
arguments to interpolated channels go directly to the underlying model.

## Follow an isolated threshold

```julia
using xDDPhaseSpace

ms = (m1=0.13957039, m2=1.86483, m3=1.86483)
r = BW(m=2.0102558, Γ=83.4e-6)
d = πDD(ms, r, r)
b = first(branch_points(d))              # complex mass, GeV
ρ(m) = ρ_thr(d, m)
ρ_other(m) = ρ(m) + discontinuity(d, m)

# Two counterclockwise turns in m, starting just above the positive real ray.
turns = ((0:64) .+ 0.25) ./ 32
masses = b .+ 9e-6 .* cispi.(2 .* turns)
values = [0.75 < t < 1.75 ? ρ_other(m) : ρ(m) for (t, m) in zip(turns, masses)]
@assert values[33] ≈ ρ_other(first(masses))
@assert values[65] ≈ values[1]
```

The caller chooses the sheet at each point. The downward ray has
`arg(m - b) = -π/2`. This path crosses it at 0.75 and 1.75 turns.
The figure shows the image of the mass path under `s = m²`.

The cut runs down from `b` in the mass plane. The reflected cut runs up.
At a given mass, `discontinuity(d, m)` returns the adjacent value minus
the reference value. Add it between the first and second crossings of the
cut. After the second crossing use the reference value again. For distinct
thresholds use `discontinuity(d, m, b)` with the desired entry of
`branch_points(d)`. Coincident thresholds contribute together.

The sign depends on the reference rim. At `z = b - 1e-5im`,
`cut_discontinuity(d, z)` is the oriented right-minus-left jump. The
reference at the cut is the right rim, so the additive correction there
is its negative. On the left rim the correction has the opposite sign.

![Two turns in squared energy give one closed density curve](two-turns.png)

The initial value uses the hook prescription. As the path winds around
the threshold, the endpoint root changes sign. The blue and orange curves
show the two consecutive turns. The dashed curve below is the reference
value evaluated without tracking the crossings. The [plot script](two-turns.jl)
reconstructs the continuous curve by adding the discontinuity between
crossings. It uses Plots,
LaTeXStrings and Poppler's `pdftoppm`.

## Contract for a resonant pair

Supply one object per pair. The two objects can have different types. Extend
these methods in the package namespace for each custom type.

| Method | Meaning |
| --- | --- |
| `Jᴵ(σ, r)` | Analytic continuation of the conjugate boundary value, with its pole above the axis |
| `Jᴵᴵ(σ, r)` | Analytic continuation of the amplitude, with its pole below the axis |
| `xDDPhaseSpace.pole_position(r)` | Lower pole in squared mass, in GeV² |
| `pole_residue(r)` | Coefficient of `1/(σ-p)` in the second partner |

The two partners must be analytic across the open physical interval and
satisfy `Jᴵ(z,r) = conj(Jᴵᴵ(conj(z),r))`. The indices label the partners.
They do not assign global numbers to sheets. For a constant-width Breit–Wigner
both residues are −1. A disabled resonance (`ZeroBW`) has no pole and its
branch-point entry is `nothing`.

The supported local model has one simple pole per partner and at most one
backward cut from the pair threshold. For `BW_Swave`, use the masses of
that pair as `ma` and `mb`. The lower pole is found by Newton iteration
from the nominal squared mass. The residue is the inverse derivative of
the denominator at that pole. The test S wave exercises a running width,
without specifying a physical P-wave resonance model.

## Contour conventions and limits

In the lower half-plane, the hook carries the lower pole. Its last segment
passes to the right or left according to the real part of the endpoint.
A small detour keeps it separated from the pole near the downward ray.
For a threshold cut the outer path splits at the moving point where the
lower inner boundary touches threshold. The inner regular part is integrated
in the square root of the distance from that threshold.

The inner integral subtracts the upper pole and restores its logarithm.
An adaptive pass along the outer path unwraps the angles to both endpoints
before quadrature. This preserves the contribution between two crossings
even when their total winding vanishes. The right-minus-left jump on the
downward cut is −2πi times the sum of the enclosed residues. The upper chart
uses reflection. The sign reverses on the adjacent local sheet.

A test-only reference calculation transports the endpoint square root along each straight
segment in the supplied s path. At each sample it evaluates the reference
hook and adds the oriented residue cycle if the transported root differs.
This construction assumes an isolated square-root threshold. The fixed-mass
comparison of two deformed hooks and the independent rim limits test the
residue formula separately from the root transport.

Use paths in one half-plane with real part of the mass above the three-body
threshold. Avoid branch points themselves, other endpoint pinches and
additional channel cuts. The method does not track arbitrary logarithmic
sheets or continue around the three-body threshold. It rejects detected
pole collisions and unresolved quadrature. A successful evaluation alone
cannot exclude a remote pinch. The default `rtol=2e-7` applies to individual
quadratures, not the relative error of a sum with cancellations.
