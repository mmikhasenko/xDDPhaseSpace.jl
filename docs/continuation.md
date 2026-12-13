# Continuing the three-body density

For a pion or photon channel, `ρ_thr(d, m)` on the real axis uses the physical
Dalitz integral. At complex mass the package separates the two isobar
contributions. Each uses its own pair mass as the outer variable. Complex
arguments to interpolated channels go directly to the underlying model.

## Why two integrals?

Let $u=s_{12}$ and $v=s_{13}$. Group the pion integrand by the factor
$J^{II}$ carrying the lower pole. Suppressing a common normalization gives

```math
\begin{aligned}
\mathcal I_{12} &= J^{II}_{12}(u)
    \left[A J^I_{12}(u) + C J^I_{13}(v)\right], \\
\mathcal I_{13} &= J^{II}_{13}(v)
    \left[B J^I_{13}(v) + C J^I_{12}(u)\right].
\end{aligned}
```

The sum contains both diagonal terms and both interference terms. Each
row puts its lower pole in the outer integral. Only the interference term
can have an inner resonance pole, and that pole lies above the axis.
The photon kernel uses the same grouping with its own weights and couplings.

| Selected mass | Outer squared mass | Spectator | Interference partner inside |
| --- | --- | --- | --- |
| `sqrt(pole_position(d.R12)) + d.ms.m3` | `σ₃ = s₁₂` | 3 | `Jᴵ(σ₂, d.R13)` |
| `sqrt(pole_position(d.R13)) + d.ms.m2` | `σ₂ = s₁₃` | 2 | `Jᴵ(σ₃, d.R12)` |

For the first row, replace $J^{II}_{12}$ by its residue at $u=p_{12}$
and integrate the bracket between the Dalitz limits at that pole. The
correction on the right rim is this integral times $2\pi i$ and the
normalization. The second row exchanges the roles of the pairs.
Identical resonances still interfere because their arguments differ.

[The independent check](../test/distinct-branches.jl) integrates the
full matrix element on a small circle in the selected invariant at fixed
inner bounds. It also compares the correction to the two rim limits of
the full density and follows two turns around each branch point.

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
path = b .+ 9e-6 .* cispi.(2 .* turns)
values = [0.75 < t < 1.75 ? ρ_other(m) : ρ(m) for (t, m) in zip(turns, path)]
@assert values[33] ≈ ρ_other(first(path))
@assert values[65] ≈ values[1]
```

The caller chooses the sheet at each point. The downward ray has
`arg(m - b) = -π/2`. This path crosses it at 0.75 and 1.75 turns.
The figure shows the image of the mass path under `s = m²`.

At a given mass, `discontinuity(d, m)` returns the adjacent value minus
the reference value. On the downward cut the reference is the right rim,
so adding the correction gives the left rim. The correction changes sign
across the cut.

For distinct thresholds, choose the isobar whose branch point you circle.
The entries of `branch_points(d)` are complex masses in GeV for the 12
and 13 pairs, respectively. An inactive pair gives `nothing`.

```julia
ms0 = (m1=0.1349768, m2=1.86965, m3=1.86483)
d0 = πDD(ms0, r, BW(m=2.00685, Γ=55.2e-6))
threshold12, threshold13 = branch_points(d0)
ρ_other12(m) = ρ_thr(d0, m) + discontinuity(d0, m, threshold12)
```

Pass the returned complex mass unchanged. The comparison is exact. A
rounded mass or an unrelated threshold raises an error. When both pairs
share one branch point, a loop surrounds both contributions and the
correction is their sum.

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
| `pole_position(r)` | Lower pole in squared mass, in GeV² |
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

An endpoint of the inner interval can meet its upper pole. Inverting the
Dalitz boundary at that pole gives two logarithmic branch points in the
outer pair mass. If one moves across the interior of an outgoing hook leg,
the path bends locally to keep it on its original side. This deformation
is confined between neighboring projections and the outer pole. It assumes
isolated crossings away from corners and pinches.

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

The validated paths lie in the lower half of the mass plane with real part
above the three-body threshold. Upper-half-plane values use conjugation by
construction. This leaves the upper contour order and continuation across
the real axis to be checked independently. Avoid branch points themselves, other endpoint pinches and
additional channel cuts. The method does not track arbitrary logarithmic
sheets or continue around the three-body threshold. It rejects detected
pole collisions and unresolved quadrature. A successful evaluation alone
cannot exclude a remote pinch.

## Numerical controls

Direct `ρ_thr` calls accept `rtol`. Real-axis cubature defaults to `1e-4`,
including for `complex(m, 0)` on pion and photon channels. Off-axis contour
quadratures and `discontinuity` default to `2e-7`. Each tolerance applies to
an individual quadrature. Cancellations can increase the relative error of
the sum.

For an interpolated channel, `ρ_thr(table, m)` with real `m` uses stored
samples or the matched two-body approximation above the cutoff. It takes
no quadrature tolerance. To compute both sheets directly at a real mass,
use `z = complex(m)` and add `discontinuity(table, z)` to `ρ_thr(table, z)`.
Both calls bypass the grid and the two-body approximation.
