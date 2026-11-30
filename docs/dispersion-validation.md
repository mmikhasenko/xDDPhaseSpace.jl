# Dispersion prescription and downstream validation

## API decision

`dispersive(channel, m::Real; regulator=1e-9, rtol=sqrt(eps(Float64)), atol=0)`
evaluates the once-subtracted integral at `m + regulator*im`, in GeV. Complex
masses are evaluated unchanged. The subtraction remains at `s = 0`, where
`s = m²`; no Tcc threshold enters the kernel. QuadGK receives `rtol` and `atol`
(the latter applies before multiplication by `s/π`).

The default changes from `1e-6` to `1e-9` GeV, preserving the validated Tcc
prescription of `1e-6` MeV. Call with `regulator=1e-6` to recover upstream's
previous real-axis prescription. The existing global `iϵ = 1e-6im` is unchanged.
Zero, negative, and nonfinite real-axis regulators are rejected.

## Numerical evidence

Validated on Julia 1.12.7 against Tcc2DDpi merge commit
`8b3a81182ef2ad2486a7137e9a59c8687141c937` (PR #7), with its committed nominal
cache and a separate validation environment. The Tcc working checkout and all
scientific outputs were left unchanged.

The analytic test density is `ρ(m) = 1 - (a/m)²` above its threshold `a`, zero
below. Its dispersion is

```math
D(m) = \frac{1 + (a^2/m^2 - 1)\log(1 - m^2/a^2)}{\pi}.
```

Thresholds `a = 2.0` and `4.7` GeV detect a hidden reference-mass dependence.
With `mstep=0.0005` GeV, cutoff `a+0.1` GeV, and regulator `1e-9` GeV, relative
errors against the analytic complex result at the cutoff were `1.75e-7` and
`3.71e-8`. The tests also cover masses below threshold and in both complex
half-planes, interpolation refinement, and quadrature-tolerance refinement.

For the nominal cached Tcc channels, the relative error
`abs(imag(D(m)) - ρ(m))/abs(ρ(m))` at offset `−0.3592` MeV was:

| Nominal cache entry | `1e-6` GeV | `1e-9` GeV | `1e-10` GeV |
| --- | ---: | ---: | ---: |
| 1 | 3.299e-2 | 3.299e-5 | 3.384e-6 |
| 2 | 6.102e-2 | 6.102e-5 | 6.136e-6 |
| 3 | 3.840e-2 | 3.839e-5 | 3.769e-6 |

The scan also covers offsets 0 and 0.2 MeV and intermediate regulators `1e-7`
and `1e-8` GeV. At `1e-9`, the shared and merged Tcc dispersion values agreed
identically in this scan because their densities and prescriptions coincide.
Reducing to `1e-10` changes the full nominal dispersion by less than `8e-8`
relative at these points. This supports `1e-9` as a backward-compatible Tcc
prescription with an explicit numerical error budget; it is not a claim of
an exact boundary value or a universally optimal regulator for every channel.

Smaller is not automatically more accurate: for the analytic `a=4.7` example,
the relative imaginary-part error was `3.18e-9` at regulator `1e-9`, versus
`2.72e-8` at `1e-10`, where quadrature roundoff is visible. Applications with
other mass/width scales should check regulator and quadrature convergence.

## Tests and tolerances

- Upstream `Pkg.test("xDDPhaseSpace")`: **263 assertions passed**.
- Unchanged merged Tcc `test/runtests.jl` using this upstream checkout:
  **281 assertions passed**, including all 38 historical cached interpolators.
- README numerical examples executed successfully.
- Optional `test/compare-tcc.jl`: **120 assertions passed**. It reads nominal
  caches and compares stored/fresh interpolation, complex phase space,
  dispersion, the MeV amplitude boundary, sheet continuation, and a pole.
- Analytic/interpolation comparisons use `rtol=2e-5`; cutoff continuity uses
  `rtol=1e-12`. Quadrature refinement is checked separately at `rtol=2e-7`.
- Shared/Tcc dispersion and amplitude comparisons use `rtol=2e-6`;
  nominal `imag(D) ≈ ρ` uses `rtol=2e-4`. The cached/direct density comparison
  retains Tcc's interpolation tolerance `rtol=2e-3`.
- The pole comparison uses `atol=2e-6` MeV and scaled optimizer residual
  below `1e-6`. Observed pole: `−0.3602107615 − 0.0239587605im` MeV;
  observed residual: `7.5655e-10`.

To repeat the optional comparison, use an environment with merged Tcc2DDpi,
its dependencies, and this checkout developed as `xDDPhaseSpace`, then run
`julia --project=/path/to/environment /path/to/xDDPhaseSpace.jl/test/compare-tcc.jl`.
It writes no scientific files. Cuba requires shared-memory access on the
validation host; a sandbox that denies it must grant that access for the tests.
The optional comparison is not part of upstream CI because it depends on Tcc
and its scientific cache; the generic analytic tests are in the normal suite.

## Subsequent Tcc2DDpi PR checklist

- [ ] Import upstream `interpolated` and `dispersive`, then remove their local
  duplicates after downstream tests pass.
- [ ] Replace `.m_cutoff` property access with canonical `.cutoff`; retain
  `mstep` in GeV. Do not reinterpret energy settings as absolute masses.
- [ ] Keep historical energy-grid conversion at the cache boundary. Supply
  explicit photon couplings there, then emit versioned GeV records.
- [ ] Keep Tcc-specific `DˣD` construction and legacy defaults in the downstream
  adapter; delegate supported pion/photon and lineshape decoding upstream.
- [ ] Preserve MeV arguments to amplitude denominators, subtraction points, and
  corrections; convert to absolute masses exactly once at the kernel boundary.
- [ ] Retain channel-specific photon couplings in integration-path wrappers.
- [ ] Validate the shared type in single/multiple-channel amplitudes and both
  sheets, and rerun all cache families plus nominal amplitude/pole regression.
- [ ] Review fresh-grid length changes: the final interval now ends exactly at
  cutoff. Existing scientific caches need no resampling or output regeneration.
- [ ] Add dependency compatibility for the shared APIs and update the migration
  documentation. Keep explicit-reference `WithThrE` conversion helpers.

Analytic integration of piecewise linear/quadratic densities is a separate
follow-up: [issue #11](https://github.com/mmikhasenko/xDDPhaseSpace.jl/issues/11).
