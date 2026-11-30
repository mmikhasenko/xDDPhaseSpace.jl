# xDDPhaseSpace.jl

A Julia package for calculating 3-body phase space with analytic continuation into the complex plane. xDDPhaseSpace.jl calculates 3-body phase space integrals with complex energy support. It handles analytic continuation by carefully selecting integration paths to avoid singularities.

## Covariant model description

- Study of the doubly charmed tetraquark $T_{cc}^+$​ - [INSPIRE:1915358](https://inspirehep.net/literature/1915358)
- Effective-range expansion of the $T_{cc}^+$ - [INSPIRE:2048996](https://inspirehep.net/literature/2048996)

## Architecture

### Abstract xDD

Is an abstract type for all xDD models.
To extend the package, one needs to implement the following methods:
  - `decay_matrix_element_squared` - Decay matrix elements
  - `integrand_mapped_thr` - Mapped integrand for threshold
  - `mapdalitzmethod` - Dalitz plot mapping
  - `ρ_thr` - Threshold phase space density
  - `masses` - Particle mass accessor


### Available models

#### Symmetrized VP S-wave

Decay amplitude structure:
```
A = A12 + A13
A12 = R(12) P-wave, +3 in S-wave
A13 = R(13) P-wave, +2 in S-wave
```

Examples:
- Tcc → D*+ D0 (symmetrized)
- χc1 → D*0 D̄0 (c.c.)

Two main decay models are implemented:
1. `πDD` - Hadronic decay with pion emission
2. `γDD` - Radiative decay with photon emission


### Complex Plane Handling

The `integrationpaths.jl` defines the core integration components:
- Integration contours in complex plane
- Path deformation around poles and branch points
- Dalitz plot mapping implementations

## Installation

```julia
using Pkg
Pkg.add("xDDPhaseSpace")
```

## Usage

### Example: pion and photon channels with D* resonances

Both `πDD` and `γDD` models follow similar API calls, but call different decay amplitudes.
The radiative transition needs M1 transition matrix elements for both topologies in addition to masses and the resonant parametrizations.

```julia
using xDDPhaseSpace

# Define particle masses (GeV)
const mπ⁺ = 0.13957039
const mD⁰ = 1.86483
const mDˣ⁺ = 2.0102558
const ΓDˣ⁺ = 83.4e-6  # D*+ decay width in GeV (83.4 keV)
const mDˣ⁰ = 2.00685
const ΓDˣ⁰ = 55.2e-6  # D*0 decay width in GeV

# πDD: Pion decay to D meson pairs
decay_channel_pi = πDD(
    (m1 = mπ⁺, m2 = mD⁰, m3 = mD⁰),
    BW(m = mDˣ⁺, Γ = ΓDˣ⁺),
    BW(m = mDˣ⁺, Γ = ΓDˣ⁺)
)

# γDD: Photon decay to D meson pairs with electromagnetic couplings
μ₀ = -3.77  # Transition matrix element < D0 | mu | D*0 >
decay_channel_gamma = γDD(
    (m1 = 0.0, m2 = mD⁰, m3 = mD⁰),  # m1 = 0.0 for photon
    BW(m = mDˣ⁰, Γ = ΓDˣ⁰),
    BW(m = mDˣ⁰, Γ = ΓDˣ⁰),
    μ₀, -μ₀
)

# Both models work with the same phase space infrastructure
ρ_value_pi = ρ_thr(decay_channel_pi, e2m(WithThrE(1.0, mD⁰ + mDˣ⁺)))
ρ_value_gamma = ρ_thr(decay_channel_gamma, e2m(WithThrE(1.0, mD⁰ + mDˣ⁰)))

# Complex energies are supported for both
ρ_value_pi_c = ρ_thr(decay_channel_pi, e2m(WithThrE(1.0 + 0.1im, mD⁰ + mDˣ⁺)))
ρ_value_gamma_c = ρ_thr(decay_channel_gamma, e2m(WithThrE(1.0 + 0.1im, mD⁰ + mDˣ⁰)))

# Get complex branch points
branch_pts_pi = branch_points(decay_channel_pi)
branch_pts_gamma = branch_points(decay_channel_gamma)
```

### Interpolated threshold density

For channels that are expensive to evaluate repeatedly near threshold, you can
tabulate `ρ_thr` on a fixed mass grid and then reuse the interpolated
representation. The package keeps the exact tabulated values below the chosen
cutoff and matches smoothly to a rescaled `ρ_tb` above it.

```julia
using xDDPhaseSpace

const mγ = 0.0
const mD0 = 1.86483
const mDstar0 = 2.00685
const ΓDstar0 = 55.2e-6
const μ0 = -3.77

BW0 = BW(m = mDstar0, Γ = ΓDstar0)

ch_gamma = γDD(
    (m1 = mγ, m2 = mD0, m3 = mD0),
    BW0,
    BW0,
    μ0, -μ0,
)

# Build an interpolated version of ρ_thr up to the selected cutoff.
ch_gamma_interpolated = interpolated(ch_gamma, 3.8725; mstep = 1.3e-3)

m = ch_gamma_interpolated.itr.knots[1][6]
@assert sum(masses(ch_gamma)) < m < ch_gamma_interpolated.cutoff

# In the interpolation region, ρ_thr is read from the tabulated grid.
ρ_direct = ρ_thr(ch_gamma, m)
ρ_interp = ρ_thr(ch_gamma_interpolated, m)

# The dispersive construction uses the interpolated density as input.
disp = dispersive(ch_gamma_interpolated, m)

ρ_direct
ρ_interp
imag(disp)
```

At grid points used to build the interpolant, `ρ_thr(ch_gamma_interpolated, m)`
matches the tabulated `ρ_thr(ch_gamma, m)`. For real `m`, the numerical
imaginary part of `dispersive(ch_gamma_interpolated, m)` reproduces
`ρ_thr(ch_gamma_interpolated, m)`.


## Mass API and conversion helpers

`ρ_thr`, `ρ_tb`, `dispersive`, and the interpolation grid take **absolute masses
in GeV**. Resonance masses, widths, the positional `cutoff`, and the `mstep`
keyword also use GeV. `cutoff` is the canonical field name; it is not an energy
offset. None of these kernels uses a fixed Tcc reference threshold.

`WithThrE(offset, threshold)` is an optional conversion helper: `offset` is in
MeV and `threshold` is an explicit absolute mass in GeV. Pass
`e2m(WithThrE(offset, threshold))` to a mass API, including for complex offsets.
Do not pass the wrapper directly to a numerical kernel.

## Serialization and migration

`obj2nt(channel)` and `obj2nt(interpolated_channel)` return JSON-compatible
NamedTuples. `constructchannel(record)` and `interpolated(record)` accept
NamedTuples or dictionaries such as `JSON.parse(JSON.json(record))`; JSON is
only needed by the caller. Nested key order does not matter.

Channel tags are `πDD` and `γDD`; supported lineshapes are `BW`, `BW_norm`,
`BW_Swave`, `ZeroBW`, and untagged `(m, Γ)` records. Historical printed
parametric tags are read without evaluating Julia expressions. Photon records
must contain both `μ12` and `μ13`: no Tcc coupling defaults are supplied.

Interpolated records contain `schema_version = 1`, `mass_unit = "GeV"`,
`type = "interpolated"`, `channel`, `cutoff`, `cutoffratio`, `knots`, and `coefs`.
Loading preserves the stored grid and normalization without recomputation.
Unversioned mass records with `m_cutoff` are also accepted; this spelling is a
read-only compatibility alias. Conflicting cutoff fields are rejected.
Unversioned records with only `cutoff` are deliberately rejected because old
Tcc caches used that name for MeV offsets. Convert those in Tcc2DDpi before
calling this package; do not simply relabel their units. Tcc-specific channel
types and historical coupling defaults likewise remain downstream.


### Threshold and cutoff behavior

Real phase space is zero at and below the channel's three-body threshold.
Complex masses bypass interpolation and evaluate the underlying channel's
analytic continuation directly; they are not clamped to zero.

Fresh interpolation grids start with the physical zero and end exactly at
`cutoff`. `mstep` sets the regular spacing; the last interval may be shorter.
The cutoff sample sets the normalization of the two-body continuation, so the
join is continuous (its derivative need not be). Invalid spacing, cutoffs, or
matching normalization raise `ArgumentError`. In particular the two-body
proxy must be strictly positive at the cutoff.

This changes the length and endpoint of freshly sampled grids relative to
older versions, which sampled beyond the cutoff. Loaded caches are preserved
without inserting knots or recomputing coefficients or normalization.

## Dispersion regulator

`dispersive(channel, m)` evaluates real masses on the upper rim using
`m + 1e-9im` GeV. Set `regulator=1e-6` to retain the former upstream
prescription. The keyword is positive and finite, affects only real arguments,
and does not change the global `iϵ`. Complex masses are used unchanged.
Optional `rtol` and `atol` control quadrature accuracy.

The `1e-9` default preserves Tcc's validated `1e-6` MeV prescription and reduces
the finite-regulator bias in its near-threshold imaginary parts. See
[the numerical comparison and downstream checklist](docs/dispersion-validation.md)
for convergence evidence, tolerances, cache compatibility, and the subsequent
Tcc2DDpi integration work.
