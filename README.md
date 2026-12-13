# xDDPhaseSpace.jl

Three-body phase-space integrals with analytic continuation to complex masses,
linear interpolation on mass grids, and once-subtracted dispersion integrals.
The package provides pion (`πDD`) and photon (`γDD`) emission models with two
resonant decay topologies and Dalitz integration paths for complex continuation.

## Installation

```julia
using Pkg
Pkg.add("xDDPhaseSpace")
```

## Channels and phase space

Numerical APIs take **absolute masses in GeV**. Resonance widths, interpolation
cutoffs, and grid spacing also use GeV.

```julia
using xDDPhaseSpace

mπ = 0.13957039
mD = 1.86483
mDstar = 2.0102558
ΓDstar = 83.4e-6  # 83.4 keV
R = BW(m = mDstar, Γ = ΓDstar)

channel = πDD((m1 = mπ, m2 = mD, m3 = mD), R, R)
m = mD + mDstar + 0.001

ρ = ρ_thr(channel, m)
ρ_complex = ρ_thr(channel, m + 0.0001im)
branch_pts = branch_points(channel)
```

Radiative channels require explicit couplings for both topologies:

```julia
R0 = BW(m = 2.00685, Γ = 55.2e-6)
μ0 = -3.77
photon_channel = γDD((m1 = 0.0, m2 = mD, m3 = mD), R0, R0, μ0, -μ0)
ρ_gamma = ρ_thr(photon_channel, 3.873)
```

For real masses, `ρ_thr` is zero at and below the three-body threshold.
`ρ_tb` provides the corresponding two-body density.

For complex pion and photon channels, `ρ_thr` places each lower resonance
pole on its own outer contour and reflects the result for upper-half-plane
masses. For a single complex threshold, `ρ_thr(d, m) + discontinuity(d, m)`
gives the adjacent sheet. Use `continue_density` for a path in squared energy. See the
[local continuation example and line-shape contract](docs/continuation.md).

## Interpolation and dispersion

```julia
# Tabulate from the three-body threshold to an absolute cutoff of 3.90 GeV.
density = interpolated(channel, 3.90; mstep = 0.001)

# Evaluate inside the interpolation region.
ρ_interpolated = ρ_thr(density, 3.88)
D = dispersive(density, 3.88)
```

The grid starts with an exact zero at threshold and ends at `cutoff`; its final
interval may be shorter than `mstep`. Above the cutoff, a rescaled `ρ_tb` gives
a continuous join. Invalid spacing, cutoff, or matching normalization raises
`ArgumentError`. Complex-mass phase space uses the underlying channel directly.

`dispersive` evaluates a once-subtracted integral in `s = m²`, subtracted at
`s = 0`. Real masses use `m + regulator*im`, with `regulator=1e-9` GeV by
default; complex masses are used unchanged. The upper-rim imaginary part
approaches the interpolated density as the regulator tends to zero.

The keywords `rtol=sqrt(eps(Float64))` and `atol=0` control quadrature accuracy.
See [dispersion and accuracy controls](docs/dispersion.md) for the integral
and guidance on checking interpolation, regulator, and quadrature convergence.

## Optional threshold-offset conversion

`WithThrE(offset, threshold)` holds an offset in **MeV** relative to an explicit
threshold in **GeV**. Convert it before passing it to a numerical API:

```julia
m = e2m(WithThrE(1.0, mD + mDstar))
ρ = ρ_thr(channel, m)
```

Complex offsets are supported. Numerical kernels use the channel masses and
do not assume a reference threshold.

## Serialization

```julia
channel_record = obj2nt(channel)
restored_channel = constructchannel(channel_record)

mass_grid_record = obj2nt(density)
restored_density = interpolated(mass_grid_record)
```

Records are JSON-compatible NamedTuples; readers also accept dictionaries and
ignore nested key order. Interpolated records preserve knots, coefficients,
cutoff, and matching normalization without resampling. Photon couplings are
stored explicitly.

See [the serialization format](docs/serialization.md) for supported lineshapes,
schema fields, and legacy-record conversion requirements.

## Models and extensions

`πDD` and `γDD` describe two resonant topologies, `A = A12 + A13`, for a
vector–pseudoscalar system in an S wave. The pion model contains P-wave resonance
decays. Custom channels subtype `AbstractxDD`; the interfaces for their masses,
matrix elements, and Dalitz mappings are defined in
[`src/abstractxdd.jl`](src/abstractxdd.jl).

The covariant models are described in:

- [Study of the doubly charmed tetraquark](https://inspirehep.net/literature/1915358)
- [Effective-range expansion of the doubly charmed tetraquark](https://inspirehep.net/literature/2048996)
