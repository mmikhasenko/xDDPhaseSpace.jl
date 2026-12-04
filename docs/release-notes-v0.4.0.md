# xDDPhaseSpace.jl v0.4.0

This release adds reusable interpolation and dispersion of three-body phase
space, with absolute-mass APIs in GeV and serialization of channels and mass grids.

## Highlights

- **Interpolated phase space:** linear grids from the physical threshold to an
  explicit cutoff, followed by a continuously matched two-body tail. The
  threshold sample is exactly zero; complex masses evaluate the underlying
  channel directly.
- **Dispersion integrals:** once-subtracted integration in `s = m²`, with an
  explicit real-axis regulator and quadrature tolerances. The default mass
  displacement is `1e-9` GeV; complex arguments are evaluated unchanged.
- **Serializable channels and grids:** named-field readers accept NamedTuples
  and dictionaries independently of key order. Round trips preserve masses,
  widths, normalization, photon couplings, knots, and interpolation coefficients.
  Type tags are decoded without evaluating Julia expressions.
- **Numerical coverage:** threshold and cutoff behavior, complex continuation,
  analytic dispersion checks, regulator convergence, and JSON round trips.

## API and compatibility

`ρ_thr`, `ρ_tb`, `interpolated`, and `dispersive` use absolute masses in GeV.
Widths, the positional interpolation cutoff, and `mstep` also use GeV.
`WithThrE` remains available for explicit MeV-offset conversion through `e2m`.

The interpolation field is `cutoff`. New serialized grids use schema version 1
with `mass_unit = "GeV"`. Readers also accept unversioned mass records with
`m_cutoff`; ambiguous unversioned records containing only `cutoff` require
conversion by the calling application. Photon records require both `μ12` and
`μ13`. Existing stored grids load without resampling.

Fresh interpolation grids include the cutoff exactly, so the final interval
can be shorter than `mstep`. Real phase space is zero at and below threshold.
Invalid spacing, cutoff, or matching normalization raises `ArgumentError`.

The dispersion regulator is independent of the existing global `iϵ`. Check
regulator, interpolation, and quadrature convergence for the scales of each
application; the default is not an accuracy guarantee.

See the [README](https://github.com/mmikhasenko/xDDPhaseSpace.jl/blob/main/README.md), [dispersion guide](https://github.com/mmikhasenko/xDDPhaseSpace.jl/blob/main/docs/dispersion.md), and
[serialization format](https://github.com/mmikhasenko/xDDPhaseSpace.jl/blob/main/docs/serialization.md) for usage and numerical details.
