# Serialization

`obj2nt(channel)` and `obj2nt(interpolated_channel)` return JSON-compatible
NamedTuples. `constructchannel(record)` and `interpolated(record)` accept
NamedTuples or dictionaries such as `JSON.parse(JSON.json(record))`; JSON is
only needed by the caller. Nested key order does not matter.

Channel tags are `πDD` and `γDD`; supported lineshapes are `BW`, `BW_norm`,
`BW_Swave`, `ZeroBW`, and untagged `(m, Γ)` records. Historical printed
parametric tags are read without evaluating Julia expressions. Photon records
must contain both `μ12` and `μ13`: both couplings must be supplied explicitly.

Interpolated records contain `schema_version = 1`, `mass_unit = "GeV"`,
`type = "interpolated"`, `channel`, `cutoff`, `cutoffratio`, `knots`, and `coefs`.
Loading preserves the stored grid and normalization without recomputation.
Unversioned mass records with `m_cutoff` are also accepted; this spelling is a
read-only compatibility alias. Conflicting cutoff fields are rejected.
Unversioned records with only `cutoff` are deliberately rejected because historical
energy-offset caches used that name for MeV offsets. Convert those records in
the calling application before loading them; do not simply relabel their units.
Application-specific channel types and historical coupling defaults belong in
the calling application.

