obj2nt(nt::NamedTuple) = nt

# JSON objects and NamedTuples share the same field-based reconstruction path.
_record(x::NamedTuple) = x
_record(x::AbstractDict) = (; (Symbol(k) => v for (k, v) in x)...)

# Accept historical printed type names without evaluating their parameters.
function _typetag(x)
    tag = String(x)
    startswith(tag, "xDDPhaseSpace.") && (tag = tag[15:end])
    head = first(split(tag, '{'; limit=2))
    (tag == head || endswith(tag, "}")) || throw(ArgumentError("invalid type tag: $x"))
    return head
end

function constructlineshape(serialized::Union{NamedTuple,AbstractDict})
    x = _record(serialized)
    hasproperty(x, :type) || return (m=x.m, Γ=x.Γ)
    tag = _typetag(x.type)
    tag == "BW" && return BW(m=x.m, Γ=x.Γ)
    tag == "BW_norm" && return BW_norm(m=x.m, Γ=x.Γ, n=x.n)
    tag == "BW_Swave" && return BW_Swave(m=x.m, g=x.g, ma=x.ma, mb=x.mb)
    tag == "ZeroBW" && return ZeroBW(m=x.m, Γ=x.Γ)
    throw(ArgumentError("unsupported lineshape type: $(x.type)"))
end

"""
    constructchannel(serialized)

Restore a `πDD` or `γDD` from a NamedTuple or JSON-style dictionary, reading
all nested fields by name. Photon couplings `μ12` and `μ13` are required.
Only known constructor tags are supported; serialized Julia code is never run.
"""
function constructchannel(serialized::Union{NamedTuple,AbstractDict})
    x = _record(serialized)
    tag = _typetag(x.type)
    tag in ("πDD", "γDD") || throw(ArgumentError("unsupported channel type: $(x.type)"))
    ms = _record(x.ms)
    masses = (m1=ms.m1, m2=ms.m2, m3=ms.m3)
    R12, R13 = constructlineshape(x.R12), constructlineshape(x.R13)
    tag == "πDD" && return πDD(masses, R12, R13)
    hasproperty(x, :μ12) && hasproperty(x, :μ13) ||
        throw(ArgumentError("γDD requires explicit μ12 and μ13 couplings"))
    return γDD(masses, R12, R13, x.μ12, x.μ13)
end

"""
    obj2nt(channel::interpolated)

Return a versioned, JSON-compatible mass-grid record. Masses, knots and cutoff
are in GeV. Coefficients and matching normalization are stored without resampling.
"""
obj2nt(d::interpolated) = (
    schema_version=1, mass_unit="GeV", type="interpolated",
    channel=obj2nt(d.channel), cutoff=d.cutoff, cutoffratio=d.cutoffratio,
    knots=collect(d.itr.knots[1]), coefs=collect(d.itr.coefs),
)

"""
    interpolated(serialized::Union{NamedTuple,AbstractDict})

Restore a version-1 mass-grid record, or a mass record explicitly identified by
`m_cutoff`. Unversioned `cutoff` records are ambiguous with historical Tcc MeV
caches and must be converted by the downstream application first.
"""
function interpolated(serialized::Union{NamedTuple,AbstractDict})
    x = _record(serialized)
    if hasproperty(x, :mass_unit) && x.mass_unit != "GeV"
        throw(ArgumentError("interpolation mass_unit must be GeV"))
    end
    if hasproperty(x, :schema_version)
        x.schema_version == 1 || throw(ArgumentError("unsupported interpolation schema version"))
        x.mass_unit == "GeV" || throw(ArgumentError("interpolation mass_unit must be GeV"))
        x.type == "interpolated" || throw(ArgumentError("expected interpolated record"))
    elseif !hasproperty(x, :m_cutoff)
        throw(ArgumentError("unversioned cutoff is ambiguous; convert to an explicit GeV mass record first"))
    end
    cutoff = hasproperty(x, :cutoff) ? x.cutoff : x.m_cutoff
    if hasproperty(x, :cutoff) && hasproperty(x, :m_cutoff)
        x.cutoff == x.m_cutoff || throw(ArgumentError("cutoff and m_cutoff disagree"))
    end
    channel = constructchannel(x.channel)
    knots, coefs = collect(x.knots), collect(x.coefs)
    length(knots) == length(coefs) >= 2 || throw(ArgumentError("need matching knots and coefficients, length ≥ 2"))
    all(v -> v isa Real && isfinite(v), knots) || throw(ArgumentError("knots must be finite real masses"))
    all(v -> v isa Real && isfinite(v), coefs) || throw(ArgumentError("coefficients must be finite and real"))
    all(diff(knots) .> 0) || throw(ArgumentError("knots must be strictly increasing"))
    threshold = sum(masses(channel))
    isapprox(first(knots), threshold; rtol=8eps(Float64), atol=0) ||
        throw(ArgumentError("first knot must be the channel threshold in GeV"))
    cutoff isa Real && isfinite(cutoff) && threshold < cutoff <= last(knots) ||
        throw(ArgumentError("cutoff must exceed threshold and lie within the stored grid"))
    ratio = x.cutoffratio
    ratio isa Real && isfinite(ratio) && ratio >= 0 ||
        throw(ArgumentError("matching normalization must be finite and nonnegative"))
    itr = interpolate((knots,), coefs, Gridded(Linear()))
    return interpolated(channel, cutoff, ratio, itr)
end
