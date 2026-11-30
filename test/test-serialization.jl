using JSON

reversefields(x) = x
reversefields(x::NamedTuple) = (; (k => reversefields(getproperty(x, k)) for k in reverse(keys(x)))...)

@testset "Explicit threshold conversion" begin
    wrapped = WithThrE(1.25, 4.7)
    @test convert(typeof(wrapped), wrapped) === wrapped
    @test e2m(convert(WithThrE{Float32}, wrapped)) ≈ 4.70125
    @test convert(Float64, wrapped) == 1.25
    for threshold in (2.0, 4.7), offset in (1.2, 1.2 - 0.3im)
        @test e2m(WithThrE(offset, threshold)) ≈ threshold + offset * 1e-3
    end
end

@testset "Order-independent channel serialization" begin
    ms = (m1=0.15, m2=1.8, m3=1.9)
    shapes = (BW(m=2.1, Γ=0.001), BW_norm(m=2.2, Γ=0.002, n=0.7),
        BW_Swave(m=2.1, g=0.1, ma=1.8, mb=0.15), ZeroBW(m=2.2, Γ=0.002),
        (m=2.1, Γ=0.001))
    for shape in shapes, channel in (πDD(ms, shape, shapes[1]), γDD(ms, shape, shapes[1], 2.3, -0.8))
        record = obj2nt(channel)
        legacy = merge(record, (type=string(typeof(channel)),))
        for input in (record, reversefields(record), JSON.parse(JSON.json(reversefields(record))), legacy,
            merge(record, (type="xDDPhaseSpace." * legacy.type,)))
            @test obj2nt(constructchannel(input)) == record
        end
    end
    gamma = obj2nt(γDD(ms, shapes[1], shapes[1], 2.3, -0.8))
    missingcouplings = (; type="γDD", ms, R12=gamma.R12, R13=gamma.R13)
    @test_throws ArgumentError constructchannel(missingcouplings)
    @test_throws ArgumentError constructchannel(merge(gamma, (type="error(\"must not execute\")",)))
    @test_throws ArgumentError constructchannel(merge(gamma, (R12=(type="Unknown", m=2.1, Γ=0.001),)))
    # Field order also matters in old untagged Breit-Wigner records.
    restored = constructchannel(merge(gamma, (R12=(Γ=0.001, m=2.1),)))
    @test Jᴵ(4.0, restored.R12) == Jᴵ(4.0, (m=2.1, Γ=0.001))
end

@testset "Stored interpolation round trips without resampling" begin
    channel = γDD((m1=0.0, m2=1.8, m3=1.9), BW(m=2.1, Γ=0.001), BW_norm(m=2.2, Γ=0.002, n=0.7), 2.3, -0.8)
    # An explicit small stored grid makes preservation testable independently
    # of the numerical sampler; nonuniform knots must survive JSON exactly.
    knots = [sum(masses(channel)), 3.8, 4.05, 4.2]
    coefs = [0.0, 0.15, 0.3, 0.4]
    itr = xDDPhaseSpace.interpolate((knots,), coefs, xDDPhaseSpace.Gridded(xDDPhaseSpace.Linear()))
    original = interpolated(channel, 4.05, 0.73, itr)
    record = obj2nt(original)
    mass_alias = (; channel=record.channel, m_cutoff=record.cutoff,
        cutoffratio=record.cutoffratio, knots=record.knots, coefs=record.coefs)
    for input in (record, reversefields(record), JSON.parse(JSON.json(reversefields(record))), mass_alias)
        restored = interpolated(input)
        @test obj2nt(restored) == record
        for m in (3.6, 3.7, 3.9, 4.05, 4.3)
            @test ρ_thr(restored, m) == ρ_thr(original, m)
        end
        @test ρ_thr(restored, 3.9 - 0.01im) == ρ_thr(channel, 3.9 - 0.01im)
    end
    for change in ((schema_version=2,), (mass_unit="MeV",), (type="other",),
        (m_cutoff=4.1,), (knots=[3.7, 3.8],), (knots=reverse(knots),),
        (knots=[0.0, 3.8, 4.05, 4.2],), (coefs=[0.0, NaN, 0.3, 0.4],),
        (cutoff=5.0,), (cutoffratio=Inf,), (cutoffratio=-1.0,))
        @test_throws ArgumentError interpolated(merge(record, change))
    end
    @test_throws ArgumentError interpolated(merge(mass_alias, (mass_unit="MeV",)))
    ambiguous = (; channel=record.channel, cutoff=record.cutoff,
        cutoffratio=record.cutoffratio, knots, coefs)
    @test_throws ArgumentError interpolated(ambiguous)
end
