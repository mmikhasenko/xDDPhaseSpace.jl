# Optional downstream validation, outside the upstream test target.
# Run in an environment containing merged Tcc2DDpi and this xDDPhaseSpace checkout:
# julia --project=/path/to/tcc-environment test/compare-tcc.jl
# Read-only: no cache, fit, or scientific output is written.
import xDDPhaseSpace as P
import X2DDpi as T
using Test, Printf
import Optim

model = T.readjson(joinpath(pkgdir(T), "results", "nominal", "model.json"))
tcc_channels = T.interpolated.(T.d2nt.(model["ichannels"]))
shared_channels = P.interpolated.(T.obj2nt.(tcc_channels))

@testset "Shared implementation versus merged Tcc nominal channels" begin
    for (tcc, shared) in zip(tcc_channels, shared_channels)
        @test shared.itr.knots == tcc.itr.knots
        @test shared.itr.coefs == tcc.itr.coefs
        @test shared.cutoff == tcc.m_cutoff
        @test shared.cutoffratio == tcc.cutoffratio
        for m in (T.e2m(-0.3592), T.e2m(0.0), T.e2m(0.2), shared.cutoff, shared.cutoff + 0.001)
            @test P.ρ_thr(shared, m) == T.ρ_thr(tcc, m)
            @test P.dispersive(shared, m) ≈ T.dispersive(tcc, m) rtol=2e-6
            @test imag(P.dispersive(shared, m)) ≈ P.ρ_thr(shared, m) rtol=2e-4
        end
        for e in (0.2 + 0.05im, -0.3 - 0.05im)
            m = T.e2m(e)
            @test P.ρ_thr(shared, m) == T.ρ_thr(tcc, m)
            @test P.dispersive(shared, m) ≈ T.dispersive(tcc, m) rtol=2e-6
        end
        m = T.e2m(-0.3592)
        @test P.ρ_thr(shared, m) ≈ P.ρ_thr(shared.channel, m) rtol=2e-3
        # Fresh grids differ at the endpoint only; compare both constructors
        # without replacing any existing scientific cache.
        fresh = P.interpolated(shared.channel, shared.cutoff; mstep=0.0001)
        reference = T.interpolated(tcc.channel, tcc.m_cutoff; mstep=0.0001)
        for m in (T.e2m(-0.3592), T.e2m(0.2), shared.cutoff, shared.cutoff + 0.001)
            @test P.ρ_thr(fresh, m) ≈ T.ρ_thr(reference, m) rtol=2e-6
        end
    end
end

println("Regulator scan: channel, offset_MeV, regulator_GeV, relative_Im_error")
@testset "Nominal regulator convergence" begin
    for (i, shared) in enumerate(shared_channels), e in (-0.3592, 0.0, 0.2)
        m = T.e2m(e)
        rho = P.ρ_thr(shared, m)
        errors = Float64[]
        for ε in (1e-6, 1e-7, 1e-8, 1e-9, 1e-10)
            value = P.dispersive(shared, m; regulator=ε)
            error = abs(imag(value) - rho) / abs(rho)
            push!(errors, error)
            @printf("%d %.4f %.0e %.7e\n", i, e, ε, error)
        end
        @test errors[4] < errors[1] / 100
        @test errors[4] < 2e-4
        @test P.dispersive(shared, m; regulator=1e-10) ≈ P.dispersive(shared, m) rtol=2e-6
    end
end

@testset "MeV amplitude boundary and nominal pole" begin
    δm = -0.3592
    # Explicitly reproduce the downstream boundary, without changing Tcc's
    # amplitude methods or replacing its interpolation type.
    correction(e) = 0.01e
    reference = T.Amplitude(Tuple(tcc_channels), correction)
    shared_I(e) = -sum(P.dispersive(d, T.e2m(e)) - real(P.dispersive(d, T.e2m(δm)))
        for d in shared_channels) + correction(e)
    shared_II(e) = imag(e) >= 0 ? shared_I(e) :
        shared_I(e) - 2im * sum(P.ρ_thr(d, T.e2m(e)) for d in shared_channels)
    for e in (-0.7, 0.2 + 0.1im, -0.3 - 0.05im)
        @test shared_I(e) ≈ T.denominator_I(reference, e, δm) rtol=2e-6
        @test shared_II(e) ≈ T.denominator_II(reference, e, δm) rtol=2e-6
    end
    # The published nominal smoke reference uses no additional correction.
    shared_nominal(e) = shared_II(e) - correction(e)
    fit = Optim.optimize(x -> abs2(1000shared_nominal(complex(x...))), [δm, 0.1δm])
    pole = complex(Optim.minimizer(fit)...)
    oldpole = T.pole_position(T.Amplitude(Tuple(tcc_channels)), δm)
    @test pole ≈ complex(oldpole.m_pole, oldpole.half_Γ_pole) atol=2e-6
    @test pole ≈ -0.3602107615 - 0.0239587605im atol=2e-6
    @test Optim.minimum(fit) < 1e-6
    @printf("Nominal pole: %.10f %+.10fi MeV; scaled residual %.4e\n",
        real(pole), imag(pole), Optim.minimum(fit))
end
