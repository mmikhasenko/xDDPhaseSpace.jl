@testset "Finite BW partner at the opposite pole" begin
    r = BW(m=2.1, Γ=0.002)
    p = xDDPhaseSpace.pole_position(r)
    @test Jᴵ(p, r) ≈ inv(2im*r.m*r.Γ)
    @test Jᴵᴵ(conj(p), r) ≈ inv(-2im*r.m*r.Γ)
end

@testset "Physical S-wave width" begin
    r = BW_Swave(m=2.1, g=0.11, ma=1.8, mb=0.15)
    for σ in (1.96^2, r.m^2, 2.3^2)
        width = r.g^2 * sqrt(xDDPhaseSpace.λ(σ, r.ma^2, r.mb^2)) / σ
        @test Jᴵ(σ, r) ≈ inv(r.m^2 - σ + im*width)
        @test Jᴵᴵ(σ, r) ≈ inv(r.m^2 - σ - im*width)
    end
end

@testset "Analytic line-shape partners" begin
    for r in (
        BW(m = 2.1, Γ = 0.002),
        BW_norm(m = 2.1, Γ = 0.002, n = 0.8),
        (m = 2.1, Γ = 0.002),
        BW_Swave(m = 2.1, g = 0.11, ma = 1.8, mb = 0.15),
    )
        p = pole_position(r)
        @test imag(p) < 0
        @test Jᴵ(p, r) ≈ conj(Jᴵᴵ(conj(p), r))
        @test isfinite(Jᴵ(p, r)) && !iszero(Jᴵ(p, r))
        @test Jᴵ(4.4, r) ≈ conj(Jᴵᴵ(4.4, r))
        h = 1e-6
        @test h * (Jᴵᴵ(p+h, r) - Jᴵᴵ(p-h, r))/2 ≈ pole_residue(r) rtol=1e-8
        @test h * (Jᴵ(conj(p)+h, r) - Jᴵ(conj(p)-h, r))/2 ≈ conj(pole_residue(r)) rtol=1e-8
    end
    @test isnothing(pole_position(ZeroBW(m = 2.1, Γ = 0.002)))
end
