@testset "Analytic line-shape partners" begin
    for r in (
        BW(m = 2.1, Γ = 0.002),
        BW_norm(m = 2.1, Γ = 0.002, n = 0.8),
        (m = 2.1, Γ = 0.002),
        BW_Swave(m = 2.1, g = 0.11, ma = 1.8, mb = 0.15),
    )
        p = xDDPhaseSpace.pole_position(r)
        @test imag(p) < 0
        @test Jᴵ(p, r) ≈ conj(Jᴵᴵ(conj(p), r))
        @test isfinite(Jᴵ(p, r)) && !iszero(Jᴵ(p, r))
        @test Jᴵ(4.4, r) ≈ conj(Jᴵᴵ(4.4, r))
        h = 1e-6
        @test h * (Jᴵᴵ(p+h, r) - Jᴵᴵ(p-h, r))/2 ≈ pole_residue(r) rtol=1e-8
        @test h * (Jᴵ(conj(p)+h, r) - Jᴵ(conj(p)-h, r))/2 ≈ conj(pole_residue(r)) rtol=1e-8
    end
    @test isnothing(xDDPhaseSpace.pole_position(ZeroBW(m = 2.1, Γ = 0.002)))
end
