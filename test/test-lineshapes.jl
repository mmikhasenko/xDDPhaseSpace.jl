@testset "Finite BW partner at the opposite pole" begin
    r = BW(m=2.1, Γ=0.002)
    p = xDDPhaseSpace.pole_position(r)
    @test Jᴵ(p, r) ≈ inv(2im*r.m*r.Γ)
    @test Jᴵᴵ(conj(p), r) ≈ inv(-2im*r.m*r.Γ)
end
