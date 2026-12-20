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
