using Test, xDDPhaseSpace, QuadGK
const PS = xDDPhaseSpace
include("transport-reference.jl")
include("distinct-branches.jl")

@testset "Transported Dalitz contours" begin
    ms = (m1 = 0.13957039, m2 = 1.86483, m3 = 1.86483)
    r = BW(m = 2.0102558, Γ = 83.4e-6)
    d = πDD(ms, r, r)
    m0 = r.m + ms.m3
    m = m0 + 0.0005 - 0.001im
    t = PS._topology(first(PS._pairs(d)))
    @testset "Real tables and direct continuation" begin
        cutoff = m0 + 0.001
        step = (cutoff - sum(ms))/8
        coarse = interpolated(d, cutoff; mstep=step)
        fine = interpolated(d, cutoff; mstep=step/2)
        x = sum(ms) + 6.5step
        @test masses(coarse) == ms
        @test branch_points(coarse) == branch_points(d)
        @test ρ_thr(fine, x) ≈ ρ_thr(d, x) rtol=1e-6
        @test !isapprox(ρ_thr(coarse, x), ρ_thr(d, x); rtol=1e-5)
        @test ρ_thr(coarse, cutoff) ≈ ρ_thr(d, cutoff)
        above = cutoff + 0.002
        @test ρ_thr(coarse, above) ≈ coarse.cutoffratio * ρ_tb(d, above)
        for z in (complex(x), complex(above), m)
            direct = ρ_thr(d, z; rtol=1e-5)
            @test ρ_thr(coarse, z; rtol=1e-5) == ρ_thr(fine, z; rtol=1e-5) == direct
        end
        @test ρ_thr(coarse, complex(x); rtol=1e-5) == ρ_thr(d, x; rtol=1e-5)
        @test discontinuity(coarse, m) == discontinuity(d, m)
        @test discontinuity(fine, m, first(branch_points(d))) == discontinuity(d, m)
        @test_throws ArgumentError ρ_thr(d, x; rtol=0)
        @test_throws ArgumentError ρ_thr(coarse, m; rtol=NaN)
    end

    @testset "Separated cubature and hook deformations" begin
        # Independent reference from separated two-dimensional cubature.
        ref = (2.82470967 - 1.70904965im)*1e-4
        @test ρ_thr(d, m) ≈ ref rtol=2e-7
        @test ρ_thr(d, conj(m)) ≈ conj(ref) rtol=2e-7
        for δ in (0.0006, 0.001, 0.0015)
            @test 2*PS._hook(t, m, 1e-8; corner = r.m+δ) ≈ ref rtol=2e-7
        end
    end

    @testset "Two crossings with zero net winding" begin
        # Compare winding with independent directed segment crossings. The last
        # hook crosses twice, so checking just the final winding misses the error.
        a = complex(r.m+0.0015)
        b = m-ms.m3
        winding = Int[]
        previous = 0.0
        count = 0
        for (from, to) in ((complex(ms.m1+ms.m2), a), (a, b))
            xs, angles = PS._phase_table(t, m^2, from, to)
            angles .+= 2π*round((previous-first(angles))/(2π))
            previous = last(angles)
            for (x, θ) in zip(xs[2:(end-1)], angles[2:(end-1)])
                l, h = PS._bounds(t, m^2, from+x*(to-from))
                push!(winding, round(Int, (θ-angle((h-t.upper)/(l-t.upper)))/(2π)))
            end
            positions = map(range(1e-8, 1-1e-8, length = 2001)) do x
                l, h = PS._bounds(t, m^2, from+x*(to-from))
                (t.upper-l)/(h-l)
            end
            for (y1, y2) in zip(positions, positions[2:end])
                if imag(y1)*imag(y2)<0 && 0<real(y1)<1
                    count += 1
                end
            end
        end
        @test count == 2
        @test maximum(abs, winding) == 1
        @test sum(abs, diff(winding)) == 2
        @test first(winding) == last(winding) == 0
        @test_throws DomainError PS._hook(
            t,
            m,
            1e-7;
            corner = real(sqrt(t.p)) +
                     (real(b)-real(sqrt(t.p)))*imag(sqrt(t.p))/(imag(sqrt(t.p))-imag(b)),
        )
    end

    @testset "Outer pole and rim orientation" begin
        # Replacing the hook by a straight segment changes the enclosed pole
        # only in the deeper example.
        for z in (m0+0.0005-0.00004im, m)
            straight = PS._integrate_hook(t, z, [complex(ms.m1+ms.m2), z-ms.m3], 1e-8)
            correction = z == m ? PS._cycle(t, z, 1e-8) : 0
            @test straight-correction ≈ PS._hook(t, z, 1e-8) rtol=1e-7
        end
        @test_throws ArgumentError ρ_thr(d, m; rtol = 0)
        # Same mass, distinct deformations around the outer pole.
        bp = first(branch_points(d))
        z = real(bp) - 0.001im
        right = PS._hook(t, z, 1e-8; corner = r.m+0.0006)
        left = PS._hook(t, z, 1e-8; corner = r.m-0.0006)
        jump = -discontinuity(d, z)
        @test 2*(right-left) ≈ jump rtol=1e-7
        @test jump ≈ (2.25159157071-2.12049694945im)*1e-4 rtol=1e-7
        @test_throws ArgumentError discontinuity(d, m; rtol=Inf)
        @test_throws DomainError transport_reference(d, [bp^2])
        @test_throws DomainError transport_reference(d, [bp^2-5e-5, bp^2+5e-5])
        @test_throws ArgumentError transport_reference(d, [m^2]; rtol=Inf)
        @test_throws ArgumentError transport_reference(d, [m^2, conj(m)^2])
    end

    @testset "Two turns with $(typeof(shape))" for shape in (
        r,
        BW_Swave(m = r.m, g = 0.047, ma = ms.m1, mb = ms.m2),
    )
        ch = πDD(ms, shape, shape)
        center = first(branch_points(ch))
        @test ρ_thr(ch, real(m)-1e-10im) ≈ ρ_thr(ch, real(m)) rtol=3e-5
        zcut = center-1e-5im
        Δ = -discontinuity(ch, zcut)
        @test ρ_thr(ch, zcut+1e-10)-ρ_thr(ch, zcut-1e-10) ≈ Δ rtol=1e-5
        @test -discontinuity(ch, conj(zcut)) ≈ conj(Δ)
        # Approach each rim from the adjacent sheet, starting on the other
        # side of the ray. Crossing back must reverse the jump.
        rims = [(zcut+1e-10)^2, (zcut-1e-10)^2]
        opposite = last(transport_reference(ch,reverse(rims))) - last(transport_reference(ch,rims))
        @test opposite ≈ -Δ rtol=1e-5
        @test discontinuity(ch, center-4e-9im)/discontinuity(ch, center-1e-9im) ≈ 2 rtol=1e-4
        # The path is sampled in s. Test analyticity on the double cover by
        # checking that negative Fourier modes vanish, including at the seam.
        n = 32
        path = [center^2 + 7e-5*cispi(2*(j+0.25)/n) for j = 0:2n]
        vals = transport_reference(ch, path)
        # Reconstruct both turns point by point, switching at the downward
        # ray. The second turn uses the complementary choice at every point.
        for j in 1:n
            mass = sqrt(path[j])
            base = ρ_thr(ch, mass)
            δ = discontinuity(ch, mass)
            crossed = (j-1+0.25)/n > 0.75
            @test vals[j] ≈ (crossed ? base+δ : base) rtol=1e-7
            @test vals[j+n] ≈ (crossed ? base : base+δ) rtol=1e-7
        end
        @test discontinuity(ch, zcut+1e-10) ≈ -Δ rtol=1e-5
        @test discontinuity(ch, zcut-1e-10) ≈ Δ rtol=1e-5
        @test discontinuity(ch, center) == 0
        @test vals[1] ≈ ρ_thr(ch, sqrt(path[1]))
        @test abs(vals[n+1]-vals[1]) > 0.1abs(vals[1])
        @test vals[end] ≈ vals[1] rtol=1e-8
        @test transport_reference(ch, conj.(path)) ≈ conj.(vals)
        @test transport_reference(ch, path[1:2:end]) ≈ vals[1:2:end] rtol=1e-7
        @test transport_reference(ch, reverse(path)) ≈ reverse(vals) rtol=1e-7
        for k = 1:4
            @test abs(sum(vals[j+1]*cispi(k*j/n) for j = 0:(2n-1))) < 1e-6*sum(abs, vals)
        end
        control = [center^2 + 1e-4 + 2e-5*cispi(j/4) for j = 0:8]
        @test last(transport_reference(ch, control)) ≈ ρ_thr(ch, sqrt(first(control)))
    end

    @testset "Distinct and inactive resonances" begin
        neutral = BW(m = 2.00685, Γ = 55.2e-6)
        ms0 = (m1 = 0.1349768, m2 = 1.86965, m3 = ms.m3)
        for ch in (
            πDD(ms0, BW_norm(m=r.m, Γ=r.Γ, n=1.7),
                BW_Swave(m=neutral.m, g=0.047, ma=ms0.m1, mb=ms0.m3)),
            πDD(ms0, r, neutral),
            γDD((m1 = 0.0, m2 = 1.86965, m3 = ms.m3), r, neutral, 2.3, -0.8),
        )
            @test ρ_thr(ch, real(m)-1e-10im) ≈ ρ_thr(ch, real(m)) rtol=3e-5
            @test ρ_thr(ch, conj(m)) ≈ conj(ρ_thr(ch, m))
            @test_throws ArgumentError discontinuity(ch, m)
            @test_throws ArgumentError discontinuity(ch, m, 1.0)
            check_branches(ch)
        end

        # The upper pole of pair 12 projects through the outgoing real leg
        # near the second threshold. A direct diagonal stays on the physical
        # side of that projection and to the left of the outer pole.
        ch = πDD(ms0, r, neutral)
        t13 = PS._topology(last(PS._pairs(ch)))
        z = last(branch_points(ch)) - 1e-6 - 1e-5im
        start, stop = complex(ms0.m1+ms0.m3), z-ms0.m2
        @test_throws DomainError PS._hook(t13, z, 1e-8; corner=real(stop))
        diagonal = PS._integrate_hook(t13, z, [start, stop], 1e-8)
        @test PS._hook(t13, z, 1e-8) ≈ diagonal rtol=1e-7

        absent = ZeroBW(m=r.m, Γ=r.Γ)
        for single in (πDD(ms0, absent, neutral), πDD(ms0, r, absent))
            b = only(filter(!isnothing, branch_points(single)))
            @test discontinuity(single, m) ≈ discontinuity(single, m, b)
        end
        @test_throws ArgumentError discontinuity(πDD(ms0, absent, absent), m)
    end

end
