# Run in an environment containing this checkout, Plots and LaTeXStrings.
using xDDPhaseSpace, Plots, LaTeXStrings
theme(:boxed)
default(
    legendfontsize = 11,
    guidefontsize = 14,
    tickfontsize = 11,
    titlefontsize = 14,
    fontfamily = "Computer Modern",
    linewidth = 2.5,
    margin = 6Plots.mm,
)
r = BW(m = 2.0102558, Γ = 83.4e-6)
d = πDD((m1 = 0.13957039, m2 = 1.86483, m3 = 1.86483), r, r)
sb = first(branch_points(d))^2
n = 128
path = [sb + 7e-5*cispi(2*(j+0.25)/n) for j = 0:2n]
# Use the fixed downward ray in the mass plane. Each time the path crosses
# it, exchange the two values at the same coordinate.
masses = sqrt.(path)
threshold = first(branch_points(d))
function reconstruct(d, masses, threshold)
    adjacent = false
    previous = first(masses) - threshold
    values = ComplexF64[]
    for m in masses
        z = m - threshold
        if (real(previous) < 0) != (real(z) < 0)
            fraction = real(previous) / real(previous-z)
            if imag(previous + fraction*(z-previous)) < 0
                adjacent = !adjacent
            end
        end
        base = ρ_thr(d, m)
        push!(values, adjacent ? base + discontinuity(d, m) : base)
        previous = z
    end
    values
end
v = reconstruct(d, masses, threshold)
transported = continue_density(d, path)
@assert all(isapprox.(v, transported; rtol=1e-7))
println("Maximum reconstruction error: ", maximum(abs.(v .- transported)))
println("Start, one turn, two turns: ", v[[1, n+1, end]])
a = plot(;
    title = "Two turns around the threshold",
    aspect_ratio = :equal,
    xlabel = L"10^6\,\mathrm{Re}(s-s_b)\ [\mathrm{GeV}^2]",
    ylabel = L"10^6\,\mathrm{Im}(s-s_b)\ [\mathrm{GeV}^2]",
    xlims = (-90, 90),
    ylims = (-90, 90),
    legend = false,
)
w = 1e6 .* (path .- sb)
cut = 1e6 .* ((threshold .- im .* range(0, 1.15e-5, length=64)).^2 .- sb)
plot!(a, real.(cut), imag.(cut), color = :gray, linestyle = :dash)
annotate!(a, 18, -50, text("cut", 12))
plot!(a, real.(w), imag.(w), color = "#235C90")
scatter!(a, [0], [0], marker = :xcross, ms = 7, color = :black)
scatter!(a, [real(w[1])], [imag(w[1])], ms = 5, color = "#235C90")
annotate!(a, 0, 13, text(L"s_b", 13))
b = plot(;
    title = "Density returns after two turns",
    xlabel = L"10^5\,\mathrm{Re}\,\widehat{\rho}",
    ylabel = L"10^5\,\mathrm{Im}\,\widehat{\rho}",
    legend = :topright,
    xlims = (1.9, 5.7),
    ylims = (-5.4, -1.2),
)
for (idx, label, color) in
    ((1:(n+1), "First turn", "#235C90"), ((n+1):(2n+1), "Second turn", "#B44A25"))
    u = 1e5 .* v[idx]
    plot!(b, real.(u), imag.(u); label = label, color = color)
    scatter!(b, [real(first(u))], [imag(first(u))]; label = "", color = color, ms = 5)
end
# Show where the reference hook jumps and how adding the discontinuity
# restores the continuous value through both crossings.
turns = ((0:2n) .+ 0.25) ./ n
c = plot(; xlabel="Turns", ylabel=L"10^5\,\mathrm{Re}\,\widehat{\rho}",
    xlims=(0,2.01), ylims=(1.9,6.1), legend=:bottomleft, xticks=0:0.25:2)
vline!(c,[0.75,1.75],color=:gray,linestyle=:dot,label="")
plot!(c,turns,1e5 .* real.(ρ_thr.(Ref(d),masses)),color=:gray,linestyle=:dash,
    label="Reference hook")
for (idx,color) in ((1:n+1,"#235C90"),(n+1:2n+1,"#B44A25"))
    plot!(c,turns[idx],1e5 .* real.(v[idx]),color=color,label="")
end
mktempdir() do dir
    pdf = joinpath(dir, "two-turns.pdf")
    savefig(plot(a, b, c; layout = @layout([a b; c{0.35h}]), size = (1150, 810)), pdf)
    # Poppler preserves the typeset labels at the final resolution.
    stem = joinpath(@__DIR__, "two-turns")
    run(`pdftoppm -scale-to 1500 -singlefile -png $pdf $stem`)
end
