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
v = continue_density(d, path)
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
mktempdir() do dir
    pdf = joinpath(dir, "two-turns.pdf")
    savefig(plot(a, b; size = (1150, 510)), pdf)
    # Poppler preserves the typeset labels at the final resolution.
    stem = joinpath(@__DIR__, "two-turns")
    run(`pdftoppm -scale-to 1150 -singlefile -png $pdf $stem`)
end
