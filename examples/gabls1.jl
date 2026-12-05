# GABLS1 with TKE.jl: run, last-hour means, CSV output and a figure of the profiles.
#
#   julia --project=examples examples/gabls1.jl [outdir] [keps|mixing_length]

using TKE
using Plots

out = length(ARGS) > 0 ? ARGS[1] : "."
closure = length(ARGS) > 1 ? Symbol(ARGS[2]) : :keps
mkpath(out)

r = run_scm(gabls1(; closure))             # 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
println(TKE.summary_table(r))
write_profiles(joinpath(out, "gabls1_profiles.csv"), r)
write_timeseries(joinpath(out, "gabls1_timeseries.csv"), r)

pl = plot(layout = (1, 3), size = (1000, 380), legend = :topleft)
for hr in 0:3:9
    s, z = r.hourly[hr], r.zhour[hr]          # the layers move with the hydrostatic column
    plot!(pl[1], hypot.(s.u, s.v), z, label = "t = $hr h", xlabel = "wind speed [m/s]", ylabel = "z [m]")
    plot!(pl[2], s.theta, z, label = "", xlabel = "θ [K]")
    plot!(pl[3], s.k, z, label = "", xlabel = "TKE [m²/s²]")
end
savefig(pl, joinpath(out, "gabls1_profiles.png"))
