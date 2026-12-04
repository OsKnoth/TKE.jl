# GABLS1 runs and figures for the documentation.
#
#   julia --project=examples examples/gabls1.jl [outdir]
#
# Writes PNG figures, CSV files and a Markdown table of last-hour averages to `outdir`
# (default docs/src/assets).

using TKE
using Plots
using Printf

const OUT = length(ARGS) > 0 ? ARGS[1] : joinpath(@__DIR__, "..", "docs", "src", "assets")
mkpath(OUT)
gr()
default(lw = 2, framestyle = :box, legendfontsize = 7, guidefontsize = 9, titlefontsize = 10, dpi = 110)

run(name, p) = (println(name); r = run_scm(p; verbose = false); (; name, r))

# ------------------------------------------------------------------------------------------
runs = [run("original v2 (800 m, 5 m, CN, explicit surface)", gabls1_v2()),
        run("v2 scheme, GABLS1 set-up (400 m, 6.25 m)", gabls1(scheme = :v2)),
        run("consistent, CN, explicit surface", gabls1(w_impl = 0.5, sfc_implicit = false)),
        run("consistent, BE, implicit surface (default)", gabls1())]

# summary table
function table(io, runs)
    println(io, "| run | u* [m/s] | <w'θ'>₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] | turning [°] | energy residual / heat input |")
    println(io, "|:--|--:|--:|--:|--:|--:|--:|--:|--:|")
    for x in runs
        s = TKE.summary_table(x.r)
        @printf(io, "| %s | %.3f | %.4f | %.0f | %.2f | %.0f | %.2f | %.1f | %.1e |\n", x.name, s.ustar, s.wth0,
                s.h, s.llj, s.z_llj, s.theta1, s.turning, s.res_rel)
    end
end
open(io -> table(io, runs), joinpath(OUT, "table_schemes.md"), "w")

for x in runs
    tag = replace(lowercase(first(split(x.name, " ("))), r"[^a-z0-9]+" => "_")
    write_profiles(joinpath(OUT, "profiles_$(tag).csv"), x.r)
    write_timeseries(joinpath(OUT, "timeseries_$(tag).csv"), x.r)
end

# ------------------------------------------------------------------------------------------
# Profiles at 9 h and time series: original vs consistent
function profiles_plot(sel; zmax = 300.0, file)
    pu = plot(xlabel = "wind speed [m/s]", ylabel = "z [m]", ylim = (0, zmax), legend = :topleft)
    pd = plot(xlabel = "v [m/s]", ylim = (0, zmax), legend = false)
    pt = plot(xlabel = "θ [K]", ylim = (0, zmax), legend = false)
    pk = plot(xlabel = "TKE [m²/s²]", ylim = (0, zmax), legend = false)
    ps = plot(xlabel = "|τ|/u*²", ylabel = "z [m]", ylim = (0, zmax), legend = false)
    ph = plot(xlabel = "<w'θ'> [K m/s]", ylim = (0, zmax), legend = false)
    for x in sel
        r = x.r
        z = r.g.zc
        plot!(pu, hypot.(r.state.u, r.state.v), z, label = x.name)
        plot!(pd, r.state.v, z)
        plot!(pt, r.state.theta, z)
        plot!(pk, r.state.k, z)
        plot!(ps, r.flux.tau[1:end-1] ./ r.flux.tau[1], r.g.zf[1:end-1])
        plot!(ph, r.flux.wth[1:end-1], r.g.zf[1:end-1])
    end
    savefig(plot(pu, pd, pt, pk, ps, ph, layout = (2, 3), size = (1100, 720)), joinpath(OUT, file))
end
profiles_plot(runs; file = "profiles_schemes.png")

function series_plot(sel; file)
    pl = [plot(xlabel = "t [h]", ylabel = l, legend = (i == 1 ? :topright : false))
          for (i, l) in enumerate(["u* [m/s]", "<w'θ'>₀ [K m/s]", "h [m]", "jet speed [m/s]"])]
    for x in sel
        t = getfield.(x.r.ts, :time_h)
        plot!(pl[1], t, getfield.(x.r.ts, :ustar), label = x.name, ylim = (0.15, 0.45))
        plot!(pl[2], t, getfield.(x.r.ts, :wth0))
        plot!(pl[3], t, getfield.(x.r.ts, :h), ylim = (0, 400))
        plot!(pl[4], t, getfield.(x.r.ts, :llj))
    end
    savefig(plot(pl..., layout = (2, 2), size = (1000, 650)), joinpath(OUT, file))
end
series_plot(runs; file = "timeseries_schemes.png")

# Energy budget
let
    p1 = plot(xlabel = "t [h]", ylabel = "|residual| [J/m²]", yscale = :log10, legend = :right,
              title = "E(t) - E(0) - W_geo - Q_sfc - clip")
    for x in runs
        t = getfield.(x.r.ts, :time_h)
        plot!(p1, t, max.(abs.(getfield.(x.r.ts, :res)), 1e-12), label = x.name)
    end
    x = runs[end].r
    t = getfield.(x.ts, :time_h)
    e0 = x.ts[1]
    p2 = plot(xlabel = "t [h]", ylabel = "J/m²", title = "budget terms (default run)", legend = :bottomleft)
    plot!(p2, t, getfield.(x.ts, :KE) .- e0.KE, label = "ΔKE")
    plot!(p2, t, getfield.(x.ts, :TKE) .- e0.TKE, label = "ΔTKE")
    plot!(p2, t, getfield.(x.ts, :H) .- e0.H, label = "Δ(c_p Π θ)")
    plot!(p2, t, getfield.(x.ts, :W), label = "work of ∇p_geo", ls = :dash)
    plot!(p2, t, getfield.(x.ts, :Q), label = "surface heat input", ls = :dash)
    savefig(plot(p1, p2, layout = (1, 2), size = (1100, 420)), joinpath(OUT, "energy_budget.png"))
end

# ------------------------------------------------------------------------------------------
# Crank–Nicolson ringing at 1.5625 m
let
    rc = run("CN, explicit surface, dz = 1.5625 m", gabls1(nz = 256, w_impl = 0.5, sfc_implicit = false))
    rb = run("BE, implicit surface, dz = 1.5625 m", gabls1(nz = 256))
    p1 = plot(xlabel = "|τ|/u*²", ylabel = "z [m]", ylim = (0, 200), title = "stress at 9 h")
    p2 = plot(xlabel = "t [h]", ylabel = "h [m]", ylim = (0, 250), title = "boundary-layer depth", legend = false)
    for x in (rc, rb)
        plot!(p1, x.r.flux.tau[1:end-1] ./ x.r.flux.tau[1], x.r.g.zf[1:end-1], label = x.name)
        plot!(p2, getfield.(x.r.ts, :time_h), getfield.(x.r.ts, :h))
    end
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 420)), joinpath(OUT, "ringing.png"))
end

# ------------------------------------------------------------------------------------------
# Resolution study: original constants vs log-law consistent constants (c_k³ = c_ε)
nzs = (32, 64, 128, 256, 512)
const_sets = [("c_k = 0.4, c_ε = 0.7 (v2)", NamedTuple()),
              ("c_k = 0.888, c_ε = 0.7 (c_k³ = c_ε)", (c_k = 0.7^(1 / 3),)),
              ("c_k = 0.548, c_ε = 0.164 (k–ε, c_μ = 0.09)", (c_k = 0.5477, c_eps = 0.1643))]
res = Dict{String,Vector}()
open(joinpath(OUT, "table_resolution.md"), "w") do io
    println(io, "| constants | Δz [m] | u* [m/s] | <w'θ'>₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] |")
    println(io, "|:--|--:|--:|--:|--:|--:|--:|--:|")
    for (lab, kw) in const_sets
        res[lab] = []
        for nz in nzs
            x = run("$lab, dz = $(400 / nz)", gabls1(; nz, kw...))
            push!(res[lab], x)
            s = TKE.summary_table(x.r)
            @printf(io, "| %s | %.3f | %.3f | %.4f | %.0f | %.2f | %.0f | %.2f |\n", lab, 400 / nz, s.ustar, s.wth0,
                    s.h, s.llj, s.z_llj, s.theta1)
        end
    end
end
let
    p1 = plot(xlabel = "Δz [m]", ylabel = "u* [m/s]", xscale = :log2, legend = :bottomright)
    p2 = plot(xlabel = "Δz [m]", ylabel = "h [m]", xscale = :log2, legend = false)
    for (lab, _) in const_sets
        dz = [400 / nz for nz in nzs]
        plot!(p1, dz, [TKE.summary_table(x.r).ustar for x in res[lab]], marker = :o, label = lab)
        plot!(p2, dz, [TKE.summary_table(x.r).h for x in res[lab]], marker = :o)
    end
    hspan!(p2, [150, 200], alpha = 0.12, color = :gray, label = "")
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 400)), joinpath(OUT, "resolution.png"))
    sel = [(; name = "Δz = $(round(400 / nzs[i], digits = 3)) m", r = res[const_sets[1][1]][i].r) for i in eachindex(nzs)]
    profiles_plot(sel; file = "resolution_profiles.png")
    sel = [(; name = lab, r = res[lab][2].r) for (lab, _) in const_sets]
    profiles_plot(sel; zmax = 400.0, file = "constants_profiles.png")
end

# hourly evolution of the default run
let
    x = runs[end].r
    pu = plot(xlabel = "wind speed [m/s]", ylabel = "z [m]", ylim = (0, 300), legend = :topleft)
    pt = plot(xlabel = "θ [K]", ylim = (0, 300), legend = false)
    pk = plot(xlabel = "TKE [m²/s²]", ylim = (0, 300), legend = false)
    for hr in 0:3:9
        s = x.hourly[hr]
        plot!(pu, hypot.(s.u, s.v), x.g.zc, label = "t = $hr h")
        plot!(pt, s.theta, x.g.zc)
        plot!(pk, s.k, x.g.zc)
    end
    savefig(plot(pu, pt, pk, layout = (1, 3), size = (1100, 420)), joinpath(OUT, "evolution_default.png"))
end
println("figures and tables in ", OUT)
