# Figures and tables for the notes in Documentation/.
#
#   julia --project=examples Documentation/make_figures.jl

using TKE
using Plots
using Printf

const OUT = joinpath(@__DIR__, "figures")
mkpath(OUT)
gr()
default(lw = 2, framestyle = :box, legendfontsize = 7, guidefontsize = 9, titlefontsize = 10, dpi = 150)

run(p) = run_scm(p; verbose = false)
lastmean(r) = TKE.summary_table(r)

energy0(x) = TKE.energy(x.p, x.g, init_state(x.p, x.g)).E

# ------------------------------------------------------------------ reference run
ref = run(gabls1())

# evolution of the profiles
let x = ref
    pu = plot(xlabel = "wind speed [m/s]", ylabel = "z [m]", ylim = (0, 300), legend = :topleft)
    pv = plot(xlabel = "v [m/s]", ylim = (0, 300), legend = false)
    pt = plot(xlabel = "θ [K]", ylim = (0, 300), xlim = (262.5, 267.5), legend = false)
    pk = plot(xlabel = "TKE [m²/s²]", ylim = (0, 300), legend = false)
    for hr in 0:3:9
        s = x.hourly[hr]
        plot!(pu, hypot.(s.u, s.v), x.g.zc, label = "t = $hr h")
        plot!(pv, s.v, x.g.zc)
        plot!(pt, s.theta, x.g.zc)
        plot!(pk, s.k, x.g.zc)
    end
    savefig(plot(pu, pv, pt, pk, layout = (1, 4), size = (1200, 400)), joinpath(OUT, "evolution.png"))
end

# fluxes, budget terms and mixing length at 9 h
let x = ref, z = ref.g.zc, zf = ref.g.zf[1:end-1]
    p1 = plot(x.flux.tau[1:end-1] ./ x.flux.tau[1], zf, xlabel = "|τ|/u*²", ylabel = "z [m]", ylim = (0, 250), legend = false)
    p2 = plot(x.flux.wth[1:end-1], zf, xlabel = "<w'θ'> [K m/s]", ylim = (0, 250), legend = false)
    p3 = plot(xlabel = "TKE budget [m²/s³]", ylim = (0, 250), legend = :bottomright)
    plot!(p3, x.flux.Ps, z, label = "P_s")
    plot!(p3, x.flux.Pb, z, label = "P_b")
    plot!(p3, -x.flux.eps, z, label = "-ε")
    xlims!(p3, (-0.004, 0.004))
    p4 = plot(x.flux.lm, z, xlabel = "mixing length [m]", ylim = (0, 250), legend = false)
    savefig(plot(p1, p2, p3, p4, layout = (1, 4), size = (1200, 400)), joinpath(OUT, "fluxes.png"))
end

# time series
let x = ref, t = getfield.(ref.ts, :time_h)
    p1 = plot(t, getfield.(x.ts, :ustar), xlabel = "t [h]", ylabel = "u* [m/s]", ylim = (0.15, 0.45), legend = false)
    p2 = plot(t, getfield.(x.ts, :wth0), xlabel = "t [h]", ylabel = "<w'θ'>₀ [K m/s]", legend = false)
    p3 = plot(t, getfield.(x.ts, :h), xlabel = "t [h]", ylabel = "h [m]", ylim = (0, 250), legend = false)
    p4 = plot(t, getfield.(x.ts, :llj), xlabel = "t [h]", ylabel = "jet speed [m/s]", legend = false)
    savefig(plot(p1, p2, p3, p4, layout = (1, 4), size = (1200, 330)), joinpath(OUT, "timeseries.png"))
end

# energy budget
let
    runs = [("w = 1/2, explicit surface fluxes", run(gabls1(w_impl = 0.5, sfc_implicit = false))),
            ("w = 1, implicit surface fluxes", ref)]
    p1 = plot(xlabel = "t [h]", ylabel = "|residual| [J/m²]", yscale = :log10, legend = :bottomright,
              ylim = (1e-9, 1e-3), title = "E(t) - E(0) - W - Q - C")
    for (lab, x) in runs
        plot!(p1, getfield.(x.ts, :time_h), max.(abs.(getfield.(x.ts, :res)), 1e-12), label = lab)
    end
    x = ref
    t = getfield.(x.ts, :time_h)
    e0 = x.ts[1]
    p2 = plot(xlabel = "t [h]", ylabel = "J/m²", title = "budget terms", legend = :bottomleft)
    plot!(p2, t, getfield.(x.ts, :KE) .- e0.KE, label = "ΔKE")
    plot!(p2, t, getfield.(x.ts, :TKE) .- e0.TKE, label = "ΔTKE")
    plot!(p2, t, getfield.(x.ts, :H) .- e0.H, label = "Δ(c_p Π θ)")
    plot!(p2, t, getfield.(x.ts, :W), label = "W (geostrophic work)", ls = :dash)
    plot!(p2, t, getfield.(x.ts, :Q), label = "Q (surface heat flux)", ls = :dash)
    savefig(plot(p1, p2, layout = (1, 2), size = (1100, 400)), joinpath(OUT, "energy.png"))
    open(joinpath(OUT, "energy.tex"), "w") do io
        for (lab, x) in runs
            l = x.ts[end]
            @printf(io, "%s & %.0f & %.0f & %.0f & %.2f & %.1e \\\\\n", lab, l.E - energy0(x), l.W, l.Q, l.clip, l.res / l.Q)
        end
    end
end
# implicitness: w = 1/2 vs 1 at 1.5625 m
let
    rc = run(gabls1(nz = 256, w_impl = 0.5, sfc_implicit = false))
    rb = run(gabls1(nz = 256))
    p1 = plot(xlabel = "|τ|/u*²", ylabel = "z [m]", ylim = (0, 200), title = "stress at 9 h")
    p2 = plot(xlabel = "t [h]", ylabel = "h [m]", ylim = (0, 250), title = "boundary-layer depth", legend = false)
    for (lab, x) in (("w = 1/2, explicit surface fluxes", rc), ("w = 1, implicit surface fluxes", rb))
        plot!(p1, x.flux.tau[1:end-1] ./ x.flux.tau[1], x.g.zf[1:end-1], label = lab)
        plot!(p2, getfield.(x.ts, :time_h), getfield.(x.ts, :h))
    end
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 400)), joinpath(OUT, "implicitness.png"))
end

# resolution and closure constants
nzs = (32, 64, 128, 256, 512)
sets = [("c_k = 0.4, c_ε = 0.7", NamedTuple()),
        ("c_k = 0.888, c_ε = 0.7", (c_k = 0.7^(1 / 3),)),
        ("c_k = 0.548, c_ε = 0.164", (c_k = 0.5477, c_eps = 0.1643))]
res = Dict(lab => [run(gabls1(; nz, kw...)) for nz in nzs] for (lab, kw) in sets)
open(joinpath(OUT, "resolution.tex"), "w") do io
    for (lab, _) in sets, (i, nz) in enumerate(nzs)
        s = lastmean(res[lab][i])
        lab_tex = replace(lab, "ε" => "\\varepsilon", "c_k" => "c_k", "c_" => "c_")
        @printf(io, "%s & %.4g & %.3f & %.4f & %.0f & %.2f & %.0f \\\\\n", i == 1 ? "\$" * lab_tex * "\$" : "",
                400 / nz, s.ustar, s.wth0, s.h, s.llj, s.z_llj)
    end
end
let
    p1 = plot(xlabel = "Δz [m]", ylabel = "u* [m/s]", xscale = :log2, legend = :bottomright)
    p2 = plot(xlabel = "Δz [m]", ylabel = "h [m]", xscale = :log2, legend = false)
    for (lab, _) in sets
        dz = [400 / nz for nz in nzs]
        plot!(p1, dz, [lastmean(x).ustar for x in res[lab]], marker = :o, label = lab)
        plot!(p2, dz, [lastmean(x).h for x in res[lab]], marker = :o)
    end
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 380)), joinpath(OUT, "resolution.png"))
    pu = plot(xlabel = "wind speed [m/s]", ylabel = "z [m]", ylim = (0, 350), legend = :topleft)
    pt = plot(xlabel = "θ [K]", ylim = (0, 350), legend = false)
    pk = plot(xlabel = "TKE [m²/s²]", ylim = (0, 350), legend = false)
    ph = plot(xlabel = "<w'θ'> [K m/s]", ylim = (0, 350), legend = false)
    for (lab, _) in sets
        x = res[lab][2]
        plot!(pu, hypot.(x.state.u, x.state.v), x.g.zc, label = lab)
        plot!(pt, x.state.theta, x.g.zc)
        plot!(pk, x.state.k, x.g.zc)
        plot!(ph, x.flux.wth[1:end-1], x.g.zf[1:end-1])
    end
    savefig(plot(pu, pt, pk, ph, layout = (1, 4), size = (1200, 400)), joinpath(OUT, "constants.png"))
end

# time step
open(joinpath(OUT, "timestep.tex"), "w") do io
    for nz in (64, 1024), dt in (1.0, 10.0, 60.0)
        s = lastmean(run(gabls1(; nz, dt)))
        @printf(io, "%.4g & %g & %.4f & %.5f & %.1f \\\\\n", 400 / nz, dt, s.ustar, s.wth0, s.h)
    end
end

# reference summary
open(joinpath(OUT, "reference.tex"), "w") do io
    s = lastmean(ref)
    @printf(io, "%.3f & %.4f & %.0f & %.2f & %.0f & %.2f & %.1f \\\\\n", s.ustar, s.wth0, s.h, s.llj, s.z_llj, s.theta1, s.turning)
end
println("done")
