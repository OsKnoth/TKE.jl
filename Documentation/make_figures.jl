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
energy0(x) = TKE.energy(x.p, Grid(x.p), init_state(x.p, Grid(x.p)))

# ------------------------------------------------------------------ reference runs
ref = run(gabls1())                              # k–ε
mlr = run(gabls1(closure = :mixing_length))      # mixing length

# evolution of the profiles (k–ε)
let x = ref
    pu = plot(xlabel = "wind speed [m/s]", ylabel = "z [m]", ylim = (0, 320), legend = :topleft)
    pv = plot(xlabel = "v [m/s]", ylim = (0, 320), legend = false)
    pt = plot(xlabel = "θ [K]", ylim = (0, 320), xlim = (262.5, 268.5), legend = false)
    pk = plot(xlabel = "TKE [m²/s²]", ylim = (0, 320), legend = false)
    for hr in 0:3:9
        s, z = x.hourly[hr], x.zhour[hr]
        plot!(pu, hypot.(s.u, s.v), z, label = "t = $hr h")
        plot!(pv, s.v, z)
        plot!(pt, s.theta, z)
        plot!(pk, s.k, z)
    end
    savefig(plot(pu, pv, pt, pk, layout = (1, 4), size = (1200, 400)), joinpath(OUT, "evolution.png"))
end

# fluxes, budget terms and length scale at 9 h (k–ε)
let x = ref, z = ref.g.zc, zf = ref.g.zf[1:end-1]
    p1 = plot(x.flux.tau[1:end-1] ./ x.flux.tau[1], zf, xlabel = "|τ|/u*²", ylabel = "z [m]", ylim = (0, 300), legend = false)
    p2 = plot(x.flux.wth[1:end-1], zf, xlabel = "<w'θ'> [K m/s]", ylim = (0, 300), legend = false)
    p3 = plot(xlabel = "TKE budget [m²/s³]", ylim = (0, 300), legend = :bottomright)
    plot!(p3, x.flux.Ps, z, label = "P_s")
    plot!(p3, x.flux.Pb, z, label = "P_b")
    plot!(p3, -x.flux.eps, z, label = "-ε")
    xlims!(p3, (-0.004, 0.004))
    p4 = plot(x.flux.lm, z, xlabel = "length scale C_μ^(3/4) k^(3/2)/ε [m]", ylim = (0, 300), legend = false)
    savefig(plot(p1, p2, p3, p4, layout = (1, 4), size = (1200, 400)), joinpath(OUT, "fluxes.png"))
end

# time series, both closures
let
    p1 = plot(xlabel = "t [h]", ylabel = "u* [m/s]", ylim = (0.15, 0.45), legend = :bottomright)
    p2 = plot(xlabel = "t [h]", ylabel = "<w'θ'>₀ [K m/s]", legend = false)
    p3 = plot(xlabel = "t [h]", ylabel = "h [m]", ylim = (0, 300), legend = false)
    p4 = plot(xlabel = "t [h]", ylabel = "jet speed [m/s]", legend = false)
    for (lab, x) in (("k–ε", ref), ("mixing length", mlr))
        t = getfield.(x.ts, :time_h)
        plot!(p1, t, getfield.(x.ts, :ustar), label = lab)
        plot!(p2, t, getfield.(x.ts, :wth0))
        plot!(p3, t, getfield.(x.ts, :h))
        plot!(p4, t, getfield.(x.ts, :llj))
    end
    savefig(plot(p1, p2, p3, p4, layout = (1, 4), size = (1200, 330)), joinpath(OUT, "timeseries.png"))
end

# energy budget
let
    runs = [("k–ε, w = 1/2, explicit surface fluxes", run(gabls1(w_impl = 0.5, sfc_implicit = :explicit))),
            ("k–ε, w = 1, implicit surface fluxes", ref),
            ("mixing length, w = 1, implicit surface fluxes", mlr)]
    p1 = plot(xlabel = "t [h]", ylabel = "|residual| [J/m²]", yscale = :log10, legend = :bottomright,
              ylim = (1e-9, 1e-3), title = "E(t) - E(0) - W - Q - C")
    for (lab, x) in runs
        plot!(p1, getfield.(x.ts, :time_h), max.(abs.(getfield.(x.ts, :res)), 1e-12), label = lab)
    end
    x = ref
    t = getfield.(x.ts, :time_h)
    e0 = energy0(x)
    p2 = plot(xlabel = "t [h]", ylabel = "J/m²", title = "budget terms", legend = :bottomleft)
    plot!(p2, t, getfield.(x.ts, :KE) .- e0.KE, label = "ΔKE")
    plot!(p2, t, getfield.(x.ts, :TKE) .- e0.TKE, label = "ΔTKE")
    plot!(p2, t, getfield.(x.ts, :IE) .- e0.IE, label = "ΔIE")
    plot!(p2, t, getfield.(x.ts, :PE) .+ getfield.(x.ts, :PW) .- e0.PE .- e0.PW, label = "Δ(PE + p_top z_top)")
    plot!(p2, t, getfield.(x.ts, :W), label = "W (geostrophic work)", ls = :dash)
    plot!(p2, t, getfield.(x.ts, :Q), label = "Q (surface heat flux)", ls = :dash)
    p3 = plot(t, getfield.(x.ts, :ztop) .- 400, xlabel = "t [h]", ylabel = "Δz_top [m]",
              title = "height of the column top", legend = false)
    savefig(plot(p1, p2, p3, layout = (1, 3), size = (1400, 400)), joinpath(OUT, "energy.png"))
    open(joinpath(OUT, "energy.tex"), "w") do io
        for (lab, x) in runs
            l = x.ts[end]
            e0 = energy0(x)
            labtex = replace(lab, "k–ε" => "\$k\$--\$\\varepsilon\$", "w = 1/2" => "\$w = 1/2\$", "w = 1," => "\$w = 1\$,",
                             "explicit surface fluxes" => "expl.", "implicit surface fluxes" => "impl.")
            @printf(io, "%s & %.0f & %.0f & %.0f & %.0f & %.0f & %.2f & %.1e \\\\\n", labtex, l.E - e0.E,
                    l.IE - e0.IE, l.PE + l.PW - e0.PE - e0.PW, l.W, l.Q, l.clip, l.res / l.Q)
        end
    end
end

# implicitness: w = 1/2 vs 1 at 1.5625 m (mixing length, where Crank–Nicolson rings)
let
    rc = run(gabls1(closure = :mixing_length, nz = 256, w_impl = 0.5, sfc_implicit = :explicit))
    rb = run(gabls1(closure = :mixing_length, nz = 256))
    p1 = plot(xlabel = "|τ|/u*²", ylabel = "z [m]", ylim = (0, 260), title = "stress at 9 h")
    p2 = plot(xlabel = "t [h]", ylabel = "h [m]", ylim = (0, 300), title = "boundary-layer depth", legend = false)
    for (lab, x) in (("w = 1/2, explicit surface fluxes", rc), ("w = 1, implicit surface fluxes", rb))
        plot!(p1, x.flux.tau[1:end-1] ./ x.flux.tau[1], x.g.zf[1:end-1], label = lab)
        plot!(p2, getfield.(x.ts, :time_h), getfield.(x.ts, :h))
    end
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 400)), joinpath(OUT, "implicitness.png"))
end

# surface fluxes: Jacobian versus frozen exchange coefficients at Δz = 0.78 m, Δt = 10 s (k–ε)
let
    rj = run(gabls1(nz = 512, dt_diag = 10.0))
    rf = run(gabls1(nz = 512, dt_diag = 10.0, sfc_implicit = :frozen))
    p1 = plot(xlabel = "t [h]", ylabel = "<w'θ'>₀ [K m/s]", title = "surface heat flux, last 20 min", legend = :bottomleft)
    p2 = plot(xlabel = "TKE [m²/s²]", ylabel = "z [m]", ylim = (0, 20), title = "TKE near the surface at 9 h", legend = false)
    for (lab, x) in (("Jacobian", rj), ("frozen C_m, C_h", rf))
        sel = [r for r in x.ts if r.time_h > 9 - 1 / 3 - 1e-9]
        plot!(p1, getfield.(sel, :time_h), getfield.(sel, :wth0), label = lab, marker = :circle, ms = 2)
        plot!(p2, x.state.k, x.g.zc, marker = :circle, ms = 2)
    end
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 380)), joinpath(OUT, "surface.png"))
end

# resolution and closures
nzs = (32, 64, 128, 256, 512)
sets = [("k–ε", "k\\text{--}\\varepsilon", NamedTuple()),
        ("mixing length, c_k = 0.4", "\\text{mixing length}, c_k = 0.4", (closure = :mixing_length,)),
        ("mixing length, c_k = 0.888", "\\text{mixing length}, c_k = 0.888", (closure = :mixing_length, c_k = 0.7^(1 / 3)))]
dtres(nz) = nz >= 512 ? 2.5 : 10.0            # k–ε needs Δt ≲ k/ε near the ground at Δz = 0.78 m
res = Dict(lab => [run(gabls1(; nz, dt = dtres(nz), kw...)) for nz in nzs] for (lab, _, kw) in sets)
open(joinpath(OUT, "resolution.tex"), "w") do io
    for (lab, labtex, _) in sets, (i, nz) in enumerate(nzs)
        s = lastmean(res[lab][i])
        @printf(io, "%s & %.4g & %.3f & %.4f & %.0f & %.2f & %.0f \\\\\n", i == 1 ? "\$" * labtex * "\$" : "",
                400 / nz, s.ustar, s.wth0, s.h, s.llj, s.z_llj)
    end
end
let
    p1 = plot(xlabel = "Δz [m]", ylabel = "u* [m/s]", xscale = :log2, legend = :bottomright)
    p2 = plot(xlabel = "Δz [m]", ylabel = "h [m]", xscale = :log2, legend = false)
    for (lab, _, _) in sets
        dz = [400 / nz for nz in nzs]
        plot!(p1, dz, [lastmean(x).ustar for x in res[lab]], marker = :o, label = lab)
        plot!(p2, dz, [lastmean(x).h for x in res[lab]], marker = :o)
    end
    savefig(plot(p1, p2, layout = (1, 2), size = (1000, 380)), joinpath(OUT, "resolution.png"))
    pu = plot(xlabel = "wind speed [m/s]", ylabel = "z [m]", ylim = (0, 350), legend = :topleft)
    pt = plot(xlabel = "θ [K]", ylim = (0, 350), legend = false)
    pk = plot(xlabel = "TKE [m²/s²]", ylim = (0, 350), legend = false)
    ph = plot(xlabel = "<w'θ'> [K m/s]", ylim = (0, 350), legend = false)
    for (lab, _, _) in sets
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
    for (lab, cl) in (("k--\$\\varepsilon\$", :keps), ("mixing length", :mixing_length)), nz in (64, 256, 512),
        dt in (1.0, 10.0, 30.0, 60.0)
        s = lastmean(run(gabls1(; closure = cl, nz, dt)))
        @printf(io, "%s & %.4g & %g & %.4f & %.5f & %.1f \\\\\n", lab, 400 / nz, dt, s.ustar, s.wth0, s.h)
    end
end

# counter-gradient flux from the turbulent temperature Θ = k/c_S
open(joinpath(OUT, "countergradient.tex"), "w") do io
    for cS in (0.0, 1e-26, 1e-8, 1e-6, 1e-4)
        s = lastmean(run(gabls1(c_S = cS)))
        @printf(io, "%s & %.4f & %.5f & %.1f \\\\\n", cS == 0 ? "0" : @sprintf("\$10^{%d}\$", round(Int, log10(cS))),
                s.ustar, s.wth0, s.h)
    end
end

# reference summaries
open(joinpath(OUT, "reference.tex"), "w") do io
    for (lab, x) in (("k--\$\\varepsilon\$", ref), ("mixing length", mlr))
        s = lastmean(x)
        @printf(io, "%s & %.3f & %.4f & %.0f & %.2f & %.0f & %.2f & %.1f \\\\\n", lab, s.ustar, s.wth0, s.h,
                s.llj, s.z_llj, s.theta1, s.turning)
    end
end
println("done")
