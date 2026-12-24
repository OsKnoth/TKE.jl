# DYCOMS-II RF01 diagnostic of the moist column (4 h).
#
#   julia --project=. scripts/dyc6.jl ["<dycoms_params kwargs>"] "<dycoms_rf01 kwargs>"
#   e.g. julia --project=. scripts/dyc6.jl "mf_closure = :clima_prog, a_s = 0.05, c_eps = 0.2, alpha_d = 5.0, sat_drift = true"
#
# Prints the hourly LWP [g/m²], the equivalent mixed-layer depth h = ∫(q_t - 1.5 g/kg)dz/(q̄_t,BL - 1.5 g/kg),
# the entrainment rate w_e = dh/dt + D h (linear fit over hours 1-4, D = 3.75e-6 1/s), the cloud extent,
# the minimum entropy productions, the energy residuals and the mean TKE of the cloud layer (600-820 m, "kcl").
# Reference values: Stevens et al. 2005 (MWR 133, 1443), Faloona et al. 2005 (JAS 62, 3268).
using TKE, Printf
kw = ARGS[end]; pkw = length(ARGS) > 1 ? ARGS[1] : ""
D = 3.75e-6
function zinv(g, st; q = 8e-3)
    qt = [(st.rv[i] + st.rc[i]) / st.rho[i] for i in 1:g.nz]
    k = findlast(>=(q), qt)
    (k === nothing || k == g.nz) && return NaN
    return g.zc[k] + (qt[k] - q) / (qt[k] - qt[k+1]) * (g.zc[k+1] - g.zc[k])
end
mc = include_string(TKE, "dycoms_rf01(; $kw)")
p = include_string(TKE, "dycoms_params(; $pkw)")
r = run_mzscm(p, mc; verbose = false); g = r.g; a = r.ts[end]
lw = [1e3sum(g.dz .* r.hourly[h].rc) for h in 1:4]
function heq(g, st; qft = 1.5e-3)
    qt = [(st.rv[i] + st.rc[i]) / st.rho[i] for i in 1:g.nz]
    zi = zinv(g, st); kb = findall(z -> 0.2zi < z < 0.8zi, g.zc)
    qbl = sum(qt[kb]) / length(kb)
    return sum(g.dz .* max.(qt .- qft, 0)) / (qbl - qft)
end
zi = [heq(g, r.hourly[h]) for h in 1:4]
t = 3600.0 .* (1:4); tm = sum(t)/4; zm = sum(zi)/4
dzdt = sum((t .- tm) .* (zi .- zm)) / sum((t .- tm).^2)
we = 1e3 * (dzdt + D * zm)
zb, zt = TKE.cloud_extent(g, r.state)
@printf("%-52s LWP %s zi %s w_e %.2f cloud %.0f-%.0f | min mf %.0e cond %.0e res %.0e resw %.0e Mdmin %.3f Pied_min %.1e kcl %.3f\n", kw, join(round.(lw, digits=1), " "), join(round.(zi, digits=1), " "), we, zb, zt, a.Pimf_min, a.Picond_min, a.res / a.Q, a.resw / a.Wt, a.Mdmin, a.Pied_min, sum(r.state.k[i] for i in findall(z -> 600 < z < 820, g.zc)) / count(z -> 600 < z < 820, g.zc))
