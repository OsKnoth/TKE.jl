"""
Counter-gradient correction `γ = Γ_d θ/Θ = (g/c_p) θ c_S/k` of the heat flux,
`<w'θ'> = -K_h (∂zθ - γ)`, from the finite turbulent temperature `Θ = k/c_S`.
"""
gamma_cg(p::Params, theta, k) = p.c_S == 0 ? 0.0 : (p.g / p.cp) * theta * p.c_S / max(k, p.k_min)

"""Squared buoyancy frequency `N² = (g/θ)(∂zθ - γ)` with the local θ at the faces 2..nz (face 1, nz+1: 0)."""
function buoyancy_frequency(p::Params, g::ColumnGrid, st::ColumnState)
    N2 = zeros(g.nz + 1)
    for f in 2:g.nz
        thf = 0.5 * (st.theta[f-1] + st.theta[f])
        kf = 0.5 * (st.k[f-1] + st.k[f])
        dzf = g.zc[f] - g.zc[f-1]
        N2[f] = (p.g / thf) * ((st.theta[f] - st.theta[f-1]) / dzf - gamma_cg(p, thf, kf))
    end
    return N2
end

"""
    closure(p, g, st) -> (; Km, Kh, Kk, Ke, lm, Ri, N2)

Kinematic diffusivities at the faces and the length scale at the layer centres. `N2` (default
[`buoyancy_frequency`](@ref)) is the squared buoyancy frequency at the faces.

* `:keps`: `ν_t = C_μ k²/ε`, `K_m = ν_t`, `K_h = ν_t/Pr_t`, `K_k = ν_t/σ_k`, `K_ε = ν_t/σ_ε`;
  `lm = C_μ^{3/4} k^{3/2}/ε`.
* `:mixing_length`: `l = min(l_Blackadar, c_b √k/N)`, `K_m = c_k l √k f_stab(Ri)`, `K_h = c_h K_m`,
  `K_k = c_e K_m`; dissipation `ε = c_ε k^{3/2}/lm`.
"""
function closure(p::Params, g::ColumnGrid, st::ColumnState; N2 = buoyancy_frequency(p, g, st))
    nz = g.nz
    Km = zeros(nz + 1)
    Kh = zeros(nz + 1)
    Kk = zeros(nz + 1)
    Ke = zeros(nz + 1)
    Ri = zeros(nz + 1)
    lm = zeros(nz)
    for f in 2:nz
        dzf = g.zc[f] - g.zc[f-1]
        S2 = ((st.u[f] - st.u[f-1])^2 + (st.v[f] - st.v[f-1])^2) / dzf^2
        Ri[f] = N2[f] / max(S2, 1e-10)
    end

    if p.closure == :keps
        for f in 2:nz
            kf = max(0.5 * (st.k[f-1] + st.k[f]), p.k_min)
            ef = max(0.5 * (st.eps[f-1] + st.eps[f]), p.eps_min)
            nut = p.C_mu * kf^2 / ef
            Km[f] = nut
            Kh[f] = nut / p.Pr_t
            Kk[f] = nut / p.sigma_k
            Ke[f] = nut / p.sigma_eps
        end
        for i in 1:nz
            lm[i] = p.C_mu^0.75 * max(st.k[i], p.k_min)^1.5 / max(st.eps[i], p.eps_min)
        end
    elseif p.closure == :mixing_length
        for f in 2:nz
            kf = max(0.5 * (st.k[f-1] + st.k[f]), p.k_min)
            zf = g.zf[f]
            l_n = (p.kappa * zf) / (1.0 + (p.kappa * zf) / p.l_inf)
            if N2[f] > 1e-10
                l_m = min(l_n, p.c_b * sqrt(kf / N2[f]))
                f_stab = 1.0 / (1.0 + p.ri_fac * max(Ri[f], 0.0))
            else
                l_m = l_n
                f_stab = 1.0
            end
            l_m = max(l_m, p.l_min)
            Km[f] = p.c_k * l_m * sqrt(kf) * f_stab
            Kh[f] = p.c_h * Km[f]
            Kk[f] = p.c_e * Km[f]
        end
        for i in 1:nz
            zc = g.zc[i]
            kc = max(st.k[i], p.k_min)
            N2c = i == 1 ? N2[2] : i == nz ? N2[nz] : 0.5 * (N2[i] + N2[i+1])
            l_n = (p.kappa * zc) / (1.0 + (p.kappa * zc) / p.l_inf)
            l_m = N2c > 1e-10 ? min(l_n, p.c_b * sqrt(kc / N2c)) : l_n
            lm[i] = max(l_m, p.l_min)
        end
    else
        error("unknown closure $(p.closure)")
    end
    return (; Km, Kh, Kk, Ke, lm, Ri, N2)
end

"""
Upper bound of the k–ε length scale `C_μ^{3/4} k^{3/2}/ε ≤ min(l_max, c_b √k/N)` (stable layers),
imposed as a lower bound on ε. ε carries no energy, so the bound does not enter the energy budget.
"""
function limit_eps!(p::Params, g::ColumnGrid, st::ColumnState, N2)
    nz = g.nz
    for i in 1:nz
        kc = max(st.k[i], p.k_min)
        N2c = i == 1 ? N2[2] : i == nz ? N2[nz] : 0.5 * (N2[i] + N2[i+1])
        l = N2c > 1e-10 ? min(p.l_max, p.c_b * sqrt(kc / N2c)) : p.l_max
        l = max(l, p.l_min)
        st.eps[i] = max(st.eps[i], p.C_mu^0.75 * kc^1.5 / l, p.eps_min)
    end
    return st
end
