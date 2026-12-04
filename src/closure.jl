"""
    closure(p, g, st) -> (; Km, Kh, Kk, eps, lm, Ri)

1.5-order TKE closure of v2. At faces: `l = min(l_Blackadar, c_b sqrt(k)/N)`, `K_m = c_k l sqrt(k) f_stab(Ri)`,
`K_h = c_h K_m`, `K_k = c_e K_m`. At cells: mixing length `lm` and dissipation `eps = c_eps k^(3/2)/lm`.
"""
function closure(p::Params, g::Grid, st::State)
    nz, dz = g.nz, g.dz
    Km = zeros(nz + 1)
    Kh = zeros(nz + 1)
    Kk = zeros(nz + 1)
    Ri = zeros(nz + 1)
    eps = zeros(nz)
    lm = zeros(nz)

    for f in 2:nz
        zf = g.zf[f]
        kf = max(0.5 * (st.k[f-1] + st.k[f]), p.k_min)
        dth_dz = (st.theta[f] - st.theta[f-1]) / dz
        N2 = (p.g / p.theta0) * dth_dz

        l_n = (p.kappa * zf) / (1.0 + (p.kappa * zf) / p.l_inf)
        S2 = ((st.u[f] - st.u[f-1]) / dz)^2 + ((st.v[f] - st.v[f-1]) / dz)^2
        Ri[f] = N2 / max(S2, 1e-10)
        if N2 > 1e-10
            l_s = p.c_b * sqrt(kf / N2)
            l_m = min(l_n, l_s)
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
        if i == 1
            dth_dz = (st.theta[2] - st.theta[1]) / dz
        elseif i == nz
            dth_dz = (st.theta[nz] - st.theta[nz-1]) / dz
        else
            dth_dz = (st.theta[i+1] - st.theta[i-1]) / (2.0 * dz)
        end
        N2 = (p.g / p.theta0) * dth_dz

        l_n = (p.kappa * zc) / (1.0 + (p.kappa * zc) / p.l_inf)
        l_m = N2 > 1e-10 ? min(l_n, p.c_b * sqrt(kc / N2)) : l_n
        lm[i] = max(l_m, p.l_min)
        eps[i] = p.c_eps * (kc^1.5) / lm[i]
    end

    return (; Km, Kh, Kk, eps, lm, Ri)
end
