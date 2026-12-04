"""
    surface_fluxes(p, g, st, theta_s) -> (ustar, thstar, tau_x, tau_y, wth0)

Monin–Obukhov surface layer between the surface and the first cell centre with the
Businger–Dyer stable functions `ψ_m = -β_m ζ`, `ψ_h = -β_h ζ` (fixed-point iteration, as in v2).
`tau_x, tau_y` are the kinematic momentum fluxes `<w'u'>_0, <w'v'>_0`, `wth0 = <w'θ'>_0`.
"""
function surface_fluxes(p::Params, g::Grid, st::State, theta_s::Float64)
    z1 = g.zc[1]
    u1, v1, th1 = st.u[1], st.v[1], st.theta[1]
    wspd = max(hypot(u1, v1), 0.1)
    dth = th1 - theta_s
    ln_z = log(z1 / p.z0)

    ustar = p.kappa * wspd / ln_z
    thstar = p.kappa * dth / ln_z
    for _ in 1:15
        if abs(thstar) < 1e-8
            psi_m = 0.0
            psi_h = 0.0
        else
            L_inv = (p.kappa * p.g * thstar) / (p.theta0 * max(ustar^2, 1e-6))
            zeta = clamp(z1 * L_inv, -5.0, 2.0)
            if zeta >= 0.0
                psi_m = -p.beta_m * zeta
                psi_h = -p.beta_h * zeta
            else
                x = (1.0 - 16.0 * zeta)^0.25
                psi_m = 2.0 * log(0.5 * (1.0 + x)) + log(0.5 * (1.0 + x^2)) - 2.0 * atan(x) + 0.5 * pi
                psi_h = 2.0 * log(0.5 * (1.0 + x^2))
            end
        end
        ustar = p.kappa * wspd / max(ln_z - psi_m, 0.5)
        thstar = p.kappa * dth / max(ln_z - psi_h, 0.5)
    end

    tau_x = -(ustar^2) * (u1 / wspd)
    tau_y = -(ustar^2) * (v1 / wspd)
    wth0 = -ustar * thstar
    return ustar, thstar, tau_x, tau_y, wth0
end

"""Exchange coefficients `C_m = u*²/|u₁|`, `C_h = -<w'θ'>_0/(θ₁ - θ_s)` [m/s] of the bulk formulas."""
function exchange_coefficients(p::Params, g::Grid, st::State, theta_s::Float64)
    ustar, thstar, _, _, wth0 = surface_fluxes(p, g, st, theta_s)
    wspd = max(hypot(st.u[1], st.v[1]), 0.1)
    dth = st.theta[1] - theta_s
    Cm = ustar^2 / wspd
    Ch = abs(dth) > 1e-10 ? -wth0 / dth : ustar * p.kappa / log(g.zc[1] / p.z0)
    return ustar, Cm, Ch
end
