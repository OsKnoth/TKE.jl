"""
    most_fluxes(p, z1, u1, v1, th1, theta_s) -> (ustar, thstar, tau_x, tau_y, wth0, zeta)

Monin–Obukhov surface layer between the surface and the height `z1` with the Businger–Dyer stable
functions `ψ_m = -β_m ζ`, `ψ_h = -β_h ζ` (fixed-point iteration to convergence). The Obukhov length
uses the surface buoyancy flux `(g/θ₁) <w'θ'>_0` with the local θ, without a reference state.
`tau_x, tau_y` are the kinematic momentum fluxes `<w'u'>_0, <w'v'>_0`, `wth0 = <w'θ'>_0`,
`zeta = z₁/L`.
"""
function most_fluxes(p::Params, z1, u1, v1, th1, theta_s)
    wspd = max(hypot(u1, v1), 0.1)
    dth = th1 - theta_s
    ln_z = log(z1 / p.z0)

    ustar = p.kappa * wspd / ln_z
    thstar = p.kappa * dth / ln_z
    zeta = 0.0
    for _ in 1:100
        if abs(thstar) < 1e-12
            psi_m = psi_h = zeta = 0.0
        else
            L_inv = (p.kappa * p.g * thstar) / (th1 * max(ustar^2, 1e-6))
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
        us_new = p.kappa * wspd / max(ln_z - psi_m, 0.5)
        ts_new = p.kappa * dth / max(ln_z - psi_h, 0.5)
        conv = abs(us_new - ustar) <= 1e-13 * us_new && abs(ts_new - thstar) <= 1e-13 * (abs(ts_new) + 1e-12)
        ustar, thstar = us_new, ts_new
        conv && break
    end

    tau_x = -(ustar^2) * (u1 / wspd)
    tau_y = -(ustar^2) * (v1 / wspd)
    wth0 = -ustar * thstar
    return ustar, thstar, tau_x, tau_y, wth0, zeta
end

"""Monin–Obukhov fluxes for the first layer of the state, see [`most_fluxes`](@ref)."""
surface_fluxes(p::Params, g::ColumnGrid, st::ColumnState, theta_s::Float64) =
    most_fluxes(p, g.zc[1], st.u[1], st.v[1], st.theta[1], theta_s)

"""
    surface_jacobian(p, g, u1, v1, th1, theta_s) -> (; tau_x, tau_y, wth0, Jxx, Jyy, Jth)

Kinematic surface fluxes and their derivatives with respect to the first-layer values,
`Jxx = ∂<w'u'>_0/∂u₁`, `Jyy = ∂<w'v'>_0/∂v₁`, `Jth = ∂<w'θ'>_0/∂θ₁`, including the dependence of
u*, θ* and the stability ζ on the state (central differences of the converged MOST iteration).
"""
function surface_jacobian(p::Params, g::ColumnGrid, u1, v1, th1, theta_s)
    z1 = g.zc[1]
    F = most_fluxes(p, z1, u1, v1, th1, theta_s)
    hu = 1e-5 * max(abs(u1), 1.0)
    hv = 1e-5 * max(abs(v1), 1.0)
    ht = 1e-5 * max(abs(th1 - theta_s), 0.01)
    Jxx = (most_fluxes(p, z1, u1 + hu, v1, th1, theta_s)[3] - most_fluxes(p, z1, u1 - hu, v1, th1, theta_s)[3]) / (2hu)
    Jyy = (most_fluxes(p, z1, u1, v1 + hv, th1, theta_s)[4] - most_fluxes(p, z1, u1, v1 - hv, th1, theta_s)[4]) / (2hv)
    Jth = (most_fluxes(p, z1, u1, v1, th1 + ht, theta_s)[5] - most_fluxes(p, z1, u1, v1, th1 - ht, theta_s)[5]) / (2ht)
    return (; ustar = F[1], zeta = F[6], tau_x = F[3], tau_y = F[4], wth0 = F[5], Jxx, Jyy, Jth)
end

"""Exchange coefficients `C_m = u*²/|u₁|`, `C_h = -<w'θ'>_0/(θ₁ - θ_s)` [m/s] of the bulk formulas and `ζ`."""
function exchange_coefficients(p::Params, g::ColumnGrid, st::ColumnState, theta_s::Float64)
    ustar, thstar, _, _, wth0, zeta = surface_fluxes(p, g, st, theta_s)
    wspd = max(hypot(st.u[1], st.v[1]), 0.1)
    dth = st.theta[1] - theta_s
    Cm = ustar^2 / wspd
    Ch = abs(dth) > 1e-10 ? -wth0 / dth : ustar * p.kappa / log(g.zc[1] / p.z0)
    return ustar, Cm, Ch, zeta
end

"""Local-equilibrium dissipation at the first level, `ε(z₁) = u*³ φ_ε(ζ)/(κ z₁)`, `φ_ε = φ_m - ζ`."""
function eps_surface(p::Params, g::ColumnGrid, ustar, zeta)
    phi_m = zeta >= 0 ? 1.0 + p.beta_m * zeta : (1.0 - 16.0 * zeta)^(-0.25)
    return ustar^3 * max(phi_m - zeta, 0.0) / (p.kappa * g.zc[1])
end

"""
Layer mean of the Monin–Obukhov dissipation over the first layer,
`ε̄₁ = (1/Δz₁) ∫_{z0}^{Δz₁} u*³ φ_ε(z/L)/(κ z) dz` (midpoint rule in ln z). It balances the shear
production of the layer, `u*²|u₁|/Δz₁` from the surface work plus the interior part, and is the
TKE sink of the first layer in the k–ε closure.
"""
function eps_layer(p::Params, g::ColumnGrid, ustar, zeta)
    z1, dz1 = g.zc[1], g.dz[1]
    Linv = zeta / z1
    a, b = log(p.z0), log(dz1)
    n = 32
    s = 0.0
    for j in 1:n
        z = exp(a + (j - 0.5) * (b - a) / n)
        zt = z * Linv
        phi_m = zt >= 0 ? 1.0 + p.beta_m * zt : (1.0 - 16.0 * zt)^(-0.25)
        s += max(phi_m - zt, 0.0)
    end
    return ustar^3 * s * (b - a) / n / (p.kappa * dz1)
end
