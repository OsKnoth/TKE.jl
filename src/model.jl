# ------------------------------------------------------------------------------------------
# Energy
# ------------------------------------------------------------------------------------------
"""Exner function of the linear (Boussinesq) reference state, `Π(z) = 1 - g z / (c_p θ0)`."""
exner(p::Params, z) = 1.0 - p.g * z / (p.cp * p.theta0)

"""
    energy(p, g, st) -> (; KE, TKE, H, E)

Column energies per unit area [J/m²]: resolved kinetic energy, TKE and the dry static enthalpy
`H = ρ0 ∫ c_p Π θ dz = ρ0 ∫ (c_p θ - g z θ/θ0) dz` (internal + potential energy of the column).
"""
function energy(p::Params, g::Grid, st::State)
    KE = p.rho0 * g.dz * sum(0.5 .* (st.u .^ 2 .+ st.v .^ 2))
    TKE = p.rho0 * g.dz * sum(st.k)
    H = p.rho0 * g.dz * sum(p.cp .* exner.(Ref(p), g.zc) .* st.theta)
    return (; KE, TKE, H, E = KE + TKE + H)
end

kinetic(p, g, st) = p.rho0 * g.dz * sum(0.5 .* (st.u .^ 2 .+ st.v .^ 2))

# ------------------------------------------------------------------------------------------
# Irreversible step, original v2 scheme (operation by operation as in generic_gabls1_scm-v2.jl)
# ------------------------------------------------------------------------------------------
function irreversible_v2!(p::Params, g::Grid, st::State)
    nz, dz, dt = g.nz, g.dz, p.dt
    theta_s = p.theta_sfc0 + p.cooling * st.t
    ustar, _, tau_x, tau_y, wth0 = surface_fluxes(p, g, st, theta_s)
    c = closure(p, g, st)
    nu_t, kappa_t, kappa_k, eps = c.Km, c.Kh, c.Kk, c.eps

    u_old = copy(st.u)
    v_old = copy(st.v)
    zero_src = zeros(nz)
    cn_diffusion!(st.u, nu_t, tau_x, zero_src, dt, dz)
    cn_diffusion!(st.v, nu_t, tau_y, zero_src, dt, dz)
    u_mid = 0.5 .* (u_old .+ st.u)
    v_mid = 0.5 .* (v_old .+ st.v)

    Ps_face = zeros(nz + 1)
    for f in 2:nz
        dudz = (u_mid[f] - u_mid[f-1]) / dz
        dvdz = (v_mid[f] - v_mid[f-1]) / dz
        Ps_face[f] = nu_t[f] * (dudz^2 + dvdz^2)
    end
    Ps_face[1] = abs(hypot(tau_x, tau_y)) * hypot(u_mid[1], v_mid[1]) / g.zc[1]
    Ps = [0.5 * (Ps_face[i] + Ps_face[i+1]) for i in 1:nz]

    Pb_face = zeros(nz + 1)
    Pb_face[1] = (p.g / p.theta0) * wth0
    for f in 2:nz
        dthdz = (st.theta[f] - st.theta[f-1]) / dz
        Pb_face[f] = -(p.g / p.theta0) * kappa_t[f] * dthdz
    end
    Pb = [0.5 * (Pb_face[i] + Pb_face[i+1]) for i in 1:nz]

    S_theta = [(eps[i] - Pb[i]) / p.cp for i in 1:nz]
    cn_diffusion!(st.theta, kappa_t, wth0, S_theta, dt, dz)

    S_tke = zeros(nz)
    for i in 1:nz
        k_curr = max(st.k[i], p.k_min)
        S_tke[i] = (Ps[i] + Pb[i] - eps[i]) / (1.0 + dt * eps[i] / k_curr)
    end
    cn_diffusion!(st.k, kappa_k, 0.0, S_tke, dt, dz)
    clip = 0.0
    for i in 1:nz
        kn = max(st.k[i], p.k_min)
        clip += kn - st.k[i]
        st.k[i] = kn
    end
    return (; ustar, wth0, tau0 = hypot(tau_x, tau_y), c, Ps, Pb, eps,
            clip = p.rho0 * dz * clip)
end

# ------------------------------------------------------------------------------------------
# Irreversible step, energy-consistent scheme
# ------------------------------------------------------------------------------------------
#  KE  : Crank–Nicolson; the loss  -Σ K_m |Δu_mid|²/dz  and the surface work  u_mid·τ0  go to TKE.
#  θ   : Crank–Nicolson diffusion only; P_b = (g/θ0) × (CN heat flux at the faces, surface included)
#        equals the gain of potential energy -g z θ/θ0 exactly (summation by parts).
#  k   : CN diffusion, explicit P_s + P_b, dissipation c_eps sqrt(kⁿ)/l · kⁿ⁺¹ fully implicit.
#  heat: the realized dissipation ε = c_eps sqrt(kⁿ)/l · kⁿ⁺¹ heats θ by ε/(c_p Π).
#  ⇒  ΔE = W_geo + ρ0 c_p <w'θ'>_0 dt + (TKE added by the floor k_min)   to round-off.
function irreversible_consistent!(p::Params, g::Grid, st::State)
    nz, dz, dt = g.nz, g.dz, p.dt
    theta_s = p.theta_sfc0 + p.cooling * st.t
    ustar, _, tau_x, tau_y, wth0 = surface_fluxes(p, g, st, theta_s)
    Cm = Ch = 0.0
    if p.sfc_implicit
        ustar, Cm, Ch = exchange_coefficients(p, g, st, theta_s)
        tau_x = tau_y = 0.0
        wth0 = Ch * theta_s
    end
    c = closure(p, g, st)
    zero_src = zeros(nz)

    w = p.w_impl
    # momentum (with an implicit surface stress the realized flux is -C_m u_w[1])
    u_old = copy(st.u)
    v_old = copy(st.v)
    tau_x = cn_diffusion!(st.u, c.Km, tau_x, zero_src, dt, dz; w, robin = Cm)
    tau_y = cn_diffusion!(st.v, c.Km, tau_y, zero_src, dt, dz; w, robin = Cm)
    um = w .* st.u .+ (1 - w) .* u_old
    vm = w .* st.v .+ (1 - w) .* v_old
    Ps = zeros(nz)
    for f in 2:nz
        P = c.Km[f] * ((um[f] - um[f-1])^2 + (vm[f] - vm[f-1])^2) / dz^2
        Ps[f-1] += 0.5 * P
        Ps[f] += 0.5 * P
    end
    # surface work of the stress; for w > 1/2 also the numerical damping (w - 1/2)|Δu|²/dt
    # (u_mid = u_w + (1/2 - w) Δu  ⇒  ΔKE = dt u_w·(D u_w + τ0 e₁/dz) - (w - 1/2)|Δu|²)
    Ps[1] += -(um[1] * tau_x + vm[1] * tau_y) / dz
    for i in 1:nz
        Ps[i] += (w - 0.5) * ((st.u[i] - u_old[i])^2 + (st.v[i] - v_old[i])^2) / dt
    end

    # heat: diffusion and buoyancy flux
    th_old = copy(st.theta)
    wth0 = cn_diffusion!(st.theta, c.Kh, wth0, zero_src, dt, dz; w, robin = Ch)
    thm = w .* st.theta .+ (1 - w) .* th_old
    Pb = zeros(nz)
    beta = p.g / p.theta0
    for f in 2:nz
        P = -beta * c.Kh[f] * (thm[f] - thm[f-1]) / dz
        Pb[f-1] += 0.5 * P
        Pb[f] += 0.5 * P
    end
    Pb[1] += beta * wth0 * g.zc[1] / dz

    # TKE with implicit dissipation
    sink = [p.c_eps * sqrt(max(st.k[i], p.k_min)) / c.lm[i] for i in 1:nz]
    cn_diffusion!(st.k, c.Kk, 0.0, Ps .+ Pb, dt, dz; sink, w)
    eps = sink .* st.k

    # dissipative heating
    for i in 1:nz
        st.theta[i] += dt * eps[i] / (p.cp * exner(p, g.zc[i]))
    end

    clip = 0.0
    for i in 1:nz
        kn = max(st.k[i], p.k_min)
        clip += kn - st.k[i]
        st.k[i] = kn
    end
    tau0 = hypot(tau_x, tau_y)
    p.sfc_implicit && (ustar = sqrt(tau0))           # realized friction velocity
    return (; ustar, wth0, tau0, c, Ps, Pb, eps, clip = p.rho0 * dz * clip)
end

"""
    step!(p, g, st) -> diagnostics

Strang splitting `R(dt/2) ∘ I(dt) ∘ R(dt/2)` of the exact Coriolis rotation `R` and the
irreversible column physics `I` of the chosen scheme. Returns the surface fluxes, the closure,
the production terms, the work `W` of the geostrophic pressure gradient (kinetic energy change of
the rotations), the surface heat input `Q = ρ0 c_p <w'θ'>_0 dt` and the TKE added by the floor.
"""
function step!(p::Params, g::Grid, st::State)
    ke0 = kinetic(p, g, st)
    coriolis!(p, st, 0.5 * p.dt)
    W = kinetic(p, g, st) - ke0
    d = p.scheme === :v2 ? irreversible_v2!(p, g, st) :
        p.scheme === :consistent ? irreversible_consistent!(p, g, st) :
        error("unknown scheme $(p.scheme)")
    ke1 = kinetic(p, g, st)
    coriolis!(p, st, 0.5 * p.dt)
    W += kinetic(p, g, st) - ke1
    st.t += p.dt
    return (; d..., W, Q = p.rho0 * p.cp * d.wth0 * p.dt)
end

# ------------------------------------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------------------------------------
"""Momentum-flux magnitude at the faces (face 1 = surface value u*²)."""
function stress(g::Grid, st::State, Km, tau0)
    tau = zeros(g.nz + 1)
    tau[1] = tau0
    for f in 2:g.nz
        tau[f] = Km[f] * hypot(st.u[f] - st.u[f-1], st.v[f] - st.v[f-1]) / g.dz
    end
    return tau
end

"""Boundary-layer depth h = z(τ = 0.05 τ0)/0.95 (Beare et al. 2006), linearly interpolated between faces."""
function bl_depth(g::Grid, tau)
    t5 = 0.05 * tau[1]
    for f in 2:g.nz
        if tau[f] <= t5
            z = g.zf[f-1] + (g.zf[f] - g.zf[f-1]) * (tau[f-1] - t5) / max(tau[f-1] - tau[f], 1e-30)
            return z / 0.95
        end
    end
    return g.zf[end] / 0.95
end

"""
    run_scm(p = gabls1(); verbose = true) -> NamedTuple

Integrates the column to `p.t_end`. Returns the parameters, grid, final state, the time series
(every `p.dt_diag`), hourly states and the final-step fluxes and budget terms. The energy residual
`res = E(t) - E(0) - ΣW - ΣQ - Σclip` measures the discrete conservation error.
"""
function run_scm(p::Params = gabls1(); verbose::Bool = true)
    g = Grid(p)
    st = init_state(p, g)
    nsteps = round(Int, p.t_end / p.dt)
    ndiag = round(Int, p.dt_diag / p.dt)
    nhour = round(Int, 3600.0 / p.dt)
    e0 = energy(p, g, st)
    W = Q = clip = 0.0
    ts = NamedTuple[]
    hourly = Dict{Int,State}(0 => copy(st))
    d = nothing
    verbose && @printf("TKE.jl  scheme = %s  H = %g m  dz = %g m  dt = %g s\n", p.scheme, p.H, g.dz, p.dt)
    for n in 1:nsteps
        d = step!(p, g, st)
        W += d.W
        Q += d.Q
        clip += d.clip
        if n % ndiag == 0 || n == 1
            e = energy(p, g, st)
            tau = stress(g, st, d.c.Km, d.tau0)
            spd = hypot.(st.u, st.v)
            jmax = argmax(spd)
            push!(ts, (time_h = st.t / 3600, ustar = d.ustar, wth0 = d.wth0, h = bl_depth(g, tau),
                       theta_s = p.theta_sfc0 + p.cooling * st.t, theta1 = st.theta[1],
                       llj = spd[jmax], z_llj = g.zc[jmax],
                       turning = atand(st.v[1], st.u[1]) - atand(p.Vg, p.Ug),
                       KE = e.KE, TKE = e.TKE, H = e.H, E = e.E,
                       W = W, Q = Q, clip = clip, res = e.E - e0.E - W - Q - clip))
        end
        if n % nhour == 0
            hr = n ÷ nhour
            hourly[hr] = copy(st)
            if verbose
                r = ts[end]
                @printf("hour %2d  u* = %.4f  <w'θ'>0 = %+.5f  h = %6.1f  jet %5.2f m/s at %5.1f m  res/|Q| = %.1e\n",
                        hr, r.ustar, r.wth0, r.h, r.llj, r.z_llj, r.res / max(abs(r.Q), 1e-30))
            end
        end
    end
    tau = stress(g, st, d.c.Km, d.tau0)
    wth = [-d.c.Kh[f] * (st.theta[f] - st.theta[f-1]) / g.dz for f in 2:g.nz]
    flux = (; tau, wth = [d.wth0; wth; 0.0], Km = d.c.Km, Kh = d.c.Kh, Ri = d.c.Ri,
            lm = d.c.lm, Ps = d.Ps, Pb = d.Pb, eps = d.eps)
    return (; p, g, state = st, ts, hourly, flux)
end
