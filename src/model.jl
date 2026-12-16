# ------------------------------------------------------------------------------------------
# Energy
# ------------------------------------------------------------------------------------------
"""
    energy(p, g, st) -> (; KE, TKE, H, E, IE, PE, PW)

Column energies per unit area [J/m²] of the hydrostatic compressible column with layer masses `m`:
resolved kinetic energy, TKE and the enthalpy `H = Σ m c_p Π θ = Σ m c_p T`. For a hydrostatic
column under the constant top pressure `p_top`, `H` equals internal plus potential energy plus the
work against the top pressure, `IE + PE + PW` (`∫ρ(c_v T + g z) dz + p_top z_top`); these three
are returned as diagnostics. The column energy is `E = KE + TKE + H`.
"""
function energy(p::Params, g::Grid, st::State)
    KE = sum(g.m .* 0.5 .* (st.u .^ 2 .+ st.v .^ 2))
    TKE = sum(g.m .* st.k)
    T = g.exn .* st.theta
    H = sum(g.m .* p.cp .* T)
    heights!(g, p, st)
    IE = sum(g.m .* (p.cp - p.Rd) .* T)
    PE = sum(g.m .* p.g .* g.zc)
    PW = g.pf[end] * g.zf[end]
    return (; KE, TKE, H, E = KE + TKE + H, IE, PE, PW)
end

kinetic(g, st) = sum(g.m .* 0.5 .* (st.u .^ 2 .+ st.v .^ 2))

"""Face conductances `ρ_f K_f/Δz_f` [kg/(m² s)] with the hydrostatic density and heights."""
function conductance(p::Params, g::Grid, st::State, K)
    D = zeros(g.nz + 1)
    for f in 2:g.nz
        Tf = 0.5 * (g.exn[f-1] * st.theta[f-1] + g.exn[f] * st.theta[f])
        rho = g.pf[f] / (p.Rd * Tf)
        D[f] = rho * K[f] / (g.zc[f] - g.zc[f-1])
    end
    return D
end

face_density(p::Params, g::Grid, st::State, f) =
    g.pf[f] / (p.Rd * 0.5 * (g.exn[f-1] * st.theta[f-1] + g.exn[f] * st.theta[f]))

# ------------------------------------------------------------------------------------------
# Irreversible column physics
# ------------------------------------------------------------------------------------------
#  Layers of fixed mass m_i; all diffusions θ-method with weight w, diffusivities of level n.
#  KE  : the loss  D_f |Δu_w|², the surface work  -u_w·F_u  and the numerical damping
#        m (w - 1/2)|Δu|²/dt go to TKE (shear production P_s).
#  θ   : enthalpy-conserving mixing at constant pressure (mass flux F of θ, with the
#        counter-gradient part ρ K_h γ); the pressure work of the turbulent drift,
#        P_b = -v_d·Δp = c_p (Π_i - Π_{i+1}) F  (= (g/θ) F Δz),  goes to TKE; at the surface
#        c_p (Π_s - Π_1) F_0. Summation by parts: Σ c_p Π_i m_i Δθ_i = c_p Π_s F_0 dt - Σ P_b dt.
#  ε   : k–ε: implicit equation with ε(z₁) from Monin–Obukhov local equilibrium (ε carries no
#        energy); the TKE sink of layer 1 is the layer mean of the MOST dissipation;
#        mixing length: ε = c_ε k^{3/2}/l.
#  k   : diffusion, P_s + P_b, dissipation (εᵢ/kᵢⁿ) kᵢⁿ⁺¹ fully implicit.
#  heat: the realized dissipation heats θ by ε/(c_p Π).
#  Surface: :jacobian linearizes the MOST fluxes with their full derivative in u₁, v₁, θ₁
#  (stability included), :frozen uses bulk coefficients of level n, :explicit level-n fluxes.
#  ⇒  ΔE = W_geo + c_p Π_s F_0 dt + (TKE added by the floor k_min)   to round-off.
function irreversible!(p::Params, g::Grid, st::State)
    nz, dt, w = g.nz, p.dt, p.w_impl
    m = g.m
    heights!(g, p, st)
    theta_s = p.theta_sfc0 + p.cooling * st.t
    rho_s = p.p_s / (p.Rd * g.exn_s * st.theta[1])
    ustar, _, tau_x, tau_y, wth0, zeta = surface_fluxes(p, g, st, theta_s)
    Fu, Fv, Fth = rho_s * tau_x, rho_s * tau_y, rho_s * wth0
    Ru = Rv = Rh = 0.0
    if p.sfc_implicit == :jacobian
        # linearized realized flux F(φ_w) = F(φⁿ) + J (φ_w - φⁿ): robin = -ρ J, F_bot = ρ(F - J φⁿ)
        sj = surface_jacobian(p, g, st.u[1], st.v[1], st.theta[1], theta_s)
        Ru, Rv = -rho_s * sj.Jxx, -rho_s * sj.Jyy
        Fu = rho_s * sj.tau_x + Ru * st.u[1]
        Fv = rho_s * sj.tau_y + Rv * st.v[1]
    elseif p.sfc_implicit == :frozen
        ustar, Cm, Ch, zeta = exchange_coefficients(p, g, st, theta_s)
        Fu = Fv = 0.0
        Ru = Rv = rho_s * Cm
        Rh = rho_s * Ch
        Fth = Rh * theta_s
    elseif p.sfc_implicit != :explicit
        error("sfc_implicit must be :jacobian, :frozen or :explicit")
    end
    c = closure(p, g, st)
    zero_src = zeros(nz)

    # momentum (with an implicit surface stress the realized flux is -ρ_s C_m u_w[1])
    Dm = conductance(p, g, st, c.Km)
    u_old = copy(st.u)
    v_old = copy(st.v)
    Fu = diffusion_step!(st.u, m, Dm, Fu, zero_src, dt; w, robin = Ru)
    Fv = diffusion_step!(st.v, m, Dm, Fv, zero_src, dt; w, robin = Rv)
    if p.sfc_implicit == :jacobian
        # heat flux linearized in θ₁ at the new wind (sequential: momentum, then heat)
        sj = surface_jacobian(p, g, st.u[1], st.v[1], st.theta[1], theta_s)
        Rh = -rho_s * sj.Jth
        Fth = rho_s * sj.wth0 + Rh * st.theta[1]
    end
    um = w .* st.u .+ (1 - w) .* u_old
    vm = w .* st.v .+ (1 - w) .* v_old
    Ps = zeros(nz)                                   # [W/m²] per layer, divided by m below
    for f in 2:nz
        P = Dm[f] * ((um[f] - um[f-1])^2 + (vm[f] - vm[f-1])^2)
        Ps[f-1] += 0.5 * P
        Ps[f] += 0.5 * P
    end
    Ps[1] += -(um[1] * Fu + vm[1] * Fv)
    for i in 1:nz
        Ps[i] += m[i] * (w - 0.5) * ((st.u[i] - u_old[i])^2 + (st.v[i] - v_old[i])^2) / dt
    end
    Ps ./= m

    # heat: enthalpy-conserving mixing, counter-gradient flux, pressure work of the drift
    Dh = conductance(p, g, st, c.Kh)
    Fcg = zeros(nz + 1)
    Scg = zeros(nz)
    if p.c_S != 0
        for f in 2:nz
            thf = 0.5 * (st.theta[f-1] + st.theta[f])
            kf = 0.5 * (st.k[f-1] + st.k[f])
            Fcg[f] = face_density(p, g, st, f) * c.Kh[f] * gamma_cg(p, thf, kf)
            Scg[f-1] -= Fcg[f] / m[f-1]
            Scg[f] += Fcg[f] / m[f]
        end
    end
    th_old = copy(st.theta)
    Fth = diffusion_step!(st.theta, m, Dh, Fth, Scg, dt; w, robin = Rh)
    thm = w .* st.theta .+ (1 - w) .* th_old
    Pb = zeros(nz)
    Fface = zeros(nz + 1)
    Fface[1] = Fth
    for f in 2:nz
        Fface[f] = -Dh[f] * (thm[f] - thm[f-1]) + Fcg[f]
        P = p.cp * (g.exn[f-1] - g.exn[f]) * Fface[f]
        Pb[f-1] += 0.5 * P
        Pb[f] += 0.5 * P
    end
    Pb[1] += p.cp * (g.exn_s - g.exn[1]) * Fth
    Pb ./= m

    # dissipation rate and TKE
    Dk = conductance(p, g, st, c.Kk)
    if p.closure == :keps
        # linearly implicit ε–k block with the time scale kⁿ/εⁿ
        k_old = max.(st.k, p.k_min)
        e_old = max.(st.eps, p.eps_min)
        De = conductance(p, g, st, c.Ke)
        Se = zeros(nz)
        sink_e = zeros(nz)
        for i in 1:nz
            C3 = Pb[i] > 0 ? p.C_eps3u : p.C_eps3s
            r = e_old[i] / k_old[i]
            src = r * (p.C_eps1 * Ps[i] + C3 * Pb[i])
            Se[i] = max(src, 0.0)
            sink_e[i] = p.C_eps2 * r + max(-src, 0.0) / e_old[i]
        end
        diffusion_step!(st.eps, m, De, 0.0, Se, dt; sink = sink_e, w,
                        fix1 = eps_surface(p, g, ustar, zeta))
        limit_eps!(p, g, st, c.N2)
        sink = st.eps ./ k_old
        sink[1] = eps_layer(p, g, ustar, zeta) / k_old[1]   # layer mean of the MOST dissipation
        diffusion_step!(st.k, m, Dk, 0.0, Ps .+ Pb, dt; sink, w)
        eps = sink .* st.k
    else
        sink = [p.c_eps * sqrt(max(st.k[i], p.k_min)) / c.lm[i] for i in 1:nz]
        diffusion_step!(st.k, m, Dk, 0.0, Ps .+ Pb, dt; sink, w)
        eps = sink .* st.k
        st.eps .= eps
    end

    # dissipative heating
    for i in 1:nz
        st.theta[i] += dt * eps[i] / (p.cp * g.exn[i])
    end

    clip = 0.0
    for i in 1:nz
        kn = max(st.k[i], p.k_min)
        clip += m[i] * (kn - st.k[i])
        st.k[i] = kn
    end
    tau0 = hypot(Fu, Fv) / rho_s
    p.sfc_implicit == :explicit || (ustar = sqrt(tau0))   # realized friction velocity
    heights!(g, p, st)
    return (; ustar, wth0 = Fth / rho_s, F0 = Fth, tau0, Fface, c, Ps, Pb, eps, clip)
end

"""
    step!(p, g, st) -> diagnostics

Strang splitting `R(dt/2) ∘ I(dt) ∘ R(dt/2)` of the exact Coriolis rotation `R` and the
irreversible column physics `I`. Returns the surface fluxes, the closure, the production terms,
the work `W` of the geostrophic pressure gradient (kinetic energy change of the rotations), the
surface heat input `Q = c_p Π_s F_0 dt` (`F_0 = ρ_s <w'θ'>_0`) and the TKE added by the floor.
"""
function step!(p::Params, g::Grid, st::State)
    ke0 = kinetic(g, st)
    coriolis!(p, st, 0.5 * p.dt)
    W = kinetic(g, st) - ke0
    d = irreversible!(p, g, st)
    ke1 = kinetic(g, st)
    coriolis!(p, st, 0.5 * p.dt)
    W += kinetic(g, st) - ke1
    st.t += p.dt
    return (; d..., W, Q = p.cp * g.exn_s * d.F0 * p.dt)
end

# ------------------------------------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------------------------------------
"""Kinematic momentum-flux magnitude at the faces (face 1 = surface value u*²)."""
function stress(p::Params, g::ColumnGrid, st::ColumnState, Km, tau0)
    tau = zeros(g.nz + 1)
    tau[1] = tau0
    for f in 2:g.nz
        tau[f] = Km[f] * hypot(st.u[f] - st.u[f-1], st.v[f] - st.v[f-1]) / (g.zc[f] - g.zc[f-1])
    end
    return tau
end

"""Boundary-layer depth h = z(τ = 0.05 τ0)/0.95 (Beare et al. 2006), linearly interpolated between faces."""
function bl_depth(g::ColumnGrid, tau)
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
    zhour = Dict{Int,Vector{Float64}}(0 => copy(g.zc))
    d = nothing
    verbose && @printf("TKE.jl  %s  H = %g m  dz = %g m  dt = %g s  w = %g\n", p.closure, p.H,
                       p.H / p.nz, p.dt, p.w_impl)
    for n in 1:nsteps
        d = step!(p, g, st)
        W += d.W
        Q += d.Q
        clip += d.clip
        if n % ndiag == 0 || n == 1
            e = energy(p, g, st)
            tau = stress(p, g, st, d.c.Km, d.tau0)
            spd = hypot.(st.u, st.v)
            jmax = argmax(spd)
            push!(ts, (time_h = st.t / 3600, ustar = d.ustar, wth0 = d.wth0, h = bl_depth(g, tau),
                       theta_s = p.theta_sfc0 + p.cooling * st.t, theta1 = st.theta[1],
                       llj = spd[jmax], z_llj = g.zc[jmax],
                       turning = atand(st.v[1], st.u[1]) - atand(p.Vg, p.Ug),
                       KE = e.KE, TKE = e.TKE, H = e.H, E = e.E, IE = e.IE, PE = e.PE, PW = e.PW,
                       ztop = g.zf[end], W = W, Q = Q, clip = clip, res = e.E - e0.E - W - Q - clip))
        end
        if n % nhour == 0
            hr = n ÷ nhour
            hourly[hr] = copy(st)
            zhour[hr] = copy(g.zc)
            if verbose
                r = ts[end]
                @printf("hour %2d  u* = %.4f  <w'θ'>0 = %+.5f  h = %6.1f  jet %5.2f m/s at %5.1f m  res/|Q| = %.1e\n",
                        hr, r.ustar, r.wth0, r.h, r.llj, r.z_llj, r.res / max(abs(r.Q), 1e-30))
            end
        end
    end
    tau = stress(p, g, st, d.c.Km, d.tau0)
    wth = [d.Fface[f] / face_density(p, g, st, f) for f in 2:g.nz]
    flux = (; tau, wth = [d.wth0; wth; 0.0], Km = d.c.Km, Kh = d.c.Kh, Ri = d.c.Ri,
            lm = d.c.lm, Ps = d.Ps, Pb = d.Pb, eps = d.eps)
    return (; p, g, state = st, ts, hourly, zhour, flux)
end
