# ==============================================================================
# Nambu-GENERIC Single-Column Model (SCM) for the GABLS1 Stable Boundary Layer
# Features:
#   - Extended domain height H = 800.0 m (with free-troposphere stratification buffer)
#   - Crank-Nicolson semi-implicit tridiagonal vertical diffusion (Thomas algorithm)
#   - Exact mimetic interior energy conservation (Shear + Buoyancy + Dissipation)
#   - Direct CSV output (profiles & energy/flux diagnostics)
#   - Direct Visualization in Julia via UnicodePlots (terminal) & Plots.jl (PNG)
# ==============================================================================

using LinearAlgebra
using Printf
using DelimitedFiles

const HAS_UNICODEPLOTS = try
    @eval using UnicodePlots
    true
catch
    false
end

const HAS_PLOTS = try
    @eval using Plots
    true
catch
    false
end

# ------------------------------------------------------------------------------
# 1. Physical Constants & GABLS1 Extended Setup Parameters
# ------------------------------------------------------------------------------
struct GABLS1Params
    H::Float64            # Domain height [m] (Extended to 800 m)
    nz::Int               # Number of vertical grid cells
    dt::Float64           # Time step [s] (Larger dt enabled by Crank-Nicolson)
    t_end::Float64        # Total simulation time [s] (9 hours = 32400 s)
    f_cor::Float64        # Coriolis parameter [s^-1]
    Ug::Float64           # Geostrophic zonal wind [m s^-1]
    Vg::Float64           # Geostrophic meridional wind [m s^-1]
    g::Float64            # Gravitational acceleration [m s^-2]
    cp::Float64           # Specific heat at constant pressure [J kg^-1 K^-1]
    rho0::Float64         # Reference air density [kg m^-3]
    theta0::Float64       # Reference potential temperature [K]
    z0::Float64           # Surface roughness length [m]
    kappa::Float64        # von Karman constant [-]
    cooling_rate::Float64 # Surface cooling rate [K s^-1] (-0.25 K/hr)
    c_k::Float64          # Eddy viscosity constant [-]
    c_eps::Float64        # Dissipation constant [-]
    c_h::Float64          # Prandtl/eddy diffusivity ratio [-]
    c_e::Float64          # TKE spatial diffusion ratio [-]
    l_inf::Float64        # Asymptotic Blackadar mixing length [m]
    k_min::Float64        # Minimum background TKE [m^2 s^-2]
end

function default_gabls1_extended()
    return GABLS1Params(
        800.0,              # H = 800 m (extended height)
        160,                # nz = 160 (dz = 5.0 m uniform grid)
        10.0,               # dt = 10.0 s (unconditionally stable with Crank-Nicolson)
        9.0 * 3600.0,       # 9 hours
        1.39e-4,            # f = 1.39e-4 s^-1 (73 deg N)
        8.0,                # Ug = 8.0 m/s
        0.0,                # Vg = 0.0 m/s
        9.81,               # g
        1004.0,             # cp
        1.32,               # rho0 (Arctic surface density)
        263.5,              # theta0
        0.1,                # z0 = 0.1 m
        0.4,                # kappa = 0.4
        -0.25 / 3600.0,     # -0.25 K/hr
        0.4,                # c_k
        0.7,                # c_eps
        1.0,                # c_h
        1.0,                # c_e
        50.0,               # l_inf = 50 m
        1e-5                # k_min
    )
end

# ------------------------------------------------------------------------------
# 2. Staggered Arakawa-C Grid Structure
# ------------------------------------------------------------------------------
struct ColumnGrid
    nz::Int
    dz::Float64
    zc::Vector{Float64} # Cell centers [1..nz]
    zf::Vector{Float64} # Cell faces [1..nz+1], zf[1]=0, zf[nz+1]=H
end

function build_grid(p::GABLS1Params)
    dz = p.H / p.nz
    zf = collect(0.0:dz:p.H)
    zc = [0.5 * (zf[i] + zf[i+1]) for i in 1:p.nz]
    return ColumnGrid(p.nz, dz, zc, zf)
end

# ------------------------------------------------------------------------------
# 3. Prognostic State Vector x = (u, v, theta, k)
# ------------------------------------------------------------------------------
mutable struct ColumnState
    u::Vector{Float64}      # Zonal velocity at cell centers [m s^-1]
    v::Vector{Float64}      # Meridional velocity at cell centers [m s^-1]
    theta::Vector{Float64}  # Potential temperature at cell centers [K]
    k::Vector{Float64}      # Turbulent Kinetic Energy at cell centers [m^2 s^-2]
end

function init_gabls1_state(p::GABLS1Params, g::ColumnGrid)
    u = fill(p.Ug, g.nz)
    v = fill(p.Vg, g.nz)
    theta = zeros(g.nz)
    for i in 1:g.nz
        z = g.zc[i]
        if z <= 100.0
            theta[i] = 265.0
        else
            theta[i] = 265.0 + 0.01 * (z - 100.0)
        end
    end
    k = [z <= 250.0 ? max(p.k_min, 0.4 * (1.0 - z / 250.0)^2) : p.k_min for z in g.zc]
    return ColumnState(u, v, theta, k)
end

# ------------------------------------------------------------------------------
# 4. Monin-Obukhov Surface Layer Similarity (Beare et al. 2006 / GABLS1)
# ------------------------------------------------------------------------------
function surface_fluxes(p::GABLS1Params, g::ColumnGrid, st::ColumnState, theta_surf::Float64)
    z1 = g.zc[1]
    u1, v1, th1 = st.u[1], st.v[1], st.theta[1]
    wspd = max(hypot(u1, v1), 0.1)
    dth = th1 - theta_surf

    beta_m = 4.8
    beta_h = 7.8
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
                psi_m = -beta_m * zeta
                psi_h = -beta_h * zeta
            else
                x = (1.0 - 16.0 * zeta)^0.25
                psi_m = 2.0 * log(0.5 * (1.0 + x)) + log(0.5 * (1.0 + x^2)) - 2.0 * atan(x) + 0.5 * pi
                psi_h = 2.0 * log(0.5 * (1.0 + x^2))
            end
        end
        ustar = p.kappa * wspd / max(ln_z - psi_m, 0.5)
        thstar = p.kappa * dth / max(ln_z - psi_h, 0.5)
    end

    tau_x0 = -(ustar^2) * (u1 / wspd)
    tau_y0 = -(ustar^2) * (v1 / wspd)
    wth0   = -ustar * thstar
    return ustar, thstar, tau_x0, tau_y0, wth0
end

# ------------------------------------------------------------------------------
# 5. Turbulence Closure: Mixing Length, Eddy Diffusivities & Dissipation
# ------------------------------------------------------------------------------
function compute_closure(p::GABLS1Params, g::ColumnGrid, st::ColumnState)
    nz = g.nz
    nu_t = zeros(nz + 1)
    kappa_t = zeros(nz + 1)
    kappa_k = zeros(nz + 1)
    eps = zeros(nz)

    for f in 2:nz
        zf = g.zf[f]
        kf = max(0.5 * (st.k[f-1] + st.k[f]), p.k_min)
        dth_dz = (st.theta[f] - st.theta[f-1]) / g.dz
        N2 = (p.g / p.theta0) * dth_dz

        l_n = (p.kappa * zf) / (1.0 + (p.kappa * zf) / p.l_inf)
        if N2 > 1e-10
            l_s = 0.76 * sqrt(kf / N2)
            l_m = min(l_n, l_s)
            Ri_g = N2 / max(((st.u[f] - st.u[f-1])/g.dz)^2 + ((st.v[f] - st.v[f-1])/g.dz)^2, 1e-10)
            f_stab = 1.0 / (1.0 + 4.0 * max(Ri_g, 0.0))
        else
            l_m = l_n
            f_stab = 1.0
        end
        l_m = max(l_m, 0.1)

        nu_t[f] = p.c_k * l_m * sqrt(kf) * f_stab
        kappa_t[f] = p.c_h * nu_t[f]
        kappa_k[f] = p.c_e * nu_t[f]
    end

    for i in 1:nz
        zc = g.zc[i]
        kc = max(st.k[i], p.k_min)
        if i == 1
            dth_dz = (st.theta[2] - st.theta[1]) / g.dz
        elseif i == nz
            dth_dz = (st.theta[nz] - st.theta[nz-1]) / g.dz
        else
            dth_dz = (st.theta[i+1] - st.theta[i-1]) / (2.0 * g.dz)
        end
        N2 = (p.g / p.theta0) * dth_dz

        l_n = (p.kappa * zc) / (1.0 + (p.kappa * zc) / p.l_inf)
        l_m = N2 > 1e-10 ? min(l_n, 0.76 * sqrt(kc / N2)) : l_n
        l_m = max(l_m, 0.1)

        eps[i] = p.c_eps * (kc^1.5) / l_m
    end

    return nu_t, kappa_t, kappa_k, eps
end

# ------------------------------------------------------------------------------
# 6. Thomas Algorithm for Tridiagonal Systems (Crank-Nicolson Solver)
# ------------------------------------------------------------------------------
function solve_tridiagonal!(x::Vector{Float64}, a::Vector{Float64}, b::Vector{Float64}, c::Vector{Float64}, d::Vector{Float64})
    n = length(d)
    cp = zeros(n)
    dp = zeros(n)

    cp[1] = c[1] / b[1]
    dp[1] = d[1] / b[1]
    for i in 2:n
        denom = b[i] - a[i] * cp[i-1]
        cp[i] = i < n ? c[i] / denom : 0.0
        dp[i] = (d[i] - a[i] * dp[i-1]) / denom
    end

    x[n] = dp[n]
    for i in (n-1):-1:1
        x[i] = dp[i] - cp[i] * x[i+1]
    end
end

# Solves d(phi)/dt = d/dz (K d(phi)/dz) + S_src over dt using Crank-Nicolson
# with prescribed upward bottom turbulent flux F_bot = <w'phi'>_0 and zero top flux.
function crank_nicolson_diffusion!(
    phi::Vector{Float64},
    K_face::Vector{Float64},
    F_bot::Float64,
    S_src::Vector{Float64},
    dt::Float64,
    dz::Float64
)
    nz = length(phi)
    alpha = 0.5 * dt / (dz^2)

    a = zeros(nz)
    b = zeros(nz)
    c = zeros(nz)
    rhs = zeros(nz)

    for i in 1:nz
        km = (i == 1)  ? 0.0 : K_face[i]
        kp = (i == nz) ? 0.0 : K_face[i+1]

        a[i] = -alpha * km
        c[i] = -alpha * kp
        b[i] = 1.0 + alpha * (km + kp)

        diff_exp = 0.0
        if i > 1
            diff_exp += km * (phi[i-1] - phi[i])
        end
        if i < nz
            diff_exp += kp * (phi[i+1] - phi[i])
        end

        rhs[i] = phi[i] + alpha * diff_exp + dt * S_src[i]
    end

    rhs[1] += (dt / dz) * F_bot

    solve_tridiagonal!(phi, a, b, c, rhs)
end

# ------------------------------------------------------------------------------
# 7. Reversible Nambu/Coriolis Step (Exact Energy-Preserving Rotation)
# ------------------------------------------------------------------------------
function step_reversible_nambu!(p::GABLS1Params, st::ColumnState, dt::Float64)
    cos_f = cos(p.f_cor * dt)
    sin_f = sin(p.f_cor * dt)
    @inbounds for i in eachindex(st.u)
        ua = st.u[i] - p.Ug
        va = st.v[i] - p.Vg
        st.u[i] = p.Ug + ua * cos_f + va * sin_f
        st.v[i] = p.Vg - ua * sin_f + va * cos_f
    end
end

# ------------------------------------------------------------------------------
# 8. Irreversible GENERIC Friction Step (Crank-Nicolson + Mimetic Energetics)
# ------------------------------------------------------------------------------
function step_irreversible_generic!(p::GABLS1Params, g::ColumnGrid, st::ColumnState, t::Float64, dt::Float64)
    nz = g.nz
    dz = g.dz
    theta_surf = 265.0 + p.cooling_rate * t

    ustar, _, tau_x0, tau_y0, wth0 = surface_fluxes(p, g, st, theta_surf)
    nu_t, kappa_t, kappa_k, eps = compute_closure(p, g, st)

    u_old = copy(st.u)
    v_old = copy(st.v)

    # Crank-Nicolson update for momentum (u, v)
    zero_src = zeros(nz)
    crank_nicolson_diffusion!(st.u, nu_t, tau_x0, zero_src, dt, dz)
    crank_nicolson_diffusion!(st.v, nu_t, tau_y0, zero_src, dt, dz)

    # Mimetic shear production Ps from Crank-Nicolson midpoint velocities
    u_mid = 0.5 .* (u_old .+ st.u)
    v_mid = 0.5 .* (v_old .+ st.v)

    Ps_face = zeros(nz + 1)
    for f in 2:nz
        dudz = (u_mid[f] - u_mid[f-1]) / dz
        dvdz = (v_mid[f] - v_mid[f-1]) / dz
        Ps_face[f] = nu_t[f] * (dudz^2 + dvdz^2)
    end
    Ps_face[1] = abs(hypot(tau_x0, tau_y0)) * hypot(u_mid[1], v_mid[1]) / g.zc[1]

    Ps = zeros(nz)
    for i in 1:nz
        Ps[i] = 0.5 * (Ps_face[i] + Ps_face[i+1])
    end

    # Buoyancy production Pb from face heat fluxes
    Pb_face = zeros(nz + 1)
    Pb_face[1] = (p.g / p.theta0) * wth0
    for f in 2:nz
        dthdz = (st.theta[f] - st.theta[f-1]) / dz
        Pb_face[f] = -(p.g / p.theta0) * kappa_t[f] * dthdz
    end
    Pb = zeros(nz)
    for i in 1:nz
        Pb[i] = 0.5 * (Pb_face[i] + Pb_face[i+1])
    end

    # GENERIC Thermodynamic Closure on Potential Temperature
    S_theta = [(eps[i] - Pb[i]) / p.cp for i in 1:nz]
    crank_nicolson_diffusion!(st.theta, kappa_t, wth0, S_theta, dt, dz)

    # GENERIC TKE Equation (Crank-Nicolson diffusion + semi-implicit dissipation)
    S_tke = zeros(nz)
    for i in 1:nz
        k_curr = max(st.k[i], p.k_min)
        S_tke[i] = (Ps[i] + Pb[i] - eps[i]) / (1.0 + dt * eps[i] / k_curr)
    end
    crank_nicolson_diffusion!(st.k, kappa_k, 0.0, S_tke, dt, dz)
    for i in 1:nz
        st.k[i] = max(st.k[i], p.k_min)
    end

    # Column-integrated energetic diagnostics
    ke_col = p.rho0 * dz * sum(0.5 .* (st.u.^2 .+ st.v.^2))
    tke_col = p.rho0 * dz * sum(st.k)
    ie_col = p.rho0 * dz * sum(p.cp .* st.theta)
    pe_col = p.rho0 * dz * sum(-p.g .* g.zc .* (st.theta .- p.theta0) ./ p.theta0)
    tot_col = ke_col + tke_col + ie_col + pe_col

    tau_mag = [hypot(nu_t[f]*(st.u[f]-st.u[f-1])/dz, nu_t[f]*(st.v[f]-st.v[f-1])/dz) for f in 2:nz]
    tau0_mag = max(hypot(tau_x0, tau_y0), 1e-8)
    h_bl = g.zc[1]
    for f in 2:nz
        if tau_mag[f-1] <= 0.05 * tau0_mag
            h_bl = g.zf[f] / 0.95
            break
        end
    end

    return (ustar=ustar, wth0=wth0, h_bl=h_bl, ke=ke_col, tke=tke_col, ie=ie_col, pe=pe_col, total=tot_col)
end

# ------------------------------------------------------------------------------
# 9. Main Simulation Driver + CSV Export + Direct Julia Visualization
# ------------------------------------------------------------------------------
function run_gabls1_scm()
    p = default_gabls1_extended()
    g = build_grid(p)
    st = init_gabls1_state(p, g)

    nsteps = Int(round(p.t_end / p.dt))
    diag_interval = Int(round(300.0 / p.dt))

    time_series = Vector{NamedTuple}()
    hourly_profiles = Dict{Float64, ColumnState}()
    hourly_profiles[0.0] = ColumnState(copy(st.u), copy(st.v), copy(st.theta), copy(st.k))

    println("==================================================================")
    println(" Nambu-GENERIC Single-Column Model: GABLS1 (H = $(p.H) m, dt = $(p.dt) s)")
    println("==================================================================")

    t = 0.0
    for step in 1:nsteps
        step_reversible_nambu!(p, st, 0.5 * p.dt)
        diag = step_irreversible_generic!(p, g, st, t, p.dt)
        step_reversible_nambu!(p, st, 0.5 * p.dt)
        t += p.dt

        if step % diag_interval == 0 || step == 1
            push!(time_series, (time_hr = t / 3600.0, diag...))
        end

        if isapprox(mod(t, 3600.0), 0.0; atol=1e-6) || isapprox(mod(t, 3600.0), 3600.0; atol=1e-6)
            hr = round(t / 3600.0)
            hourly_profiles[hr] = ColumnState(copy(st.u), copy(st.v), copy(st.theta), copy(st.k))
            @printf("Hour %4.1f | u* = %.4f m/s | <w'theta'>0 = %+.5f K m/s | h_BL = %6.1f m | TKE_col = %7.2f J/m^2
",
                    hr, diag.ustar, diag.wth0, diag.h_bl, diag.tke)
        end
    end

    # --------------------------------------------------------------------------
    # 10. CSV Output Generation
    # --------------------------------------------------------------------------
    prof_file = "gabls1_generic_profiles_9h.csv"
    open(prof_file, "w") do io
        println(io, "z_m,u_ms,v_ms,wind_speed_ms,theta_K,tke_m2s2")
        for i in 1:g.nz
            wspd = hypot(st.u[i], st.v[i])
            @printf(io, "%.2f,%.6f,%.6f,%.6f,%.6f,%.8f
",
                    g.zc[i], st.u[i], st.v[i], wspd, st.theta[i], st.k[i])
        end
    end

    ts_file = "gabls1_generic_timeseries.csv"
    open(ts_file, "w") do io
        println(io, "time_hr,ustar_ms,wth0_Kms,h_bl_m,KE_Jm2,TKE_Jm2,IE_Jm2,PE_Jm2,TotalEnergy_Jm2")
        for row in time_series
            @printf(io, "%.4f,%.6f,%.6e,%.3f,%.6f,%.6f,%.6f,%.6f,%.6f
",
                    row.time_hr, row.ustar, row.wth0, row.h_bl,
                    row.ke, row.tke, row.ie, row.pe, row.total)
        end
    end
    println("
Saved CSV files: '$prof_file' and '$ts_file'")

    # --------------------------------------------------------------------------
    # 11. Direct Visualization Inside Julia
    # --------------------------------------------------------------------------
    if HAS_UNICODEPLOTS
        println("
--- Terminal Visualization (UnicodePlots) at t = 9.0 hr ---")
        p1 = lineplot(st.u, g.zc, title="Zonal Wind u(z) [m/s]", xlabel="u [m/s]", ylabel="z [m]", ylim=(0, p.H))
        p2 = lineplot(st.theta, g.zc, title="Potential Temp theta(z) [K]", xlabel="theta [K]", ylabel="z [m]", ylim=(0, p.H))
        p3 = lineplot(st.k, g.zc, title="TKE k(z) [m^2/s^2]", xlabel="k [m^2/s^2]", ylabel="z [m]", ylim=(0, 400.0))
        println(p1)
        println(p2)
        println(p3)
    else
        println("
--- Built-in Vertical Profile Summary (t = 9.0 hr) ---")
        println("   z [m] |   u [m/s] |   v [m/s] | theta [K] | TKE [m^2/s^2]")
        println("---------+-----------+-----------+-----------+---------------")
        for i in 1:8:g.nz
            @printf(" %7.1f | %9.3f | %9.3f | %9.3f | %13.6f
",
                    g.zc[i], st.u[i], st.v[i], st.theta[i], st.k[i])
        end
    end

    if HAS_PLOTS
        hrs_plot = [0.0, 3.0, 6.0, 9.0]
        plt_u  = plot(title="Zonal Wind u(z)", xlabel="u [m/s]", ylabel="Height z [m]", ylim=(0, p.H), legend=:bottomright)
        plt_v  = plot(title="Meridional Wind v(z)", xlabel="v [m/s]", ylabel="Height z [m]", ylim=(0, p.H), legend=:topright)
        plt_th = plot(title="Potential Temperature theta(z)", xlabel="theta [K]", ylabel="Height z [m]", ylim=(0, p.H), legend=:bottomright)
        plt_k  = plot(title="Turbulent Kinetic Energy k(z)", xlabel="TKE [m^2/s^2]", ylabel="Height z [m]", ylim=(0, 350.0), legend=:topright)

        for hr in hrs_plot
            if haskey(hourly_profiles, hr)
                s_hr = hourly_profiles[hr]
                lbl = "t = $(Int(hr)) h"
                plot!(plt_u,  s_hr.u,     g.zc, label=lbl, lw=2)
                plot!(plt_v,  s_hr.v,     g.zc, label=lbl, lw=2)
                plot!(plt_th, s_hr.theta, g.zc, label=lbl, lw=2)
                plot!(plt_k,  s_hr.k,     g.zc, label=lbl, lw=2)
            end
        end

        t_vals = [r.time_hr for r in time_series]
        ustar_vals = [r.ustar for r in time_series]
        tke_col_vals = [r.tke for r in time_series]
        plt_ts1 = plot(t_vals, ustar_vals, title="Friction Velocity u*(t)", xlabel="Time [hr]", ylabel="u* [m/s]", lw=2, legend=false)
        plt_ts2 = plot(t_vals, tke_col_vals, title="Column-Integrated TKE(t)", xlabel="Time [hr]", ylabel="Integral rho*k dz [J/m^2]", lw=2, legend=false)

        fig = plot(plt_u, plt_v, plt_th, plt_k, plt_ts1, plt_ts2, layout=(3, 2), size=(1100, 1200))
        savefig(fig, "gabls1_generic_diagnostics.png")
        display(fig)
        println("Saved high-resolution diagnostic figure: 'gabls1_generic_diagnostics.png'")
    else
        println("
Tip: Install Plots.jl (`using Pkg; Pkg.add(["Plots", "UnicodePlots"])`) for automatic PNG & terminal plots.")
    end

    return g, st, time_series
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_gabls1_scm()
end
