# ==========================================================================================
# Moist compressible column on fixed heights
# ==========================================================================================
#
# State (CutKA with thvar = :energy, and the state of the GENERIC formulation): ρ, ρ_v, ρ_c and the
# internal energy density E = ρe at the centres (ρ_d = ρ - ρ_v - ρ_c), u, v, k, ε per unit mass, W = ρw
# at the faces. Rankine–Kirchhoff moist air (ideal dry air and vapour, liquid without volume); latent
# energy is part of E through the reference energies of the phases. No saturation adjustment: ρ_v and
# ρ_c are separate and condensation is the Fischer–Burmeister relaxation (the non-equilibrium
# condensation block of the GENERIC note), integrated implicitly at constant E.
#
# Reversible part (off-centred midpoint rule, Newton): mass, vapour, condensate and internal energy
# are transported with the mass flux W_α and the face values of the midpoint state; the internal
# energy has the pressure work -p* δw and the momentum the force -δp* - g ρ_f, with p* the pressure of
# the state at the level α. Summation by parts makes the exchange between kinetic, internal and
# potential energy exact for every α; the damped kinetic energy (α - 1/2) Σ Δz_f ΔW²/ρ_f heats the
# cells. Since E is linear in the energy, no discrete gradient is needed.
#
# Irreversible part at fixed ρ: momentum, k, ε as in the dry columns; turbulent mixing of the moist
# entropy σ and of q_v, q_c with one diffusivity (GENERIC M_mix with W = (ρK/T) H⁻¹): fluxes J_σ, j_v,
# j_c; the internal energy receives -δJ_h + v_d δp with J_h = T J_σ + Δμ_v j_v + Δμ_c j_c, the TKE the
# pressure work of the drift P_b = -v_d δp, v_d = υ_σ J_σ + υ_v j_v + υ_c j_c (exact frozen-composition
# coefficients); dissipation heats E by ρ ε Δt. Every energy exchange is written as a difference of
# the same face quantities, so the column energy changes only by the boundary and forcing terms.
#
# EDMF plumes (updraft, cloud-top downdraft) are non-local GENERIC exchanges (see the section of the
# plumes): each cell mixes isobarically with parcels (detrained plume air, compensating environment
# air) of the same mass it gives away; parcels move adiabatically, the enthalpy is mixed exactly,
# so the convexity of h(σ, q; p) gives a non-negative entropy production, and the enthalpy change of
# the adiabatic displacements (the buoyancy work) goes to the TKE. Surface fluxes are a boundary
# port, radiation and large-scale forcing external terms. The step records the entropy budget
# (surface input, external change, productions of eddy diffusion, mass flux, dissipation and
# condensation).

"""
    MoistCase(; kw...)

Rankine–Kirchhoff constants (dry air from [`Params`](@ref)), the condensation time scale `tau_c`,
the initial profiles and the forcing of a moist column case. Surface `sfc = :prescribed` (kinematic
fluxes `wth0` [K m/s], `wq0` [m/s] and friction velocity `ustar`) or `sfc = :most` (Monin–Obukhov
with the density potential temperature of the first level and `theta_s(t)`, no evaporation).
"""
Base.@kwdef struct MoistCase{F1,F2,F3,F4,F5,F6,F7,F8,F9,F10,F11,F12}
    Rv::Float64 = 461.5
    cpv::Float64 = 1846.0
    cl::Float64 = 4219.0
    L0::Float64 = 2.5008e6
    T0::Float64 = 273.16
    e0::Float64 = 611.657
    tau_c::Float64 = 10.0           # condensation relaxation time [s]
    p_s::Float64 = 1.015e5          # initial surface pressure [Pa]
    f::Float64 = 0.376e-4           # Coriolis parameter [1/s]
    ug::F1 = z -> -10.0 + 1.8e-3 * z
    vg::F2 = z -> 0.0
    w_ls::F3 = z -> 0.0             # large-scale vertical velocity [m/s] (subsidence of σ, q_v, q_c)
    dthdt_rad::F4 = z -> 0.0        # radiative tendency of θ [K/s]
    dqdt_ls::F5 = z -> 0.0          # large-scale moisture tendency [1/s]
    sfc::Symbol = :prescribed
    wth0::Float64 = 8e-3
    wq0::Float64 = 5.2e-5
    ustar::Float64 = 0.28
    theta_s::F6 = t -> 300.4        # surface potential temperature (sfc = :most; T_s of the vapour enthalpy)
    theta_l::F7 = z -> 300.0        # initial liquid-water potential temperature [K]
    q_t::F8 = z -> 0.0              # initial total water [kg/kg] (initially all vapour)
    u0::F9 = z -> 0.0
    v0::F10 = z -> 0.0
    tke0::F11 = z -> 0.0
    # EDMF: one diagnostic steady updraft (Siebesma et al. 2007) of σ and q_t
    edmf::Bool = false
    a_u::Float64 = 0.065            # updraft area fraction (one set for BOMEX and DYCOMS with c_pk = 0.15)
    beta_u::Float64 = 0.3           # surface excess φ_u - φ̄ = β <w'φ'>_0/σ_w
    c_ent::Float64 = 0.4            # entrainment ε = c_ent/z + ent0 [1/m]
    ent0::Float64 = 1e-3
    a_b::Float64 = 1.0              # updraft velocity: d(w_u²/2)/dz = a_b B - b_w ε w_u²
    b_w::Float64 = 2.0
    det_c::Float64 = 2e-3           # net detrainment of the cloudy updraft, ∂z ln M = -det_c [1/m]
    # surface heat fluxes in W/m² (sfc = :prescribed; NaN: use wth0, wq0)
    shf::Float64 = NaN
    lhf::Float64 = NaN
    moist_sfc::Bool = false         # sfc = :most: evaporation/dew to a saturated surface at θ_s
    radiation::F12 = nothing        # (p, mc, g, st) -> net upward radiative flux at the faces [W/m²]
    # cloud-top downdraft driven by the radiative cooling of the cloud top (needs `radiation`)
    downdraft::Bool = false
    a_d::Float64 = 0.1              # downdraft area fraction
    beta_d::Float64 = 0.3           # initial deficit σ_d - σ̄ = -β_d ΔF/(ρ T σ_w,d)
    c_wd::Float64 = 0.5             # σ_w,d = c_wd w*_d, w*_d = (g ΔF z_ct/(ρ c_p T))^(1/3)
    # saturated buoyancy frequency (Durran & Klemp 1982) at faces below a cloudy cell in the closure
    n2_sat::Bool = false
    # saturated (phase-equilibrium) drift work of the eddy diffusion in cloudy faces, weighted by the
    # cloud fraction and Da/(1 + Da), Da = (k/ε)/τ_c, limited by the frozen entropy production of the face
    sat_drift::Bool = false
    # mass flux as GENERIC exchanges (:exchange) or the earlier face-flux form (:flux, for comparison)
    mf_form::Symbol = :exchange
    # fraction of the (positive) plume buoyancy work that goes to the TKE; the rest is dissipated in the
    # plumes and heats the cells (negative work is always taken from the TKE)
    c_pk::Float64 = 0.15
    # extra detrainment of the cloudy updraft near its cloud base z_cb: δ = det_c + det_cb/(z - z_cb + l_cb)
    det_cb::Float64 = 0.2
    l_cb::Float64 = 100.0
    # updraft closure: :siebesma (ε = c_ent/z + ent0, prescribed net detrainment, fixed area a_u) or
    # :clima (diagnostic version of the CliMA extended EDMF: dynamical entrainment/detrainment from
    # buoyancy and moisture deficit, Cohen et al. 2020; turbulent entrainment; variable area; pressure
    # closure with buoyancy reduction, advection and drag, He et al. 2020 / Lopez-Gomez et al. 2020)
    mf_closure::Symbol = :siebesma
    a_s::Float64 = 0.04             # :clima surface area fraction (CliMA: 0.1; 0.04 calibrated here)
    c_eps::Float64 = 0.13           # dynamical entrainment ∝ c_ε D_ε, detrainment ∝ c_ε D_δ
    c_del::Float64 = 0.52           # moisture-deficit term c_δ M
    c_lam::Float64 = 0.3            # λ = min(|Δb|/Δw, c_λ |Δb|/√e)
    beta_rh::Float64 = 2.0          # M = max(RH_1^β - RH_2^β, 0)^(1/β)
    mu0::Float64 = 4e-4             # logistic scale of μ = Δb (χ - a)/Δw [1/s]
    chi_u::Float64 = 0.25           # updraft fraction of the mixtures
    c_gam::Float64 = 0.075          # turbulent entrainment ε_t = 2 c_γ √e/(w H)
    alpha_b::Float64 = 0.12         # pressure: buoyancy reduction
    alpha_a::Float64 = 0.1          # pressure: advection
    alpha_d::Float64 = 10.0         # pressure: drag α_d w²/H
    H_min::Float64 = 500.0          # minimum plume scale H [m]
    a_max::Float64 = 0.9            # maximum updraft area fraction
    # subgrid cloud fraction of the environment: saturation deficit s with a prognostic variance
    # (transport, eddy diffusion, production by gradients and detrainment of plume air, dissipation
    # over c_sgs k/ε)
    sgs_cloud::Bool = true
    c_sgs::Float64 = 0.5
    # distribution of s: :gauss, or :gamma (shifted gamma s = s̄ + σ(Y - k)/√k, Y ~ Γ(k, 1), skewness 2/√k;
    # k = sgs_shape, 1: exponential)
    sgs_pdf::Symbol = :gamma
    sgs_shape::Float64 = 0.25
end

"""
BOMEX (Siebesma et al. 2003): trade-wind shallow cumulus, 6 h, prescribed surface fluxes,
subsidence, radiative cooling, moisture sink and geostrophic wind.
"""
function bomex(; edmf::Bool = true, kw...)
    lin(z, z1, f1, z2, f2) = f1 + (f2 - f1) * (z - z1) / (z2 - z1)
    θl(z) = z <= 520 ? 298.7 : z <= 1480 ? lin(z, 520, 298.7, 1480, 302.4) :
            z <= 2000 ? lin(z, 1480, 302.4, 2000, 308.2) : lin(z, 2000, 308.2, 3000, 311.85)
    qt(z) = 1e-3 * (z <= 520 ? lin(z, 0, 17.0, 520, 16.3) : z <= 1480 ? lin(z, 520, 16.3, 1480, 10.7) :
                    z <= 2000 ? lin(z, 1480, 10.7, 2000, 4.2) : lin(z, 2000, 4.2, 3000, 3.0))
    u(z) = z <= 700 ? -8.75 : -8.75 + 1.8e-3 * (z - 700)
    wls(z) = z <= 1500 ? -0.0065 * z / 1500 : z <= 2100 ? -0.0065 * (1 - (z - 1500) / 600) : 0.0
    rad(z) = z <= 1500 ? -2.315e-5 : z <= 2500 ? -2.315e-5 * (1 - (z - 1500) / 1000) : 0.0
    dq(z) = z <= 300 ? -1.2e-8 : z <= 500 ? -1.2e-8 * (1 - (z - 300) / 200) : 0.0
    return MoistCase(; p_s = 1.015e5, f = 0.376e-4, ug = z -> -10.0 + 1.8e-3 * z, vg = z -> 0.0,
                     w_ls = wls, dthdt_rad = rad, dqdt_ls = dq, sfc = :prescribed, wth0 = 8e-3,
                     wq0 = 5.2e-5, ustar = 0.28, theta_s = t -> 300.4, theta_l = θl, q_t = qt, u0 = u,
                     v0 = z -> 0.0, tke0 = z -> max(1 - z / 3000, 0.0), edmf, kw...)
end

"""
Idealized longwave radiation of DYCOMS-II (Stevens et al. 2005), net upward flux at the faces:
`F = F0 exp(-Q(z,∞)) + F1 exp(-Q(0,z)) + ρ_i c_p D α_z ((z - z_i)^(4/3)/4 + z_i (z - z_i)^(1/3))`,
`Q = κ ∫ρ_c dz`, the last term above the inversion `z_i` (highest level with q_t ≥ 8 g/kg).
"""
function dycoms_radiation(p::Params, mc::MoistCase, g::ZGrid, st;
                          F0 = 70.0, F1 = 22.0, κ = 85.0, D = 3.75e-6, αz = 1.0)
    nz = g.nz
    Qb = zeros(nz + 1)
    for i in 1:nz
        Qb[i+1] = Qb[i] + κ * st.rc[i] * g.dz[i]
    end
    k = findlast(i -> (st.rv[i] + st.rc[i]) / st.rho[i] >= 8e-3, 1:nz)
    zi, ρi = k === nothing ? (g.zc[1], st.rho[1]) : (g.zc[k], st.rho[k])
    F = zeros(nz + 1)
    for f in 1:nz+1
        z = g.zf[f]
        F[f] = F0 * exp(-(Qb[end] - Qb[f])) + F1 * exp(-Qb[f])
        z > zi && (F[f] += ρi * p.cp * D * αz * (cbrt(z - zi)^4 / 4 + zi * cbrt(z - zi)))
    end
    return F
end

"""Inversion height of DYCOMS: highest cell centre with q_t ≥ 8 g/kg [m]."""
function inversion_height(g::ZGrid, st; q = 8e-3)
    k = findlast(i -> (st.rv[i] + st.rc[i]) / st.rho[i] >= q, 1:g.nz)
    return k === nothing ? NaN : g.zc[k]
end

"""
DYCOMS-II RF01 (Stevens et al. 2005): nocturnal marine stratocumulus, 4 h, prescribed surface
fluxes 15 and 115 W/m², u* = 0.25 m/s, subsidence D z, idealized longwave radiation, f = 7.62e-5.
EDMF updraft and cloud-top downdraft by default, with the same updraft parameters as BOMEX.
"""
function dycoms_rf01(; edmf::Bool = true, downdraft::Bool = true, kw...)
    D = 3.75e-6
    θl(z) = z <= 840 ? 289.0 : 297.5 + cbrt(z - 840)
    qt(z) = z <= 840 ? 9e-3 : 1.5e-3
    return MoistCase(; p_s = 1.0178e5, f = 7.62e-5, ug = z -> 7.0, vg = z -> -5.5, w_ls = z -> -D * z,
                     sfc = :prescribed, shf = 15.0, lhf = 115.0, ustar = 0.25, theta_l = θl, q_t = qt,
                     u0 = z -> 7.0, v0 = z -> -5.5, tke0 = z -> z <= 800 ? 1 - z / 1000 : 0.0,
                     radiation = dycoms_radiation, edmf, downdraft, kw...)
end
"""Parameters of DYCOMS-II RF01 for the column: 1500 m, Δz = 10 m, Δt = 5 s, 4 h."""
dycoms_params(; kw...) = Params(; H = 1500.0, nz = 150, dt = 5.0, t_end = 4 * 3600.0, dt_diag = 300.0, kw...)

"""
Convective boundary layer of Soares et al. (2004), the reference case of EDMF: θ = 300 K up to 1350 m,
2 K/km above, surface fluxes <w'θ'> = 0.06 K m/s and <w'q'> = 2.5e-5 m/s, u* = 0.28 m/s, no wind, 8 h.
"""
function soares(; edmf::Bool = true, kw...)
    θl(z) = z <= 1350 ? 300.0 : 300.0 + 2e-3 * (z - 1350)
    qt(z) = z <= 1350 ? 5e-3 - 3.7e-7 * z : 5e-3 - 3.7e-7 * 1350 - 9.4e-7 * (z - 1350)
    return MoistCase(; p_s = 1.0e5, f = 0.0, ug = z -> 0.01, vg = z -> 0.0, sfc = :prescribed,
                     wth0 = 0.06, wq0 = 2.5e-5, ustar = 0.28, theta_l = θl, q_t = qt, u0 = z -> 0.01,
                     tke0 = z -> z <= 1600 ? 0.1 * 1.46^2 * (1 - z / 1600) : 0.0, edmf, kw...)
end
"""Parameters of the Soares case: 3000 m, Δz = 25 m, Δt = 10 s, 8 h."""
soares_params(; kw...) = Params(; H = 3000.0, nz = 120, dt = 10.0, t_end = 8 * 3600.0, dt_diag = 600.0, kw...)

"""
Radiation fog in the GABLS1 set-up: GABLS1 with humid air (relative humidity `rh` of the initial
temperature) and a saturated cooling surface (dew); no EDMF.
"""
function gabls1_fog(p::Params = gabls1(); rh = 0.97, kw...)
    mc0 = gabls1_moist(p)
    κ = p.Rd / p.cp
    qt(z) = begin
        θ = theta_init(z)
        pr = p.p_s * (1 - p.g * z / (p.cp * θ))^(1 / κ)   # dry adiabatic estimate of p(z)
        T = θ * (pr / p.p00)^κ
        rh * esat(mc0, T) * p.Rd / (mc0.Rv * pr)
    end
    return MoistCase(; p_s = p.p_s, f = p.f, ug = z -> p.Ug, vg = z -> p.Vg, sfc = :most, moist_sfc = true,
                     theta_s = t -> p.theta_sfc0 + p.cooling * t, theta_l = theta_init, q_t = qt,
                     u0 = z -> p.Ug, v0 = z -> p.Vg,
                     tke0 = z -> z <= 250.0 ? 0.4 * (1.0 - z / 250.0)^p.tke0_exp : 0.0, kw...)
end

"""Parameters of BOMEX for the column: 3000 m, Δz = 40 m, Δt = 10 s, 6 h."""
bomex_params(; kw...) = Params(; H = 3000.0, nz = 75, dt = 10.0, t_end = 6 * 3600.0, dt_diag = 600.0, kw...)

"""
Moist GABLS1 set-up without water (dry limit of the moist column): Monin–Obukhov surface with the
cooling surface, constant geostrophic wind, explicit surface fluxes.
"""
gabls1_moist(p::Params = gabls1(); kw...) =
    MoistCase(; p_s = p.p_s, f = p.f, ug = z -> p.Ug, vg = z -> p.Vg, sfc = :most, wq0 = 0.0,
              theta_s = t -> p.theta_sfc0 + p.cooling * t, theta_l = theta_init, q_t = z -> 0.0,
              u0 = z -> p.Ug, v0 = z -> p.Vg,
              tke0 = z -> z <= 250.0 ? 0.4 * (1.0 - z / 250.0)^p.tke0_exp : 0.0, kw...)

"""Prognostic state of the moist z column (θ = θ_ρ, the density potential temperature, for the closure)."""
mutable struct MZState <: ColumnState
    rho::Vector{Float64}
    rv::Vector{Float64}
    rc::Vector{Float64}
    E::Vector{Float64}
    W::Vector{Float64}
    u::Vector{Float64}
    v::Vector{Float64}
    theta::Vector{Float64}
    k::Vector{Float64}
    eps::Vector{Float64}
    sv::Vector{Float64}             # variance of the environment saturation deficit [kg²/kg²] (sgs_cloud)
    mu::Vector{Float64}             # prognostic updraft (mf_closure = :clima_prog): mass per cell [kg/m²],
    su::Vector{Float64}             #   specific entropy [J/(kg K)], vapour and condensate [kg/kg],
    qvu::Vector{Float64}
    qcu::Vector{Float64}
    wu::Vector{Float64}             #   vertical velocity [m/s]
    t::Float64
end
Base.copy(s::MZState) = MZState(copy(s.rho), copy(s.rv), copy(s.rc), copy(s.E), copy(s.W), copy(s.u),
                                copy(s.v), copy(s.theta), copy(s.k), copy(s.eps), copy(s.sv), copy(s.mu),
                                copy(s.su), copy(s.qvu), copy(s.qcu), copy(s.wu), s.t)

# ------------------------------------------------------------------------------------------
# Rankine–Kirchhoff thermodynamics in (ρ_d, ρ_v, ρ_c, E)
# ------------------------------------------------------------------------------------------
@inline cvm_density(p::Params, mc::MoistCase, ρd, ρv, ρc) =
    (p.cp - p.Rd) * ρd + (mc.cpv - mc.Rv) * ρv + mc.cl * ρc

"""Internal energy density `E = c_vm (T - T0) - R_d T0 ρ_d + (L0 - R_v T0) ρ_v` (u_α = h_α - p_α/ρ_α)."""
@inline ie_moist(p::Params, mc::MoistCase, T, ρd, ρv, ρc) =
    cvm_density(p, mc, ρd, ρv, ρc) * (T - mc.T0) - p.Rd * mc.T0 * ρd + (mc.L0 - mc.Rv * mc.T0) * ρv

"""Temperature of the state (E is linear in T)."""
@inline temperature(p::Params, mc::MoistCase, ρd, ρv, ρc, E) =
    mc.T0 + (E + p.Rd * mc.T0 * ρd - (mc.L0 - mc.Rv * mc.T0) * ρv) / cvm_density(p, mc, ρd, ρv, ρc)

"""Pressure `p = (R_d ρ_d + R_v ρ_v) T`."""
@inline pressure_moist(p::Params, mc::MoistCase, ρd, ρv, ρc, E) =
    (p.Rd * ρd + mc.Rv * ρv) * temperature(p, mc, ρd, ρv, ρc, E)

"""Saturation vapour pressure of the Rankine–Kirchhoff model (exact Clausius–Clapeyron)."""
@inline function esat(mc::MoistCase, T)
    dc = mc.cpv - mc.cl
    return mc.e0 * (T / mc.T0)^(dc / mc.Rv) * exp((mc.L0 - dc * mc.T0) / mc.Rv * (1 / mc.T0 - 1 / T))
end

"""Specific entropies σ_d, σ_v, σ_l of the components at T and the partial pressures."""
@inline function component_entropies(p::Params, mc::MoistCase, T, ρd, ρv)
    lT = log(T / mc.T0)
    σd = p.cp * lT - p.Rd * log(ρd * p.Rd * T / p.p00)
    σv = ρv > 0 ? mc.L0 / mc.T0 + mc.cpv * lT - mc.Rv * log(ρv * mc.Rv * T / mc.e0) : 0.0
    σl = mc.cl * lT
    return σd, σv, σl
end

"""Entropy density `s = ρ_d σ_d + ρ_v σ_v + ρ_c σ_l` [J/(K m³)]."""
@inline function entropy_density(p::Params, mc::MoistCase, T, ρd, ρv, ρc)
    σd, σv, σl = component_entropies(p, mc, T, ρd, ρv)
    return ρd * σd + ρv * σv + ρc * σl
end

"""
Mixing coefficients of a cell at fixed pressure and frozen composition:
`(T, p, Δμ_v, Δμ_c, υ_σ, υ_v, υ_c, σ)` with Δμ_α = μ_α - μ_d, υ_σ = υ/c_pm,
υ_v = (R_v - R_d)T/p - (σ_v - σ_d) υ_σ, υ_c = -R_d T/p - (σ_l - σ_d) υ_σ.
"""
function mixing_coefficients(p::Params, mc::MoistCase, ρ, ρv, ρc, E)
    ρd = ρ - ρv - ρc
    T = temperature(p, mc, ρd, ρv, ρc, E)
    pr = (p.Rd * ρd + mc.Rv * ρv) * T
    σd, σv, σl = component_entropies(p, mc, T, ρd, ρv)
    hd = p.cp * (T - mc.T0)
    hv = mc.L0 + mc.cpv * (T - mc.T0)
    hl = mc.cl * (T - mc.T0)
    μd, μv, μl = hd - T * σd, hv - T * σv, hl - T * σl
    cpm = (p.cp * ρd + mc.cpv * ρv + mc.cl * ρc) / ρ
    υσ = 1 / (ρ * cpm)
    υv = (mc.Rv - p.Rd) * T / pr - (σv - σd) * υσ
    υc = -p.Rd * T / pr - (σl - σd) * υσ
    σ = (ρd * σd + ρv * σv + ρc * σl) / ρ
    return (; T, p = pr, Δμv = μv - μd, Δμc = μl - μd, υσ, υv, υc, σ, cpm)
end

"""Density potential temperature `θ_ρ = p/(R_d ρ) (p00/p)^(R_d/c_pd)`."""
@inline theta_rho(p::Params, ρ, pr) = pr / (p.Rd * ρ) * (p.p00 / pr)^(p.Rd / p.cp)

"""Temperature with the entropy density s at fixed densities (Newton, ds/dT = c_vm/T)."""
function temperature_of_entropy(p::Params, mc::MoistCase, s, ρd, ρv, ρc, T)
    C = cvm_density(p, mc, ρd, ρv, ρc)
    for _ in 1:30
        dT = (entropy_density(p, mc, T, ρd, ρv, ρc) - s) * T / C
        T -= dT
        abs(dT) < 1e-13 * T && break
    end
    return T
end

function set_theta!(p::Params, mc::MoistCase, st::MZState)
    for i in eachindex(st.rho)
        ρd = st.rho[i] - st.rv[i] - st.rc[i]
        st.theta[i] = theta_rho(p, st.rho[i], pressure_moist(p, mc, ρd, st.rv[i], st.rc[i], st.E[i]))
    end
    return st
end

pressures(p::Params, mc::MoistCase, st::MZState) =
    [pressure_moist(p, mc, st.rho[i] - st.rv[i] - st.rc[i], st.rv[i], st.rc[i], st.E[i]) for i in eachindex(st.rho)]

# ------------------------------------------------------------------------------------------
# Initial state and energy
# ------------------------------------------------------------------------------------------
"""
Initial state in discrete hydrostatic balance `p_{i+1} - p_i = -g Δz_f ρ_f`, `p_s - p_1 = g ρ_1 z_1`,
from θ_l, q_t (all vapour), `T = θ_l (p/p00)^(R_d/c_pd)`.
"""
function init_mzstate(p::Params, mc::MoistCase, g::ZGrid)
    nz = g.nz
    κ = p.Rd / p.cp
    rho = zeros(nz); rv = zeros(nz); T = zeros(nz); pr = zeros(nz)
    dens(i, P) = (q = mc.q_t(g.zc[i]); Tl = mc.theta_l(g.zc[i]) * (P / p.p00)^κ;
                  (P / ((1 - q) * p.Rd + q * mc.Rv) / Tl, Tl))
    P = mc.p_s
    for _ in 1:50
        ρ1, _ = dens(1, P)
        P = mc.p_s - p.g * ρ1 * g.zc[1]
    end
    pr[1] = P
    rho[1], T[1] = dens(1, P)
    for i in 2:nz
        P = pr[i-1]
        for _ in 1:50
            ρi, _ = dens(i, P)
            Pn = pr[i-1] - p.g * (g.dz[i-1] * rho[i-1] + g.dz[i] * ρi) / 2
            abs(Pn - P) < 1e-12 * P && (P = Pn; break)
            P = Pn
        end
        pr[i] = P
        rho[i], T[i] = dens(i, P)
    end
    for i in 1:nz
        rv[i] = rho[i] * mc.q_t(g.zc[i])
    end
    rc = zeros(nz)
    E = [ie_moist(p, mc, T[i], rho[i] - rv[i], rv[i], 0.0) for i in 1:nz]
    k = [max(p.k_min, mc.tke0(z)) for z in g.zc]
    l = [(p.kappa * z) / (1.0 + p.kappa * z / p.l_inf) for z in g.zc]
    eps = max.(p.C_mu^0.75 .* k .^ 1.5 ./ l, p.eps_min)
    st = MZState(rho, rv, rc, E, zeros(nz + 1), mc.u0.(g.zc), mc.v0.(g.zc), zeros(nz), k, eps, zeros(nz),
                 zeros(nz), zeros(nz), zeros(nz), zeros(nz), zeros(nz), 0.0)
    return set_theta!(p, mc, st)
end

"""Column energies [J/m²]: KE, KEw, TKE, IE = Σ Δz E, PE and their sum `E`; water `Wt = Σ Δz (ρ_v + ρ_c)`."""
function energy(p::Params, mc::MoistCase, g::ZGrid, st::MZState)
    m = st.rho .* g.dz
    KE = sum(m .* 0.5 .* (st.u .^ 2 .+ st.v .^ 2))
    KEw = sum(g.dzf[f] * st.W[f]^2 / (2 * zface_density(g, st.rho, f)) for f in 2:g.nz; init = 0.0)
    TKE = sum(m .* st.k)
    IE = sum(g.dz .* st.E)
    PE = sum(m .* p.g .* g.zc)
    Wt = sum(g.dz .* (st.rv .+ st.rc))
    KEu = sum(0.5 .* st.mu .* st.wu .^ 2)              # kinetic energy of the prognostic updraft
    return (; KE, KEw, TKE, IE, PE, KEu, E = KE + KEw + TKE + IE + PE + KEu, Wt, M = sum(m))
end

# ------------------------------------------------------------------------------------------
# Reversible vertical dynamics
# ------------------------------------------------------------------------------------------
# Unknowns per level i: y[5i-4 … 5i] = ρ, ρ_v, ρ_c, E, W_{i+1/2} (W_{nz+1/2} = 0 is a trivial unknown).

"""Residual of the off-centred midpoint step of the moist vertical dynamics."""
function mdyn_residual!(r, y, p::Params, mc::MoistCase, g::ZGrid, x0)
    nz, dt, α = g.nz, p.dt, p.alpha_ac
    T = eltype(y)
    ρm = Vector{T}(undef, nz); qv = similar(ρm); qc = similar(ρm); em = similar(ρm); ps = similar(ρm)
    for i in 1:nz
        j = 5i - 4
        ρm[i] = 0.5 * (x0[j] + y[j])
        qv[i] = 0.5 * (x0[j+1] + y[j+1]) / ρm[i]
        qc[i] = 0.5 * (x0[j+2] + y[j+2]) / ρm[i]
        em[i] = 0.5 * (x0[j+3] + y[j+3]) / ρm[i]
        ρa = α * y[j] + (1 - α) * x0[j]
        va = α * y[j+1] + (1 - α) * x0[j+1]
        ca = α * y[j+2] + (1 - α) * x0[j+2]
        Ea = α * y[j+3] + (1 - α) * x0[j+3]
        ps[i] = pressure_moist(p, mc, ρa - va - ca, va, ca, Ea)
    end
    Wa = zeros(T, nz + 1)
    wa = zeros(T, nz + 1)
    for f in 2:nz
        Wa[f] = α * y[5(f-1)] + (1 - α) * x0[5(f-1)]
        wa[f] = Wa[f] / zface_density(g, ρm, f)
    end
    avg(a, f) = 0.5 * (a[f-1] + a[f])
    flux(a, f) = (f == 1 || f == nz + 1) ? zero(T) : Wa[f] * avg(a, f)
    for i in 1:nz
        j = 5i - 4
        c = dt / g.dz[i]
        r[j] = y[j] - x0[j] + c * (Wa[i+1] - Wa[i])
        r[j+1] = y[j+1] - x0[j+1] + c * (flux(qv, i + 1) - flux(qv, i))
        r[j+2] = y[j+2] - x0[j+2] + c * (flux(qc, i + 1) - flux(qc, i))
        r[j+3] = y[j+3] - x0[j+3] + c * (flux(em, i + 1) - flux(em, i) + ps[i] * (wa[i+1] - wa[i]))
        if i < nz
            f = i + 1
            r[j+4] = y[j+4] - x0[j+4] + dt * ((ps[f] - ps[f-1]) / g.dzf[f] + p.g * zface_density(g, ρm, f))
        else
            r[j+4] = y[j+4]
        end
    end
    return r
end

"""Finite-difference Jacobian of [`mdyn_residual!`](@ref) (bandwidth 10, 21 colours)."""
function mdyn_jacobian(y, p::Params, mc::MoistCase, g::ZGrid, x0)
    n = length(y)
    J = zeros(n, n)
    r0 = mdyn_residual!(zeros(n), y, p, mc, g, x0)
    r1 = similar(r0)
    yp = similar(y)
    h = zeros(n)
    for c in 1:21
        cols = c:21:n
        copyto!(yp, y)
        for j in cols
            h[j] = 1e-7 * max(abs(y[j]), j % 5 == 4 ? 1e3 : 1.0)
            yp[j] += h[j]
        end
        mdyn_residual!(r1, yp, p, mc, g, x0)
        for j in cols, i in max(1, j - 10):min(n, j + 10)
            J[i, j] = (r1[i] - r0[i]) / h[j]
        end
    end
    return J
end

"""
    mdynamics!(p, mc, g, st) -> (; Qnum, iters, wmax)

Moist vertical dynamics (see the file header): simplified Newton iteration to round-off; the damped
kinetic energy of w heats the cells; u, v (kinetic-energy conserving), k, ε transported with W_α.
"""
function mdynamics!(p::Params, mc::MoistCase, g::ZGrid, st::MZState)
    nz, dt, α = g.nz, p.dt, p.alpha_ac
    n = 5nz
    x0 = zeros(n)
    for i in 1:nz
        j = 5i - 4
        x0[j], x0[j+1], x0[j+2], x0[j+3] = st.rho[i], st.rv[i], st.rc[i], st.E[i]
        x0[j+4] = i < nz ? st.W[i+1] : 0.0
    end
    y = copy(x0)
    F = lu!(mdyn_jacobian(y, p, mc, g, x0))
    r = zeros(n)
    scale = [j % 5 == 4 ? max(abs(x0[j]), 1e5) : 1.0 for j in 1:n]
    iters = 0
    errp = Inf
    for it in 1:30
        iters = it
        mdyn_residual!(r, y, p, mc, g, x0)
        δ = F \ r
        y .-= δ
        err = maximum(abs.(δ) ./ scale)
        (err < p.newton_tol || (it > 3 && err > 0.5 * errp)) && break
        errp = err
    end
    rho0 = copy(st.rho)
    W0 = copy(st.W)
    for i in 1:nz
        j = 5i - 4
        st.rho[i], st.rv[i], st.rc[i], st.E[i] = y[j], y[j+1], y[j+2], y[j+3]
        i < nz && (st.W[i+1] = y[j+4])
    end
    ρm = 0.5 .* (rho0 .+ st.rho)
    Qnum = 0.0
    for f in 2:nz
        q = (α - 0.5) * g.dzf[f] * (st.W[f] - W0[f])^2 / zface_density(g, ρm, f)
        Qnum += q
        st.E[f-1] += 0.5 * q / g.dz[f-1]
        st.E[f] += 0.5 * q / g.dz[f]
    end
    Wa = α .* st.W .+ (1 - α) .* W0
    m0 = rho0 .* g.dz
    m1 = st.rho .* g.dz
    transport_ke!(st.u, m0, m1, Wa, dt)
    transport_ke!(st.v, m0, m1, Wa, dt)
    for φ in (st.k, st.eps, st.sv)
        flux = zeros(nz + 1)
        for f in 2:nz
            flux[f] = Wa[f] * 0.5 * (φ[f-1] + φ[f])
        end
        for i in 1:nz
            φ[i] = (m0[i] * φ[i] - dt * (flux[i+1] - flux[i])) / m1[i]
        end
    end
    set_theta!(p, mc, st)
    wmax = maximum(abs(st.W[f]) / zface_density(g, st.rho, f) for f in 2:nz; init = 0.0)
    return (; Qnum, iters, wmax)
end

# ------------------------------------------------------------------------------------------
# Irreversible column physics at fixed ρ
# ------------------------------------------------------------------------------------------
"""Fischer–Burmeister function φ(a, b) = (a + b - √(a² + b²))/2."""
@inline fb(a, b) = 0.5 * (a + b - sqrt(a * a + b * b))

"""
Implicit Fischer–Burmeister condensation of one cell at constant ρ, E and total water:
`ρ_c' = ρ_c - (Δt/τ) φ(ρ_vs(T') - ρ_v', ρ_c')` (bracketed secant iteration on [0, ρ_v + ρ_c]).
"""
function condense(p::Params, mc::MoistCase, ρ, ρv, ρc, E, dt)
    Wt = ρv + ρc
    R(c) = (v = Wt - c; T = temperature(p, mc, ρ - Wt, v, c, E);
            c - ρc + dt / mc.tau_c * fb(esat(mc, T) / (mc.Rv * T) - v, c))
    b = fbsolve(R, Wt)
    return (ρv = Wt - b, ρc = b)
end

# ------------------------------------------------------------------------------------------
# Subgrid cloud fraction of the environment
# ------------------------------------------------------------------------------------------
"""Complementary error function (rational approximation, |error| < 1.2e-7)."""
function erfc_approx(x)
    z = abs(x)
    t = 1 / (1 + 0.5z)
    r = t * exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
        t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
    return x >= 0 ? r : 2 - r
end

"""Gaussian cloud fraction `C = Φ(Q)` and condensate `q_c = σ (Q Φ(Q) + φ(Q))` of the saturation deficit `s̄ ~ N(s̄, σ²)`."""
function gauss_cloud(sbar, σ)
    σ <= 0 && return (C = sbar > 0 ? 1.0 : 0.0, qc = max(sbar, 0.0))
    Q = sbar / σ
    Φ = 0.5 * erfc_approx(-Q / sqrt(2))
    φ = exp(-0.5Q^2) / sqrt(2π)
    return (C = Φ, qc = σ * (Q * Φ + φ))
end

"""
Saturation quantities of a parcel (T, q_v, q_c, p): `q_vs`, `β = dq_vs/dT` (at fixed p) and
`a = 1/(1 + L β/c_pm)`; the saturation deficit is `s = q_c + a (q_v - q_vs)` (invariant under condensation
to first order, `s = q_c` when saturated).
"""
function sat_deficit(p::Params, mc::MoistCase, T, qv, qc, pr)
    qd = 1 - qv - qc
    qvs = esat(mc, T) * (qd * p.Rd + qv * mc.Rv) / (mc.Rv * pr)
    L = mc.L0 + (mc.cpv - mc.cl) * (T - mc.T0)
    β = qvs * L / (mc.Rv * T^2)
    cpm = qd * p.cp + qv * mc.cpv + qc * mc.cl
    a = 1 / (1 + L * β / cpm)
    return (s = qc + a * (qv - qvs), a, β, qvs)
end

"""
Isochoric saturation deficit of a cell (ρ, ρ_v, ρ_c at T), the path of the condensation at constant ρ
and E: `s = q_c + a (q_v - q_vs)`, `q_vs = ρ_vs(T)/ρ`, `a = 1/(1 + q_v (L - R_v T)²/(R_v c_vm T²))`, and the
curvature `G = R_v/(a q_v) = -d²σ/dq_c²` of the specific entropy along that path (`σ` = s/ρ, J/(kg K)).
Since `∂σ/∂q_c = R_v ln(e/e_s) ≈ G (s - q_c)`, the uniform cell is in equilibrium at `q_c = max(s, 0)`.
"""
function sat_deficit_v(p::Params, mc::MoistCase, T, ρ, ρv, ρc)
    qv = max(ρv / ρ, 1e-12)
    qvs = esat(mc, T) / (mc.Rv * T) / ρ
    Lv = mc.L0 + (mc.cpv - mc.cl) * (T - mc.T0) - mc.Rv * T
    cvm = cvm_density(p, mc, ρ - ρv - ρc, ρv, ρc) / ρ
    a = 1 / (1 + qv * Lv^2 / (mc.Rv * cvm * T^2))
    return (s = ρc / ρ + a * (ρv / ρ - qvs), a, qvs, G = mc.Rv / (a * qv))
end

"""Logarithm of the gamma function (Lanczos, g = 7, |rel. error| < 1e-14 for x > 0)."""
function lgamma_lanczos(x)
    c = (0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
         -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
         1.5056327351493116e-7)
    x < 0.5 && return log(π / abs(sin(π * x))) - lgamma_lanczos(1 - x)
    x -= 1
    a = c[1]
    t = x + 7.5
    for i in 1:8
        a += c[i+1] / (x + i)
    end
    return 0.5 * log(2π) + (x + 0.5) * log(t) - t + log(a)
end

"""Regularized incomplete gamma functions `(P(a, x), Q(a, x))` (series / continued fraction)."""
function gamma_inc(a, x)
    x <= 0 && return (0.0, 1.0)
    lpre = -x + a * log(x) - lgamma_lanczos(a)
    if x < a + 1
        ap, del = a, 1 / a
        sum_ = del
        for _ in 1:500
            ap += 1
            del *= x / ap
            sum_ += del
            abs(del) < abs(sum_) * 1e-15 && break
        end
        P = min(sum_ * exp(lpre), 1.0)
        return (P, 1 - P)
    else
        b = x + 1 - a
        c = 1 / 1e-300
        d = 1 / b
        h = d
        for i in 1:500
            an = -i * (i - a)
            b += 2
            d = an * d + b
            abs(d) < 1e-300 && (d = 1e-300)
            c = b + an / c
            abs(c) < 1e-300 && (c = 1e-300)
            d = 1 / d
            del = d * c
            h *= del
            abs(del - 1) < 1e-15 && break
        end
        Q = min(exp(lpre) * h, 1.0)
        return (1 - Q, Q)
    end
end

"""
Shifted-gamma deficit `s = s̄ + σ(Y - k)/√k`, `Y ~ Γ(k, 1)` (mean s̄, variance σ², skewness 2/√k): with the
threshold `x = k + √k (λ - s̄)/σ` of Y, the fraction `P(s > λ) = Q(k, x)` and the excess
`E[(s - λ)⁺]/σ = (k Q(k+1, x) - x Q(k, x))/√k` (x > 0; else all parcels exceed λ).
"""
function gamma_excess(k, x)
    x <= 0 && return (C = 1.0, r = (k - x) / sqrt(k))
    _, Q0 = gamma_inc(k, x)
    _, Q1 = gamma_inc(k + 1, x)
    return (C = Q0, r = max(k * Q1 - x * Q0, 0.0) / sqrt(k))
end

"""Cloud fraction and condensate `(C, q_c)` of the shifted-gamma deficit at λ = 0."""
function gamma_cloud(sbar, σ, k)
    σ <= 0 && return (C = sbar > 0 ? 1.0 : 0.0, qc = max(sbar, 0.0))
    e = gamma_excess(k, k - sqrt(k) * sbar / σ)
    return (C = e.C, qc = σ * e.r)
end

"""Cloud fraction and condensate of the subgrid distribution `mc.sgs_pdf` (`:gauss` or `:gamma`)."""
sgs_cloud_pdf(mc::MoistCase, sbar, σ) = mc.sgs_pdf === :gamma ? gamma_cloud(sbar, σ, mc.sgs_shape) : gauss_cloud(sbar, σ)

"""
Clipped-variance factor `Var(min(s, λ))/σ²` of the maximum-entropy distribution of the mean condensate
`r σ` over the parcels. Gaussian: [`clipped_variance`](@ref) at `z = -`[`condensate_shift`](@ref)`(r)`.
Gamma (shape k): the threshold x of `r = E[(s - λ)⁺]/σ` (Newton from x = 0, monotone for the convex
excess), `v = (E[min(Y,x)²] - E[min(Y,x)]²)/k` with `E[min] = k P(k+1,x) + x Q(k,x)`,
`E[min²] = k(k+1) P(k+2,x) + x² Q(k,x)`; 0 when all parcels condense (x ≤ 0).
"""
function clipped_factor(mc::MoistCase, r)
    mc.sgs_pdf === :gamma || return clipped_variance(-condensate_shift(r))
    k = mc.sgs_shape
    r <= 1e-20 && return 1.0
    r >= sqrt(k) && return 0.0
    x = 0.0
    for _ in 1:300
        e = gamma_excess(k, x)
        dx = (e.r - r) * sqrt(k) / max(e.C, 1e-300)
        x += dx
        (abs(dx) < 1e-12 * (1 + x) || x > k + 60sqrt(k)) && break
    end
    x >= k + 60sqrt(k) && return 1.0
    P1, Q0 = gamma_inc(k + 1, x)[1], gamma_inc(k, x)[2]
    P2 = gamma_inc(k + 2, x)[1]
    m1 = k * P1 + x * Q0
    m2 = k * (k + 1) * P2 + x^2 * Q0
    return clamp((m2 - m1^2) / k, 0.0, 1.0)
end

"""
Clipped-variance factor `v(z) = Var(min(y, σz))/σ²` of `y ~ N(0, σ²)`: 1 for `z → ∞` (no condensate),
0 for `z → -∞` (all parcels saturated). Written without the cancellation of `E[min²] - E[min]²`.
"""
function clipped_variance(z)
    Φ = 0.5 * erfc_approx(-z / sqrt(2))
    Φc = 0.5 * erfc_approx(z / sqrt(2))
    φ = exp(-0.5z^2) / sqrt(2π)
    return max(Φ - z * φ + z^2 * Φ * Φc + 2z * Φc * φ - φ^2, 0.0)
end

"""
Shift `Q = (s̄ - λ)/σ` of the maximum-entropy distribution of the mean condensate `q̄_c` over the Gaussian
parcels, `q̄_c = σ (Q Φ(Q) + φ(Q))` (Newton on the convex increasing function from the right).
"""
function condensate_shift(r)
    r <= 1e-20 && return -10.0
    Q = r
    for _ in 1:200
        Φ = 0.5 * erfc_approx(-Q / sqrt(2))
        gQ = Q * Φ + exp(-0.5Q^2) / sqrt(2π)
        dQ = (gQ - r) / max(Φ, 1e-300)
        Q -= dQ
        (abs(dQ) < 1e-12 * (1 + abs(Q)) || Q < -10) && break
    end
    return max(Q, -10.0)
end

"""
    variance_entropy_density(p, mc, ρ, ρv, ρc, E, sv) -> J/(K m³)

Entropy of the subgrid fluctuations of the saturation deficit relative to the uniform cell. The parcels
`s ~ N(s̄, σ²)` carry the condensate `c = max(s - λ, 0)` of the maximum-entropy distribution of the mean
`q̄_c` (λ from [`condensate_shift`](@ref)); with the curvature `G = -∂²σ/∂q_c²` of the
specific entropy along the (isochoric) condensation path ([`sat_deficit_v`](@ref)), the parcel entropy is `-G (s - c)²/2` and
`ΔS = -ρ G Var(min(s, λ))/2 = -ρ G σ² v(z)/2 ≤ 0`, `z = (λ - s̄)/σ`. Its maximum over `q̄_c` is the Gaussian
condensate `q_c*(s̄, σ)`, so the relaxation to `q_c*` produces entropy; dissipating the variance raises it.
"""
function variance_entropy_density(p::Params, mc::MoistCase, ρ, ρv, ρc, E, sv)
    sv > 0 || return 0.0
    ρd = ρ - ρv - ρc
    T = temperature(p, mc, ρd, ρv, ρc, E)
    G = sat_deficit_v(p, mc, T, ρ, ρv, ρc).G
    σ = sqrt(sv)
    return -0.5 * ρ * G * sv * clipped_factor(mc, ρc / ρ / σ)
end

"""
Condensate density of maximum cell entropy (uniform cell + subgrid variance) along the isochoric
condensation path (ρ, E and ρ_v + ρ_c fixed); to second order the Gaussian condensate `ρ q_c*(s̄, σ)`.
Illinois iteration on the derivative (central differences); returns the last iterate.
"""
function sgs_equilibrium(p::Params, mc::MoistCase, ρ, Wt, E, sv)
    S(c) = (v = Wt - c; ρd = ρ - Wt;
            entropy_density(p, mc, temperature(p, mc, ρd, v, c, E), ρd, v, c) +
            variance_entropy_density(p, mc, ρ, v, c, E, sv))
    h = 1e-7 * Wt
    dS(c) = (S(min(c + h, Wt - h)) - S(max(c - h, 0.0))) / (min(c + h, Wt - h) - max(c - h, 0.0))
    a, b = 0.0, Wt * (1 - 1e-6)
    fa, fb_ = dS(a), dS(b)
    fa <= 0 && return 0.0
    fb_ >= 0 && return b
    side = 0
    c = a
    for _ in 1:200
        cn = (a * fb_ - b * fa) / (fb_ - fa)
        conv = abs(cn - c) < 1e-10 * Wt
        c = cn
        fc = dS(c)
        if fc > 0
            a, fa = c, fc
            side == 1 && (fb_ *= 0.5)
            side = 1
        else
            b, fb_ = c, fc
            side == -1 && (fa *= 0.5)
            side = -1
        end
        (conv || b - a < 1e-10 * Wt) && break
    end
    return c
end

"""Column entropy of the subgrid variance `Σ Δz ΔS` [J/(K m²)] (0 without `sgs_cloud`)."""
variance_entropy(p::Params, mc::MoistCase, g::ZGrid, st::MZState) =
    mc.sgs_cloud ? sum(g.dz[i] * variance_entropy_density(p, mc, st.rho[i], st.rv[i], st.rc[i], st.E[i], st.sv[i])
                       for i in eachindex(st.rho)) : 0.0

"""
    sgs_production(p, mc, g, st, Kh, up, dn, pr) -> (; prod, prod_ed, prod_mf, Πdet, sbar, τ)

Sources of the variance of the environment saturation deficit (per unit mass and time):
`K_h (∂s/∂z)²` (eddy diffusion of the mean gradient, `∂s = a (∂q_t - β Π ∂θ_l)`) and `Σ D (s_det - s̄)²/m`
(detrainment of the plumes' air into the cell, `D (1 - DΔt/m)` the mixture variance), the isobaric mixing
entropy `Πdet` [J/(K m²)] of the air detrained in `Δt` (bound for the entropy stored in its variance), the
isochoric mean deficit `s̄` ([`sat_deficit_v`](@ref)) and the time scale `τ = k/ε`.
The prognostic variance obeys `∂t σ² = ∇·(K_h ∇σ²) + prod - σ²/(c_sgs τ)` (transported with W).
"""
function sgs_production(p::Params, mc::MoistCase, g::ZGrid, st::MZState, Kh, up, dn, pr)
    nz = g.nz
    m = st.rho .* g.dz
    T = [temperature(p, mc, st.rho[i] - st.rv[i] - st.rc[i], st.rv[i], st.rc[i], st.E[i]) for i in 1:nz]
    qv = st.rv ./ st.rho; qc = st.rc ./ st.rho
    sd = [sat_deficit(p, mc, T[i], qv[i], qc[i], pr[i]) for i in 1:nz]
    sv_ = [sat_deficit_v(p, mc, T[i], st.rho[i], st.rv[i], st.rc[i]).s for i in 1:nz]
    θl = [theta_l(p, mc, st, i) for i in 1:nz]
    Π = [(pr[i] / p.p00)^(p.Rd / p.cp) for i in 1:nz]
    prod_ed = zeros(nz)
    for f in 2:nz
        a = 0.5 * (sd[f-1].a + sd[f].a); β = 0.5 * (sd[f-1].β + sd[f].β); Πf = 0.5 * (Π[f-1] + Π[f])
        gs = a * ((qv[f] + qc[f] - qv[f-1] - qc[f-1]) - β * Πf * (θl[f] - θl[f-1])) / g.dzf[f]
        P = Kh[f] * gs^2
        prod_ed[f-1] += 0.5P
        prod_ed[f] += 0.5P
    end
    prod_mf = zeros(nz)
    Πdet = zeros(nz)                                   # isobaric mixing entropy of the detrainment in Δt
    for P in (up, dn), i in 1:nz
        P.det[i] > 0 || continue
        qvx, qcx = P.qvx[i], P.qcx[i]
        Tx = T_of_sigma(p, mc, P.σx[i], 1 - qvx - qcx, qvx, qcx, pr[i])
        ρx = pr[i] / ((p.Rd * (1 - qvx - qcx) + mc.Rv * qvx) * Tx)
        sx = sat_deficit_v(p, mc, Tx, ρx, ρx * qvx, ρx * qcx).s
        x = min(p.dt * P.det[i], m[i])
        prod_mf[i] += P.det[i] * (1 - x / m[i]) * (sx - sv_[i])^2 / m[i]
        hm = ((m[i] - x) * h_of_T(p, mc, T[i], qv[i], qc[i]) + x * h_of_T(p, mc, Tx, qvx, qcx)) / m[i]
        qvm = ((m[i] - x) * qv[i] + x * qvx) / m[i]
        qcm = ((m[i] - x) * qc[i] + x * qcx) / m[i]
        σm = sigma_p(p, mc, T_of_h(p, mc, hm, qvm, qcm), 1 - qvm - qcm, qvm, qcm, pr[i])
        σc = sigma_p(p, mc, T[i], 1 - qv[i] - qc[i], qv[i], qc[i], pr[i])
        Πdet[i] += max(m[i] * σm - (m[i] - x) * σc - x * P.σx[i], 0.0)
    end
    τ = [min(max(st.k[i], p.k_min) / max(st.eps[i], p.eps_min), 3600.0) for i in 1:nz]
    return (; prod = prod_ed .+ prod_mf, prod_ed, prod_mf, Πdet, sbar = sv_, τ)
end

"""Root of the monotone relaxation residual `R(c)` on [0, Wt] (R(0) ≤ 0 ≤ R(Wt)); 0 if R(0) ≥ 0."""
function fbsolve(R, Wt)
    a, b = 0.0, Wt
    fa, fb_ = R(a), R(b)
    fa >= 0 && return 0.0
    for _ in 1:100                                    # Illinois regula falsi
        c = (a * fb_ - b * fa) / (fb_ - fa)
        fc = R(c)
        if fc * fb_ < 0
            a, fa = b, fb_
        else
            fa /= 2
        end
        b, fb_ = c, fc
        abs(b - a) <= 1e-15 * Wt && break
    end
    return b
end

# ------------------------------------------------------------------------------------------
# EDMF plumes as GENERIC exchanges
# ------------------------------------------------------------------------------------------
# A diagnostic steady plume is a chain of layer exchanges with the cells: in the layer of cell i
# it entrains the mass E_i of cell i, mixes isobarically at the face pressure (enthalpy and water
# linear, entropy from the mixture: σ ≥ the linear mix), condenses by the Fischer–Burmeister
# relaxation at constant h and p (σ grows), and detrains D_i = M_in + E_i - M_out ≥ 0 into cell i.
# The compensating environment flux moves the cell above (updraft) or below (downdraft) into the
# cell. Every cell therefore mixes with foreign parcels of the same mass it gives away; parcels
# move adiabatically (σ, q fixed) and mix at the cell pressure. Since h(σ, q; p) is convex, the
# cells end at least at the linear mix of σ, so the exchange produces entropy, and the enthalpy
# changes of the adiabatic displacements (the buoyancy work) go to the TKE: energy is exact.

"""Specific entropy at pressure p and mass fractions (q_d, q_v, q_c) (σ = s/ρ of the cells)."""
function sigma_p(p::Params, mc::MoistCase, T, qd, qv, qc, pr)
    Rm = qd * p.Rd + qv * mc.Rv
    lT = log(T / mc.T0)
    σ = qd * (p.cp * lT - p.Rd * log(qd * p.Rd * pr / (Rm * p.p00))) + qc * mc.cl * lT
    qv > 0 && (σ += qv * (mc.L0 / mc.T0 + mc.cpv * lT - mc.Rv * log(qv * mc.Rv * pr / (Rm * mc.e0))))
    return σ
end

"""Temperature of the specific entropy σ at pressure p (closed form: dσ/d ln T = c_pm at fixed p, q)."""
function T_of_sigma(p::Params, mc::MoistCase, σ, qd, qv, qc, pr)
    cpm = qd * p.cp + qv * mc.cpv + qc * mc.cl
    return mc.T0 * exp((σ - sigma_p(p, mc, mc.T0, qd, qv, qc, pr)) / cpm)
end

"""Specific enthalpy `h = q_d c_pd (T-T0) + q_v (L0 + c_pv (T-T0)) + q_c c_l (T-T0)` (h = (E + p)/ρ)."""
@inline h_of_T(p::Params, mc::MoistCase, T, qv, qc) =
    (1 - qv - qc) * p.cp * (T - mc.T0) + qv * (mc.L0 + mc.cpv * (T - mc.T0)) + qc * mc.cl * (T - mc.T0)

"""Temperature of the specific enthalpy h (h is linear in T)."""
@inline T_of_h(p::Params, mc::MoistCase, h, qv, qc) =
    mc.T0 + (h - qv * mc.L0) / ((1 - qv - qc) * p.cp + qv * mc.cpv + qc * mc.cl)

"""Specific enthalpy of the parcel (σ, q_v, q_c) brought adiabatically to the pressure p."""
h_parcel(p::Params, mc::MoistCase, σ, qv, qc, pr) =
    h_of_T(p, mc, T_of_sigma(p, mc, σ, 1 - qv - qc, qv, qc, pr), qv, qc)

"""
Fischer–Burmeister condensation of a plume parcel over the time `dtp` at constant pressure and
enthalpy (backward Euler, as [`condense`](@ref)). Returns `(qv, qc, T)`.
"""
function plume_condense(p::Params, mc::MoistCase, T, qt, qc, pr, dtp)
    qd = 1 - qt
    h = h_of_T(p, mc, T, qt - qc, qc)
    function R(c)
        qv = qt - c
        Tc = T_of_h(p, mc, h, qv, c)
        qvs = esat(mc, Tc) * (qd * p.Rd + qv * mc.Rv) / (mc.Rv * pr)
        return c - qc + dtp / mc.tau_c * fb(qvs - qv, c)
    end
    c = fbsolve(R, qt)
    return (qv = qt - c, qc = c, T = T_of_h(p, mc, h, qt - c, c))
end

"""
One layer of a plume at the face pressure `pf`: the inflow `Min` of the state `(σ, qv, qc)` entrains
`E` of the environment `(σe, qve, qce)`; isobaric mixing (enthalpy and water linear), condensation over
`dtp` at constant h and p, and the velocity update `w² → (w² + 2 dz a_b B)/(1 + 2 b_w ε dz)` with
`B = g (θ_ρ - θ̄_ρ)/θ̄_ρ` (sign `sgn = +1` updraft, `-1` downdraft).
"""
function plume_layer(p::Params, mc::MoistCase, Min, σ, qv, qc, E, σe, qve, qce, pf, dz, w2, ε, θρf, sgn;
                     drag = -1.0)
    Mt = Min + E
    h = (Min * h_parcel(p, mc, σ, qv, qc, pf) + E * h_parcel(p, mc, σe, qve, qce, pf)) / Mt
    qvm = (Min * qv + E * qve) / Mt
    qcm = (Min * qc + E * qce) / Mt
    qt = qvm + qcm
    r = plume_condense(p, mc, T_of_h(p, mc, h, qvm, qcm), qt, qcm, pf, dz / sqrt(w2))
    σn = sigma_p(p, mc, r.T, 1 - qt, r.qv, r.qc, pf)
    θρ = r.T * ((1 - qt) * p.Rd + r.qv * mc.Rv) / p.Rd * (p.p00 / pf)^(p.Rd / p.cp)
    B = p.g * (θρ - θρf) / θρf
    if drag < 0
        w2n = (w2 + sgn * 2 * dz * mc.a_b * B) / (1 + 2 * mc.b_w * ε * dz)
    else                                              # :clima: (1+α_a) ∂z(w²/2) = (1-α_b)B - ε w² - α_d w²/H
        c = 1 + mc.alpha_a
        w2n = (w2 + sgn * 2 * dz * (1 - mc.alpha_b) * B / c) / (1 + 2 * dz * (ε + drag) / c)
    end
    qvs = esat(mc, r.T) * ((1 - qt) * p.Rd + r.qv * mc.Rv) / (mc.Rv * pf)
    return (; σ = σn, qv = r.qv, qc = r.qc, w2 = w2n, B, RH = r.qv / qvs)
end

"""Empty plume: face mass fluxes and states, layer exchanges (entrainment, detrainment, detrained state)."""
function empty_plume(nz)
    z() = zeros(nz + 1)
    c() = zeros(nz)
    return (M = z(), σf = z(), qtf = z(), qcf = z(), wf = z(), af = z(),
            ent = c(), det = c(), σx = c(), qvx = c(), qcx = c())
end

# ------------------------------------------------------------------------------------------
# EDMF cloud-top downdraft
# ------------------------------------------------------------------------------------------
"""
    saturated_coefficients(p, mc, c, qt) -> (; υσ, υq)

Drift coefficients of saturated air in phase equilibrium (exact Rankine–Kirchhoff, GENERIC note eq.
(sat_coeff)) at the temperature and pressure of the mixing coefficients `c` and total water `qt`:
`υ_σ = (υ/c_*)(1 + L r_s/(R_d T))`, `υ_q = -R_d T/p_d - a_s υ_σ`, `a_s = σ_l - σ_d - r_s L/T`.
"""
function saturated_coefficients(p::Params, mc::MoistCase, c, qt)
    T, P = c.T, c.p
    es = esat(mc, T); pd = P - es; rs = p.Rd / mc.Rv * es / pd
    Lv = mc.L0 + (mc.cpv - mc.cl) * (T - mc.T0)
    qd = 1 - qt; qv = min(qd * rs, qt); ql = qt - qv
    cst = qd * p.cp + qv * mc.cpv + ql * mc.cl + qv * (P / pd) * Lv^2 / (mc.Rv * T^2)
    υ = qd * p.Rd * T / pd
    υσ = υ / cst * (1 + Lv * rs / (p.Rd * T))
    σd = p.cp * log(T / mc.T0) - p.Rd * log(pd / p.p00)
    as = mc.cl * log(T / mc.T0) - σd - rs * Lv / T
    return (; υσ, υq = -p.Rd * T / pd - as * υσ)
end

"""
Cloud fraction of the mixing state of each cell for the saturated drift: with `mc.sgs_cloud` the
fraction of the subgrid distribution of the isochoric deficit, otherwise 1 where the cell holds
condensate at saturation.
"""
function drift_cloud_fraction(p::Params, mc::MoistCase, cells, cfe, sv)
    return map(eachindex(cells)) do i
        x = cells[i]
        d = sat_deficit_v(p, mc, cfe[i].T, x.ρ, x.ρv, x.ρc)
        mc.sgs_cloud ? sgs_cloud_pdf(mc, d.s, sqrt(max(sv[i], 0.0))).C :
                       (x.ρc / x.ρ > 1e-6 && x.ρv >= 0.99 * d.qvs * x.ρ ? 1.0 : 0.0)
    end
end

"""
    buoyancy_frequency_moist(p, mc, g, st, pr) -> N2

Squared buoyancy frequency at the faces for the closure: that of θ_ρ ([`buoyancy_frequency`](@ref)),
except at faces below a cloudy cell (cloud layer and cloud base, where a lifted parcel is saturated),
which take the saturated value of Durran & Klemp (1982),
`N_m² = (g/T)(∂T/∂z + Γ_m)(1 + L q_s/(R_d T)) - g/(1 + q_w) ∂q_w/∂z`,
`Γ_m = g (1 + L q_s/(R_d T))/(c_p + L² q_s/(R_v T²))`, minus the counter-gradient term. The cloud-top face
(dry cell above) keeps the θ_ρ value.
"""
function buoyancy_frequency_moist(p::Params, mc::MoistCase, g::ZGrid, st::MZState, pr)
    N2 = buoyancy_frequency(p, g, st)
    nz = g.nz
    T = [temperature(p, mc, st.rho[i] - st.rv[i] - st.rc[i], st.rv[i], st.rc[i], st.E[i]) for i in 1:nz]
    qs = [esat(mc, T[i]) * p.Rd / (mc.Rv * pr[i]) for i in 1:nz]
    qw = (st.rv .+ st.rc) ./ st.rho
    for f in 2:nz
        st.rc[f] / st.rho[f] > 1e-6 || continue
        dzf = g.zc[f] - g.zc[f-1]
        Tf = 0.5 * (T[f-1] + T[f])
        qsf = 0.5 * (qs[f-1] + qs[f])
        L = mc.L0 + (mc.cpv - mc.cl) * (Tf - mc.T0)
        a = 1 + L * qsf / (p.Rd * Tf)
        Γm = p.g * a / (p.cp + L^2 * qsf / (mc.Rv * Tf^2))
        thf = 0.5 * (st.theta[f-1] + st.theta[f])
        kf = 0.5 * (st.k[f-1] + st.k[f])
        N2[f] = p.g / Tf * ((T[f] - T[f-1]) / dzf + Γm) * a -
                p.g / (1 + 0.5 * (qw[f-1] + qw[f])) * (qw[f] - qw[f-1]) / dzf - (p.g / thf) * gamma_cg(p, thf, kf)
    end
    return N2
end

"""
    downdraft(p, mc, g, st, cf, pr) -> (; M, σd, qtd, qcd, wd, ΔF, ent, det, σx, qvx, qcx, src)

Diagnostic steady downdraft from the cloudy cell of the strongest radiative cooling (the cloud top),
driven by `ΔF = F(z_ct) - min F` over the cloud below (net upward flux of `mc.radiation`). Velocity scale
`w*_d = (g ΔF z_ct/(ρ c_p T))^(1/3)`; it starts in the cloud-top cell with `w_d = σ_w,d = c_wd w*_d`,
the mass flux `ρ a_d σ_w,d`, the deficit `σ_d - σ̄ = -β_d ΔF/(ρ T σ_w,d)` (taken from the radiative
cooling of the cell) and the q_t, q_c of the cell. Descent as a chain of layer exchanges
([`plume_layer`](@ref)): entrainment `ε = c_ent/(z_ct - z) + ent0` (the mass flux grows at most by the
entrained mass, the area then stays below `a_d`), evaporation at constant h and p, `-∂z(w_d²/2) = -a_b B - b_w ε w_d²`, mass flux
`M = -ρ_f a_d w_d` (at most inflow plus entrainment), detrainment of the rest; at the end or at the
first face all remaining mass detrains. `M < 0` at the faces. None without `mc.downdraft`, radiation
or a cooled cloud top.
"""
function downdraft(p::Params, mc::MoistCase, g::ZGrid, st::MZState, cf, pr)
    nz = g.nz
    pl = empty_plume(nz)
    none = (; M = pl.M, σd = pl.σf, qtd = pl.qtf, qcd = pl.qcf, wd = pl.wf, ΔF = 0.0,
            pl.ent, pl.det, pl.σx, pl.qvx, pl.qcx, src = (i = 1, M0 = 0.0, σ = 0.0, qv = 0.0, qc = 0.0))
    (mc.downdraft && mc.radiation !== nothing) || return none
    cloudy(i) = st.rc[i] / st.rho[i] > 1e-6
    any(cloudy, 1:nz) || return none
    F = mc.radiation(p, mc, g, st)
    # start in the cloudy cell of the strongest radiative cooling (not a thin detrained layer above)
    kct = argmax(i -> cloudy(i) ? F[i+1] - F[i] : -Inf, 1:nz)
    kcb = kct
    while kcb > 1 && cloudy(kcb - 1)
        kcb -= 1
    end
    ΔF = F[kct+1] - minimum(F[kcb:kct+1])
    (ΔF > 0 && kct > 1) || return none
    c = cf[kct]
    zct = g.zf[kct+1]
    wstar = cbrt(p.g * ΔF * zct / (st.rho[kct] * c.cpm * c.T))
    σw = mc.c_wd * wstar
    σ̄ = [x.σ for x in cf]
    qv̄ = st.rv ./ st.rho
    qc̄ = st.rc ./ st.rho
    σ = c.σ - mc.beta_d * ΔF / (st.rho[kct] * c.T) / σw
    qv, qc = qv̄[kct], qc̄[kct]
    Min = st.rho[kct] * mc.a_d * σw
    src = (i = kct, M0 = Min, σ = σ, qv = qv, qc = qc)
    w2 = σw^2
    zprev = g.zc[kct]
    M, ent, det = pl.M, pl.ent, pl.det
    for f in kct:-1:2                                 # face f: bottom of cell f
        dz = zprev - g.zf[f]
        ε = mc.c_ent / (zct - g.zf[f]) + mc.ent0
        pf = 0.5 * (pr[f-1] + pr[f])
        θρf = 0.5 * (st.theta[f-1] + st.theta[f])
        ρf = zface_density(g, st.rho, f)
        E = Min * ε * dz
        s = plume_layer(p, mc, Min, σ, qv, qc, E, σ̄[f], qv̄[f], qc̄[f], pf, dz, w2, ε, θρf, -1)
        ent[f] += E
        Mout = s.w2 > 0 ? min(ρf * mc.a_d * sqrt(s.w2), Min + E) : 0.0
        det[f] += Min + E - Mout
        pl.σx[f], pl.qvx[f], pl.qcx[f] = s.σ, s.qv, s.qc
        Mout > 0 || (Min = 0.0; break)
        pl.wf[f] = sqrt(s.w2)
        M[f] = -Mout
        pl.af[f] = Mout / (ρf * pl.wf[f])
        pl.σf[f], pl.qtf[f], pl.qcf[f] = s.σ, s.qv + s.qc, s.qc
        σ, qv, qc, w2, Min = s.σ, s.qv, s.qc, s.w2, Mout
        zprev = g.zf[f]
    end
    if Min > 0                                        # reached the first cell: all of it detrains there
        det[1] += Min
        pl.σx[1], pl.qvx[1], pl.qcx[1] = σ, qv, qc
    end
    return (; M, σd = pl.σf, qtd = pl.qtf, qcd = pl.qcf, wd = pl.wf, ΔF, ent, det, pl.σx, pl.qvx, pl.qcx, src)
end

# ------------------------------------------------------------------------------------------
# EDMF updraft
# ------------------------------------------------------------------------------------------
"""
    updraft(p, mc, g, st, cf, pr, ustar, Bs, wσ0, wq0) -> (; M, σu, qtu, qcu, wu, zi, au, ent, det, σx, qvx, qcx, src)

Diagnostic steady entraining plume of EDMF (Siebesma et al. 2007) as a chain of layer exchanges
([`plume_layer`](@ref)). It starts at the first level with the excess `β <w'φ'>_0/σ_w` of σ and q_t
(taken from the surface flux into the first cell), `σ_w = 1.3 (u*³ + 0.6 w*³ z₁/z_i)^(1/3)
(1 - z₁/z_i)^(1/2)`, `w_u(z₁) = σ_w` and the mass flux `ρ₁ a_u σ_w`. Entrainment of the grid mean,
`ε = c_ent/z + ent0` (the mass flux grows at most by the entrained mass, the area then stays
below `a_u`), isobaric mixing, Fischer–Burmeister
condensation over the rise time `Δz/w_u` at constant h and p, `d(w_u²/2)/dz = a_b B - b_w ε w_u²`;
mass flux `M = ρ_f a_u w_u` while dry, `∂z ln M = -δ`, `δ = det_c + det_cb/(z - z_cb + l_cb)` once cloudy
(`z_cb` the cloud base of the updraft; area `M/(ρ_f w_u)`, at most
`a_u`), at most inflow plus entrainment; the rest detrains. Where `w_u² ≤ 0` or at the top all
remaining mass detrains. No updraft for `B_s ≤ 0`. `z_i` is the first face where θ_ρ exceeds θ_ρ of
the first level.
"""
function updraft(p::Params, mc::MoistCase, g::ZGrid, st::MZState, cf, pr, ustar, Bs, wσ0, wq0)
    if mc.mf_closure === :clima
        u1 = updraft_clima(p, mc, g, st, cf, pr, ustar, Bs, wσ0, wq0, mc.H_min)
        ftop = findlast(>(0), u1.M)
        H = ftop === nothing ? mc.H_min : max(g.zf[ftop], mc.H_min)
        return updraft_clima(p, mc, g, st, cf, pr, ustar, Bs, wσ0, wq0, H)
    end
    nz = g.nz
    pl = empty_plume(nz)
    zi = g.zf[end]
    for f in 2:nz
        if 0.5 * (st.theta[f-1] + st.theta[f]) > st.theta[1]
            zi = g.zf[f]
            break
        end
    end
    zi = max(zi, 100.0)
    out(src) = (; M = pl.M, σu = pl.σf, qtu = pl.qtf, qcu = pl.qcf, wu = pl.wf, zi, au = pl.af,
                pl.ent, pl.det, pl.σx, pl.qvx, pl.qcx, src)
    (!mc.edmf || Bs <= 0) && return out((i = 1, M0 = 0.0, σ = 0.0, qv = 0.0, qc = 0.0))
    z1 = g.zc[1]
    wstar = cbrt(Bs * zi)
    σw = 1.3 * cbrt(ustar^3 + 0.6 * wstar^3 * z1 / zi) * sqrt(max(1 - z1 / zi, 0.05))
    σ̄ = [c.σ for c in cf]
    qv̄ = st.rv ./ st.rho
    qc̄ = st.rc ./ st.rho
    σ = σ̄[1] + mc.beta_u * wσ0 / σw
    qc = qc̄[1]
    qv = qv̄[1] + mc.beta_u * wq0 / σw
    Min = st.rho[1] * mc.a_u * σw
    src = (i = 1, M0 = Min, σ = σ, qv = qv, qc = qc)
    w2 = σw^2
    zprev = z1
    zcb = NaN                                         # cloud base of the updraft
    M, ent, det = pl.M, pl.ent, pl.det
    for f in 2:nz                                     # face f: top of cell i = f - 1
        i = f - 1
        dz = g.zf[f] - zprev
        ε = mc.c_ent / g.zf[f] + mc.ent0
        pf = 0.5 * (pr[f-1] + pr[f])
        θρf = 0.5 * (st.theta[f-1] + st.theta[f])
        ρf = zface_density(g, st.rho, f)
        E = Min * ε * dz
        s = plume_layer(p, mc, Min, σ, qv, qc, E, σ̄[i], qv̄[i], qc̄[i], pf, dz, w2, ε, θρf, 1)
        ent[i] += E
        Mout = 0.0
        if s.w2 > 0
            Mdry = ρf * mc.a_u * sqrt(s.w2)
            if s.qc > 1e-6 && f > 2
                isnan(zcb) && (zcb = g.zf[f-1])
                δ = mc.det_c + mc.det_cb / (g.zf[f] - zcb + mc.l_cb)
                Mout = min(Min * exp(-δ * dz), Mdry)
            else
                Mout = Mdry
            end
            Mout = min(Mout, Min + E)
        end
        det[i] += Min + E - Mout
        pl.σx[i], pl.qvx[i], pl.qcx[i] = s.σ, s.qv, s.qc
        Mout > 0 || (Min = 0.0; break)
        pl.wf[f] = sqrt(s.w2)
        M[f] = Mout
        pl.af[f] = Mout / (ρf * pl.wf[f])
        pl.σf[f], pl.qtf[f], pl.qcf[f] = s.σ, s.qv + s.qc, s.qc
        σ, qv, qc, w2, Min = s.σ, s.qv, s.qc, s.w2, Mout
        zprev = g.zf[f]
    end
    if Min > 0                                        # reached the top cell: all of it detrains there
        det[nz] += Min
        pl.σx[nz], pl.qvx[nz], pl.qcx[nz] = σ, qv, qc
    end
    return out(src)
end

"""
    updraft_clima(p, mc, g, st, cf, pr, ustar, Bs, wσ0, wq0, H)

Diagnostic (steady) updraft with the closures of the CliMA extended EDMF (Cohen et al. 2020): with
`Δb = B/(1-a)`, `Δw = w/(1-a)` (environment at rest relative to the mean), `λ = min(|Δb|/Δw, c_λ|Δb|/√e)`,
`μ = Δb (χ - a)/Δw`, `D_ε = 1/(1 + e^{-μ/μ₀})`, `D_δ = 1 - D_ε`, the moisture deficits
`M_ε = max(RH_e^β - RH_u^β, 0)^{1/β}`, `M_δ = max(RH_u^β - RH_e^β, 0)^{1/β}`:
`ε = λ/w (c_ε D_ε + c_δ M_ε) + ε_t`, `δ = λ/w (c_ε D_δ + c_δ M_δ) + ε_t`, `ε_t = 2 c_γ √e/(w H)` (symmetric
turbulent exchange), from the buoyancy and humidity of the parcel entering the layer. Pressure closure in
`(1+α_a) ∂z(w²/2) = (1-α_b) B - ε w² - α_d w²/H`. Surface: area `a_s`, `w = σ_w`, excess as `:siebesma`.
The area `a = M/(ρ w)` follows from the mass budget, capped at `a_max` by extra detrainment.
"""
function updraft_clima(p::Params, mc::MoistCase, g::ZGrid, st::MZState, cf, pr, ustar, Bs, wσ0, wq0, H)
    nz = g.nz
    pl = empty_plume(nz)
    zi = g.zf[end]
    for f in 2:nz
        if 0.5 * (st.theta[f-1] + st.theta[f]) > st.theta[1]
            zi = g.zf[f]
            break
        end
    end
    zi = max(zi, 100.0)
    out(src) = (; M = pl.M, σu = pl.σf, qtu = pl.qtf, qcu = pl.qcf, wu = pl.wf, zi, au = pl.af,
                pl.ent, pl.det, pl.σx, pl.qvx, pl.qcx, src)
    (!mc.edmf || Bs <= 0) && return out((i = 1, M0 = 0.0, σ = 0.0, qv = 0.0, qc = 0.0))
    z1 = g.zc[1]
    wstar = cbrt(Bs * zi)
    σw = 1.3 * cbrt(ustar^3 + 0.6 * wstar^3 * z1 / zi) * sqrt(max(1 - z1 / zi, 0.05))
    σ̄ = [c.σ for c in cf]
    qv̄ = st.rv ./ st.rho
    qc̄ = st.rc ./ st.rho
    σ = σ̄[1] + mc.beta_u * wσ0 / σw
    qc = qc̄[1]
    qv = qv̄[1] + mc.beta_u * wq0 / σw
    Min = st.rho[1] * mc.a_s * σw
    src = (i = 1, M0 = Min, σ = σ, qv = qv, qc = qc)
    w2 = σw^2
    a = mc.a_s
    Bp = mc.beta_u * Bs / σw                          # buoyancy excess of the start parcel
    RHu = 0.0
    zprev = z1
    for f in 2:nz
        i = f - 1
        dz = g.zf[f] - zprev
        pf = 0.5 * (pr[f-1] + pr[f])
        θρf = 0.5 * (st.theta[f-1] + st.theta[f])
        ρf = zface_density(g, st.rho, f)
        w = sqrt(w2)
        e = max(st.k[i], p.k_min)
        Δb = Bp / (1 - a)
        Δw = w / (1 - a)
        λ = min(abs(Δb) / Δw, mc.c_lam * abs(Δb) / sqrt(e))
        μ = Δb * (mc.chi_u - a) / Δw
        Dε = 1 / (1 + exp(-clamp(μ / mc.mu0, -50.0, 50.0)))
        T = cf[i].T
        RHe = st.rv[i] / (esat(mc, T) / (mc.Rv * T))
        β = mc.beta_rh
        Mε = max(RHe^β - RHu^β, 0.0)^(1 / β)
        Mδ = max(RHu^β - RHe^β, 0.0)^(1 / β)
        εt = 2 * mc.c_gam * sqrt(e) / (w * H)
        εd = λ / w * (mc.c_eps * Dε + mc.c_del * Mε)
        δd = λ / w * (mc.c_eps * (1 - Dε) + mc.c_del * Mδ)
        ε = εd + εt
        E = Min * ε * dz
        s = plume_layer(p, mc, Min, σ, qv, qc, E, σ̄[i], qv̄[i], qc̄[i], pf, dz, w2, ε, θρf, 1;
                        drag = mc.alpha_d / H)
        pl.ent[i] += E
        Mout = 0.0
        if s.w2 > 0
            Mout = Min * exp((εd - δd) * dz)          # turbulent exchange is symmetric
            Mout = min(Mout, Min + E, mc.a_max * ρf * sqrt(s.w2))
        end
        pl.det[i] += Min + E - Mout
        pl.σx[i], pl.qvx[i], pl.qcx[i] = s.σ, s.qv, s.qc
        Mout > 0 || (Min = 0.0; break)
        pl.wf[f] = sqrt(s.w2)
        pl.M[f] = Mout
        pl.af[f] = Mout / (ρf * pl.wf[f])
        pl.σf[f], pl.qtf[f], pl.qcf[f] = s.σ, s.qv + s.qc, s.qc
        σ, qv, qc, w2, Min = s.σ, s.qv, s.qc, s.w2, Mout
        a, Bp, RHu = pl.af[f], s.B, s.RH
        zprev = g.zf[f]
    end
    if Min > 0
        pl.det[nz] += Min
        pl.σx[nz], pl.qvx[nz], pl.qcx[nz] = σ, qv, qc
    end
    return out(src)
end

"""
    mf_exchange(p, mc, g, st, cf, pr, up, dn) -> (; dH, dqv, dqc, Pb, Fh, nu)

Tendencies of the plume exchanges (GENERIC form, see above) per unit area: enthalpy `dH[i]` [W/m²]
and water `dqv`, `dqc` [kg/(m² s)] of the cells (fixed ρ: water against dry air), with every parcel
brought adiabatically to the cell pressure and mixed there; the start parcels take their excess
(updraft) or deficit (downdraft) from the cell they leave. `Fh` is the net enthalpy flux of the
plume and of the compensating environment at the faces (at the face pressure), and
`P_b m = -(dH + δFh)` the TKE source of the cells: the work of the adiabatic displacements, so that
the energy is exact. `nu = max Δt (inflow)/m` (≤ 1 keeps the cells convex mixtures).
"""
function mf_exchange(p::Params, mc::MoistCase, g::ZGrid, st::MZState, cf, pr, up, dn)
    nz = g.nz
    m = st.rho .* g.dz
    σ̄ = [c.σ for c in cf]
    qv̄ = st.rv ./ st.rho
    qc̄ = st.rc ./ st.rho
    hown = [h_of_T(p, mc, cf[i].T, qv̄[i], qc̄[i]) for i in 1:nz]
    dH = zeros(nz); dqv = zeros(nz); dqc = zeros(nz); inflow = zeros(nz)
    function into!(i, r, σ, qv, qc)                   # parcel (σ, q) replaces the mass r of cell i
        r > 0 || return
        dH[i] += r * (h_parcel(p, mc, σ, qv, qc, pr[i]) - hown[i])
        dqv[i] += r * (qv - qv̄[i])
        dqc[i] += r * (qc - qc̄[i])
        inflow[i] += r
    end
    function start!(s)                                # the start parcel leaves with its excess
        s.M0 > 0 || return
        dH[s.i] -= s.M0 * (h_parcel(p, mc, s.σ, s.qv, s.qc, pr[s.i]) - hown[s.i])
        dqv[s.i] -= s.M0 * (s.qv - qv̄[s.i])
        dqc[s.i] -= s.M0 * (s.qc - qc̄[s.i])
    end
    for P in (up, dn)
        for i in 1:nz
            into!(i, P.det[i], P.σx[i], P.qvx[i], P.qcx[i])
        end
        start!(P.src)
    end
    Fh = zeros(nz + 1)
    for f in 2:nz
        pf = 0.5 * (pr[f-1] + pr[f])
        if up.M[f] > 0                                # compensating subsidence: cell f into cell f - 1
            into!(f - 1, up.M[f], σ̄[f], qv̄[f], qc̄[f])
            qvu = up.qtu[f] - up.qcu[f]
            Fh[f] += up.M[f] * (h_parcel(p, mc, up.σu[f], qvu, up.qcu[f], pf) - h_parcel(p, mc, σ̄[f], qv̄[f], qc̄[f], pf))
        end
        if dn.M[f] < 0                                # compensating ascent: cell f - 1 into cell f
            Md = -dn.M[f]
            into!(f, Md, σ̄[f-1], qv̄[f-1], qc̄[f-1])
            qvd = dn.qtd[f] - dn.qcd[f]
            Fh[f] += Md * (h_parcel(p, mc, σ̄[f-1], qv̄[f-1], qc̄[f-1], pf) - h_parcel(p, mc, dn.σd[f], qvd, dn.qcd[f], pf))
        end
    end
    Pb = [-(dH[i] + Fh[i+1] - Fh[i]) / m[i] for i in 1:nz]
    nu = maximum(p.dt * inflow[i] / m[i] for i in 1:nz)
    return (; dH, dqv, dqc, Pb, Fh, nu)
end

"""
    mf_flux_form(p, mc, g, st, cf, pr, up, dn) -> (; dH, dqv, dqc, Pb, Fh, nu)

The earlier flux form of the mass flux, for comparison: face fluxes `M(σ_u - σ̄)`, `M(q_t,u - q̄_t)` (water
as vapour, environment upwind) added to the local GENERIC mixing with the face-mean `T`, `Δμ`, `υ`.
Energy-exact, but its entropy production is not controlled (counter-gradient fluxes).
"""
function mf_flux_form(p::Params, mc::MoistCase, g::ZGrid, st::MZState, cf, pr, up, dn)
    nz = g.nz
    m = st.rho .* g.dz
    σ̄ = [c.σ for c in cf]
    qt̄ = (st.rv .+ st.rc) ./ st.rho
    Fσ = zeros(nz + 1); Fq = zeros(nz + 1)
    for f in 2:nz
        if up.M[f] > 0
            Fσ[f] += up.M[f] * (up.σu[f] - σ̄[f])
            Fq[f] += up.M[f] * (up.qtu[f] - qt̄[f])
        end
        if dn.M[f] < 0
            Fσ[f] += dn.M[f] * (dn.σd[f] - σ̄[f-1])
            Fq[f] += dn.M[f] * (dn.qtd[f] - qt̄[f-1])
        end
    end
    Jh = zeros(nz + 1); Wk = zeros(nz + 1)
    for f in 2:nz
        a, b = cf[f-1], cf[f]
        Jh[f] = 0.5 * (a.T + b.T) * Fσ[f] + 0.5 * (a.Δμv + b.Δμv) * Fq[f]
        Wk[f] = (0.5 * (a.υσ + b.υσ) * Fσ[f] + 0.5 * (a.υv + b.υv) * Fq[f]) * (pr[f] - pr[f-1])
    end
    wk = [0.5 * Wk[i] + 0.5 * Wk[i+1] for i in 1:nz]
    dH = [Jh[i] - Jh[i+1] + wk[i] for i in 1:nz]
    dqv = [Fq[i] - Fq[i+1] for i in 1:nz]
    return (; dH, dqv, dqc = zeros(nz), Pb = -wk ./ m, Fh = Jh, nu = maximum(p.dt * abs(Fq[f]) for f in 1:nz+1) )
end

"""Column entropy `Σ Δz s` [J/(K m²)] of the moist column (uniform cells)."""
column_entropy(p::Params, mc::MoistCase, g::ZGrid, st::MZState) =
    sum(g.dz[i] * entropy_density(p, mc, temperature(p, mc, st.rho[i] - st.rv[i] - st.rc[i], st.rv[i], st.rc[i], st.E[i]),
                                  st.rho[i] - st.rv[i] - st.rc[i], st.rv[i], st.rc[i]) for i in eachindex(st.rho))

"""
    env_state(p, mc, g, st, i, P) -> (; Ve, ρ, ρv, ρc, E, Vu, Uu)

Environment of cell `i` with a prognostic updraft (mass `m_u`, entropy `σ_u`, `q_v,u`, `q_c,u`) at the cell
pressure `P`: updraft volume `V_u = m_u R_u T_u/P`, internal energy `U_u = m_u (h_u - R_u T_u)`; the environment
occupies `V_e = Δz - V_u` with the rest of mass, water and energy (densities on `V_e`). Without updraft the
cell itself.
"""
function env_state(p::Params, mc::MoistCase, g::ZGrid, st::MZState, i, P)
    mu = st.mu[i]
    mu > 0 || return (Ve = g.dz[i], ρ = st.rho[i], ρv = st.rv[i], ρc = st.rc[i], E = st.E[i], Vu = 0.0, Uu = 0.0)
    qvu, qcu = st.qvu[i], st.qcu[i]
    qdu = 1 - qvu - qcu
    Tu = T_of_sigma(p, mc, st.su[i], qdu, qvu, qcu, P)
    Ru = qdu * p.Rd + qvu * mc.Rv
    Vu = mu * Ru * Tu / P
    Uu = mu * (h_of_T(p, mc, Tu, qvu, qcu) - Ru * Tu)
    Ve = g.dz[i] - Vu
    return (Ve = Ve, ρ = (st.rho[i] * g.dz[i] - mu) / Ve, ρv = (st.rv[i] * g.dz[i] - mu * qvu) / Ve,
            ρc = (st.rc[i] * g.dz[i] - mu * qcu) / Ve, E = (st.E[i] * g.dz[i] - Uu) / Ve, Vu, Uu)
end

"""
Entropy functional of the column: environment (uniform on its volume) plus the prognostic updraft
`Σ m_u σ_u`, plus the subgrid variance ([`variance_entropy`](@ref)); without updraft the uniform cells.
"""
function total_entropy(p::Params, mc::MoistCase, g::ZGrid, st::MZState)
    any(>(0), st.mu) || return column_entropy(p, mc, g, st) + variance_entropy(p, mc, g, st)
    pr = pressures(p, mc, st)
    S = 0.0
    for i in eachindex(st.rho)
        e = env_state(p, mc, g, st, i, pr[i])
        ρd = e.ρ - e.ρv - e.ρc
        S += e.Ve * entropy_density(p, mc, temperature(p, mc, ρd, e.ρv, e.ρc, e.E), ρd, e.ρv, e.ρc) + st.mu[i] * st.su[i]
        mc.sgs_cloud && (S += e.Ve * variance_entropy_density(p, mc, e.ρ, e.ρv, e.ρc, e.E, st.sv[i]))
    end
    return S
end

"""Specific (σ, q_v, q_c) and temperature of the environment of every cell."""
function env_parcels(p::Params, mc::MoistCase, g::ZGrid, st::MZState, pr)
    map(eachindex(st.rho)) do i
        e = env_state(p, mc, g, st, i, pr[i])
        ρd = e.ρ - e.ρv - e.ρc
        T = temperature(p, mc, ρd, e.ρv, e.ρc, e.E)
        qv, qc = e.ρv / e.ρ, e.ρc / e.ρ
        (σ = sigma_p(p, mc, T, 1 - qv - qc, qv, qc, pr[i]), qv, qc, T, m = e.ρ * e.Ve)
    end
end

"""
    prog_inject!(p, mc, g, st, pr, ustar, Bs, wσ0, wq0, dt) -> (; dH, dW, dS, dKE, L, M0)

Surface source of the prognostic updraft: the updraft mass of the lowest cell is restored to
`a_s ρ₁ Δz₁` with environment air plus the excess `β <w'φ'>₀/σ_w` of σ and q_v, which is taken from the
surface fluxes (`dH`, `dW` are subtracted from the eddy-diffusion surface fluxes; `dS` is the entropy the
excess carries), and with `w = σ_w`, whose kinetic energy `dKE` is taken from the TKE; `L ≥ 0` is the
kinetic energy lost by mixing with the updraft already in the cell.
"""
function prog_inject!(p::Params, mc::MoistCase, g::ZGrid, st::MZState, pr, ustar, Bs, wσ0, wq0, dt)
    none = (dH = 0.0, dW = 0.0, dS = 0.0, dKE = 0.0, L = 0.0, M0 = 0.0)
    (mc.edmf && Bs > 0) || return none
    nz = g.nz
    zi = g.zf[end]
    for f in 2:nz
        if 0.5 * (st.theta[f-1] + st.theta[f]) > st.theta[1]
            zi = g.zf[f]
            break
        end
    end
    zi = max(zi, 100.0)
    z1 = g.zc[1]
    σw = 1.3 * cbrt(ustar^3 + 0.6 * Bs * zi * z1 / zi) * sqrt(max(1 - z1 / zi, 0.05))
    Δm = mc.a_s * st.rho[1] * g.dz[1] - st.mu[1]
    Δm > 0 || return none
    e = env_parcels(p, mc, g, st, pr)[1]
    σi = e.σ + mc.beta_u * wσ0 / σw
    qvi = e.qv + mc.beta_u * wq0 / σw
    hi = h_parcel(p, mc, σi, qvi, e.qc, pr[1])
    dH = Δm * (hi - h_parcel(p, mc, e.σ, e.qv, e.qc, pr[1]))
    dW = Δm * (qvi - e.qv)
    dS = Δm * (σi - e.σ)
    mu = st.mu[1]
    Hu = mu > 0 ? mu * h_parcel(p, mc, st.su[1], st.qvu[1], st.qcu[1], pr[1]) : 0.0
    mu1 = mu + Δm
    h = (Hu + Δm * hi) / mu1
    qv = (mu * st.qvu[1] + Δm * qvi) / mu1
    qc = (mu * st.qcu[1] + Δm * e.qc) / mu1
    st.su[1] = sigma_p(p, mc, T_of_h(p, mc, h, qv, qc), 1 - qv - qc, qv, qc, pr[1])
    st.qvu[1], st.qcu[1] = qv, qc
    w1 = (mu * st.wu[1] + Δm * σw) / mu1
    dKE = 0.5 * Δm * σw^2
    L = 0.5 * mu * st.wu[1]^2 + dKE - 0.5 * mu1 * w1^2
    st.mu[1], st.wu[1] = mu1, w1
    st.E[1] += dH / g.dz[1]
    st.rv[1] += dW / g.dz[1]
    return (; dH, dW, dS, dKE, L, M0 = Δm / dt)
end

"""
    displace_up(p, mc, σ, qv, qc, P) -> (; qv, qc, h)

Updraft parcel (σ, q_v, q_c) moved to the pressure P along the moist adiabat: σ and q_t fixed, frozen
composition while subsaturated, phase equilibrium (reversible, Δμ = 0) where it would be supersaturated.
"""
function displace_up(p::Params, mc::MoistCase, σ, qv, qc, P)
    qt = qv + qc
    qd = 1 - qt
    sup(c) = (T = T_of_sigma(p, mc, σ, qd, qt - c, c, P);
              (qt - c) - esat(mc, T) * (qd * p.Rd + (qt - c) * mc.Rv) / (mc.Rv * P))
    if sup(qc) > 0                                    # supersaturated: condense to equilibrium
        a, b = qc, qt
        fa, fb_ = sup(a), sup(b)
        if fb_ < 0
            for _ in 1:60
                c = 0.5 * (a + b)
                sup(c) > 0 ? (a = c) : (b = c)
                b - a < 1e-14 && break
            end
            qc = 0.5 * (a + b)
        else
            qc = qt
        end
        qv = qt - qc
    end
    T = T_of_sigma(p, mc, σ, qd, qv, qc, P)
    return (; qv, qc, h = h_of_T(p, mc, T, qv, qc))
end

"""
    prog_updraft!(p, mc, g, st, pr, dt) -> (; Pb, up, nu)

One step of the prognostic CliMA-like updraft (state `st.mu, st.su, st.qvu, st.qcu, st.wu`, part of the cell
totals):

1. vertical advection (upwind, CFL substeps): the updraft mass `X = m_u w Δt/Δz` of cell `j` rises into
   `j+1` along the moist adiabat ([`displace_up`](@ref)) and the same environment mass sinks from `j+1` into
   `j` (σ, q conserved), with
   the enthalpies at the new pressure; the released buoyancy work `δW = X[(h_u(p_j) - h_u(p_{j+1})) -
   (h_e(p_j) - h_e(p_{j+1}))]` goes with `1 - α_b` to the updraft kinetic energy and with `α_b` to the pressure
   part; where parcels cannot rise (`w² + 2(1-α_b)δW/X ≤ 0`) the updraft of the cell detrains completely;
2. entrainment/detrainment with the CliMA rates ([`updraft_clima`](@ref)), `E = m_u w ε`, `D = m_u w δ`, as an
   exchange inside the cell (enthalpy mixing; the cell totals are unchanged);
3. pressure drag `w/(1 + α_d w Δt/H)` and condensation at constant h and p.

All mixing is isobaric at exact enthalpies (Π ≥ 0); every loss of updraft kinetic energy (momentum mixing,
detrained kinetic energy, drag, the pressure part) is dissipated: the fraction `c_pk` goes to the TKE
(`Pb`), the rest heats the cell. The cell-total enthalpy change of the advection is `-Σ δW`, so the total
energy (with `½ m_u w²`) is exact.
"""
function prog_updraft!(p::Params, mc::MoistCase, g::ZGrid, st::MZState, pr, dt)
    nz = g.nz
    m = st.rho .* g.dz
    pool = zeros(nz)                                  # dissipated updraft kinetic energy [J/m²]
    neg = zeros(nz)                                   # negative pressure work, taken from the TKE
    Mflux = zeros(nz + 1)
    blocked = falses(nz)                              # updraft that cannot rise out of its cell
    cfl = maximum((st.mu[i] > 0 ? st.wu[i] * dt / g.dz[i] : 0.0) for i in 1:nz)
    ns = max(1, ceil(Int, cfl / 0.7))
    dts = dt / ns
    hp(σ, qv, qc, P) = h_parcel(p, mc, σ, qv, qc, P)
    function setu!(i, H, Qv, Qc, mass, mom, KEb)      # new updraft content of cell i
        if mass <= 1e-12 * m[i]
            pool[i] += KEb
            st.mu[i] = st.su[i] = st.qvu[i] = st.qcu[i] = st.wu[i] = 0.0
            return
        end
        h, qv, qc = H / mass, Qv / mass, Qc / mass
        st.su[i] = sigma_p(p, mc, T_of_h(p, mc, h, qv, qc), 1 - qv - qc, qv, qc, pr[i])
        st.qvu[i], st.qcu[i], st.mu[i] = qv, qc, mass
        st.wu[i] = mom / mass
        pool[i] += KEb - 0.5 * mass * st.wu[i]^2
    end
    for _ in 1:ns
        e = env_parcels(p, mc, g, st, pr)
        mu0, su0, qv0, qc0, w0 = copy(st.mu), copy(st.su), copy(st.qvu), copy(st.qcu), copy(st.wu)
        X = zeros(nz + 1); dW = zeros(nz + 1); win = zeros(nz + 1)
        dsp = Vector{NamedTuple{(:qv, :qc, :h), NTuple{3, Float64}}}(undef, nz + 1)
        for f in 2:nz
            j = f - 1
            (mu0[j] > 0 && w0[j] > 0) || continue
            dsp[f] = displace_up(p, mc, su0[j], qv0[j], qc0[j], pr[f])
            dw = (hp(su0[j], qv0[j], qc0[j], pr[j]) - dsp[f].h) -
                 (hp(e[f].σ, e[f].qv, e[f].qc, pr[j]) - hp(e[f].σ, e[f].qv, e[f].qc, pr[f]))
            w2 = w0[j]^2 + 2 * (1 - mc.alpha_b) * dw
            w2 > 0 || (blocked[j] = true; continue)
            X[f] = mu0[j] * w0[j] * dts / g.dz[j]
            dW[f] = X[f] * dw
            win[f] = sqrt(w2)
        end
        for i in 1:nz
            xin, xout = X[i], X[i+1]
            (xin > 0 || xout > 0) || continue
            hu = mu0[i] > 0 ? hp(su0[i], qv0[i], qc0[i], pr[i]) : 0.0
            dH = 0.0; dqv = 0.0; dqc = 0.0
            H = (mu0[i] - xout) * hu
            Qv = (mu0[i] - xout) * qv0[i]
            Qc = (mu0[i] - xout) * qc0[i]
            mom = (mu0[i] - xout) * w0[i]
            KEb = 0.5 * (mu0[i] - xout) * w0[i]^2
            if xout > 0                               # updraft out, environment in from above
                dH += xout * (hp(e[i+1].σ, e[i+1].qv, e[i+1].qc, pr[i]) - hu)
                dqv += xout * (e[i+1].qv - qv0[i])
                dqc += xout * (e[i+1].qc - qc0[i])
            end
            if xin > 0                                # updraft in from below, environment out
                d = dsp[i]                            # arrives along the moist adiabat
                hin = d.h
                dH += xin * (hin - hp(e[i].σ, e[i].qv, e[i].qc, pr[i]))
                dqv += xin * (d.qv - e[i].qv)
                dqc += xin * (d.qc - e[i].qc)
                H += xin * hin
                Qv += xin * d.qv
                Qc += xin * d.qc
                mom += xin * win[i]
                KEb += 0.5 * xin * win[i]^2
            end
            st.E[i] += dH / g.dz[i]
            st.rv[i] += dqv / g.dz[i]
            st.rc[i] += dqc / g.dz[i]
            setu!(i, H, Qv, Qc, mu0[i] - xout + xin, mom, KEb)
        end
        for f in 2:nz                                 # pressure part of the buoyancy work
            a = mc.alpha_b * dW[f]
            tgt = a >= 0 ? pool : neg
            tgt[f-1] += 0.5a
            tgt[f] += 0.5a
        end
        Mflux .+= X ./ dt
    end
    # entrainment and detrainment (CliMA rates), drag, condensation
    ftop = findlast(>(0), st.mu)
    H = ftop === nothing ? mc.H_min : max(g.zf[ftop+1], mc.H_min)
    e = env_parcels(p, mc, g, st, pr)
    ent = zeros(nz); det = zeros(nz); σx = zeros(nz); qvx = zeros(nz); qcx = zeros(nz)
    κ = p.Rd / p.cp
    for i in 1:nz
        mu = st.mu[i]
        mu > 0 || continue
        w = st.wu[i]
        hu = hp(st.su[i], st.qvu[i], st.qcu[i], pr[i])
        qdu = 1 - st.qvu[i] - st.qcu[i]
        Tu = T_of_sigma(p, mc, st.su[i], qdu, st.qvu[i], st.qcu[i], pr[i])
        a = mu / m[i]
        if w > 1e-3 && i < nz && !blocked[i]
            θρu = Tu * (qdu * p.Rd + st.qvu[i] * mc.Rv) / p.Rd * (p.p00 / pr[i])^κ
            θρe = e[i].T * ((1 - e[i].qv - e[i].qc) * p.Rd + e[i].qv * mc.Rv) / p.Rd * (p.p00 / pr[i])^κ
            Δb = p.g * (θρu - θρe) / θρe
            Δw = w / (1 - a)
            k = max(st.k[i], p.k_min)
            λ = min(abs(Δb) / Δw, mc.c_lam * abs(Δb) / sqrt(k))
            μ = Δb * (mc.chi_u - a) / Δw
            Dε = 1 / (1 + exp(-clamp(μ / mc.mu0, -50.0, 50.0)))
            qvs(T, qv, qd) = esat(mc, T) * (qd * p.Rd + qv * mc.Rv) / (mc.Rv * pr[i])
            RHu = st.qvu[i] / qvs(Tu, st.qvu[i], qdu)
            RHe = e[i].qv / qvs(e[i].T, e[i].qv, 1 - e[i].qv - e[i].qc)
            β = mc.beta_rh
            Mε = max(RHe^β - RHu^β, 0.0)^(1 / β)
            Mδ = max(RHu^β - RHe^β, 0.0)^(1 / β)
            εt = 2 * mc.c_gam * sqrt(k) / (w * H)
            ε = λ / w * (mc.c_eps * Dε + mc.c_del * Mε) + εt
            δ = λ / w * (mc.c_eps * (1 - Dε) + mc.c_del * Mδ) + εt
            Ex = mu * w * ε * dt
            Dx = min(mu * (1 - exp(-w * δ * dt)), mu)
            Dx = max(Dx, mu + Ex - mc.a_max * m[i])   # area cap
        else                                          # no ascent, blocked, or top cell: all detrains
            Ex, Dx = 0.0, mu
        end
        ent[i], det[i] = Ex / dt, Dx / dt
        σx[i], qvx[i], qcx[i] = st.su[i], st.qvu[i], st.qcu[i]
        he = hp(e[i].σ, e[i].qv, e[i].qc, pr[i])
        setu!(i, (mu - Dx) * hu + Ex * he, (mu - Dx) * st.qvu[i] + Ex * e[i].qv,
              (mu - Dx) * st.qcu[i] + Ex * e[i].qc, mu - Dx + Ex, (mu - Dx) * w, 0.5 * mu * w^2)
        st.mu[i] > 0 || continue
        w = st.wu[i]                                  # pressure drag
        wn = w / (1 + mc.alpha_d * abs(w) * dt / H)
        pool[i] += 0.5 * st.mu[i] * (w^2 - wn^2)
        st.wu[i] = wn
        qt = st.qvu[i] + st.qcu[i]                    # condensation at constant h and p
        Tu = T_of_sigma(p, mc, st.su[i], 1 - qt, st.qvu[i], st.qcu[i], pr[i])
        r = plume_condense(p, mc, Tu, qt, st.qcu[i], pr[i], dt)
        st.qvu[i], st.qcu[i] = r.qv, r.qc
        st.su[i] = sigma_p(p, mc, r.T, 1 - qt, r.qv, r.qc, pr[i])
    end
    Pb = zeros(nz)
    for i in 1:nz
        st.E[i] += (1 - mc.c_pk) * pool[i] / g.dz[i]
        Pb[i] = (mc.c_pk * pool[i] + neg[i]) / (m[i] * dt)
    end
    pl = empty_plume(nz)
    for f in 2:nz
        j = f - 1
        Mflux[f] > 0 || continue
        pl.M[f] = Mflux[f]
        pl.af[f] = st.mu[j] / m[j]
        pl.wf[f] = st.wu[j]
        pl.σf[f] = st.su[j]
        pl.qtf[f] = st.qvu[j] + st.qcu[j]
        pl.qcf[f] = st.qcu[j]
    end
    zi = ftop === nothing ? 100.0 : g.zf[ftop+1]
    up = (; M = pl.M, σu = pl.σf, qtu = pl.qtf, qcu = pl.qcf, wu = pl.wf, zi, au = pl.af,
          ent, det, σx, qvx, qcx, src = (i = 1, M0 = 0.0, σ = 0.0, qv = 0.0, qc = 0.0))
    return (; Pb, up, nu = cfl)
end

"""
    mirreversible!(p, mc, g, st) -> diagnostics

Irreversible physics of the moist column at fixed ρ (see the file header), followed by the
large-scale forcing (subsidence of σ, q_v, q_c, radiative heating, moisture sink; energy recorded as
`Fext`) and the implicit condensation (at constant E). `Q` is the surface energy input `J_h0 Δt`.
"""
function mirreversible!(p::Params, mc::MoistCase, g::ZGrid, st::MZState)
    nz, dt, w = g.nz, p.dt, p.w_impl
    m = st.rho .* g.dz
    cf = [mixing_coefficients(p, mc, st.rho[i], st.rv[i], st.rc[i], st.E[i]) for i in 1:nz]
    pr = [c.p for c in cf]
    ps = pr[1] + p.g * st.rho[1] * g.zc[1]
    Πs = (ps / p.p00)^(p.Rd / p.cp)
    rho_s = ps / (p.Rd * Πs * st.theta[1])            # θ_ρ: p = R_d ρ T_ρ
    # surface fluxes
    Fu = Fv = Ru = Rv = 0.0
    if mc.sfc === :most
        θs = mc.theta_s(st.t)
        ustar, _, tau_x, tau_y, wth, zeta = most_fluxes(p, g.zc[1], st.u[1], st.v[1], st.theta[1], θs)
        Fu, Fv = rho_s * tau_x, rho_s * tau_y
        wq = 0.0
        if mc.moist_sfc                                # saturated surface, same ψ_h as the heat flux
            Tsf = θs * Πs
            qs = esat(mc, Tsf) * p.Rd / (mc.Rv * ps)   # q_v of saturated air at the ground (q_d ≈ 1)
            ψh = zeta >= 0 ? -p.beta_h * zeta : 2.0 * log(0.5 * (1.0 + sqrt(1.0 - 16.0 * zeta)))
            wq = -ustar * p.kappa * (st.rv[1] / st.rho[1] - qs) / max(log(g.zc[1] / p.z0) - ψh, 0.5)
        end
    else
        ustar, wth, wq = mc.ustar, mc.wth0, mc.wq0
        Ru = Rv = rho_s * ustar^2 / max(hypot(st.u[1], st.v[1]), 0.1)
        zeta = 0.0
    end
    Ts = mc.sfc === :most ? mc.theta_s(st.t) * Πs : cf[1].T
    Es = rho_s * wq                                    # surface water flux [kg/(m² s)]
    Hs = rho_s * cf[1].cpm * Πs * wth                  # sensible heat flux [W/m²]
    if mc.sfc === :prescribed && !isnan(mc.shf)
        Hs = mc.shf
        Es = mc.lhf / (mc.L0 + (mc.cpv - mc.cl) * (Ts - mc.T0))
    end
    Jh0 = Hs + (mc.L0 + (mc.cpv - p.cp) * (Ts - mc.T0)) * Es
    Jσ0 = (Jh0 - cf[1].Δμv * Es) / cf[1].T
    vd0 = cf[1].υσ * Jσ0 + cf[1].υv * Es
    if mc.sfc === :prescribed
        Ls = -ustar^3 / (p.kappa * p.g * vd0)
        zeta = clamp(g.zc[1] / Ls, -5.0, 2.0)
    end
    # plumes of the start state
    prog = mc.mf_closure === :clima_prog
    Jh0_in, Es_in = Jh0, Es                            # total surface input (energy and water budgets)
    if prog                                            # prognostic updraft: exchange of the downdraft only
        up = (; (k => v for (k, v) in pairs(empty_plume(nz)))..., σu = zeros(nz + 1), qtu = zeros(nz + 1),
              qcu = zeros(nz + 1), wu = zeros(nz + 1), au = zeros(nz + 1), zi = 100.0,
              src = (i = 1, M0 = 0.0, σ = 0.0, qv = 0.0, qc = 0.0))
    else
        up = updraft(p, mc, g, st, cf, pr, ustar, p.g * vd0, Jσ0 / rho_s, Es / rho_s)
    end
    dn = downdraft(p, mc, g, st, cf, pr)
    mf = mc.mf_form === :flux ? mf_flux_form(p, mc, g, st, cf, pr, up, dn) : mf_exchange(p, mc, g, st, cf, pr, up, dn)
    S0 = total_entropy(p, mc, g, st)
    inj = (dH = 0.0, dW = 0.0, dS = 0.0, dKE = 0.0, L = 0.0, M0 = 0.0)
    S_inj = S0
    if prog                                            # surface source of the updraft, from the surface fluxes
        inj = prog_inject!(p, mc, g, st, pr, ustar, p.g * vd0, Jσ0 / rho_s, Es / rho_s, dt)
        Jh0 -= inj.dH / dt
        Es -= inj.dW / dt
        Jσ0 = (Jh0 - cf[1].Δμv * Es) / cf[1].T
        vd0 = cf[1].υσ * Jσ0 + cf[1].υv * Es
        S_inj = total_entropy(p, mc, g, st)
    end
    c = mc.n2_sat ? closure(p, g, st; N2 = buoyancy_frequency_moist(p, mc, g, st, pr)) : closure(p, g, st)
    zero_src = zeros(nz)
    Km, Kh = c.Km, c.Kh

    # momentum and shear production (as the dry columns)
    Dm = conductance(p, g, st, Km)
    u_old, v_old = copy(st.u), copy(st.v)
    Fu = diffusion_step!(st.u, m, Dm, Fu, zero_src, dt; w, robin = Ru)
    Fv = diffusion_step!(st.v, m, Dm, Fv, zero_src, dt; w, robin = Rv)
    um = w .* st.u .+ (1 - w) .* u_old
    vm = w .* st.v .+ (1 - w) .* v_old
    Ps = zeros(nz)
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


    # GENERIC mixing of σ, q_v, q_c with one diffusivity (eddy diffusion; of the environment when the
    # updraft is prognostic)
    Dh = conductance(p, g, st, Kh)
    if prog
        ev = [env_state(p, mc, g, st, i, pr[i]) for i in 1:nz]
        cfe = [mixing_coefficients(p, mc, e.ρ, e.ρv, e.ρc, e.E) for e in ev]
        me = [e.ρ * e.Ve for e in ev]
        qv = [e.ρv / e.ρ for e in ev]
        qc = [e.ρc / e.ρ for e in ev]
    else
        cfe, me = cf, m
        qv = st.rv ./ st.rho
        qc = st.rc ./ st.rho
    end
    σ = [cfe[i].σ for i in 1:nz]
    σ0, qv0, qc0 = copy(σ), copy(qv), copy(qc)
    Ssfc = Jσ0 * dt + inj.dS
    diffusion_step!(σ, me, Dh, Jσ0, zero_src, dt; w)
    diffusion_step!(qv, me, Dh, Es, zero_src, dt; w)
    diffusion_step!(qc, me, Dh, 0.0, zero_src, dt; w)
    flux(φ, φ0, f) = -Dh[f] * ((w * φ[f] + (1 - w) * φ0[f]) - (w * φ[f-1] + (1 - w) * φ0[f-1]))
    Jh = zeros(nz + 1)
    Wk = zeros(nz + 1)                                 # pressure work of the drift v_d δp (= -P_b)
    Jh[1] = Jh0
    Wk[1] = vd0 * (pr[1] - ps)
    Fq = zeros(nz + 1)
    Fq[1] = Es
    if mc.sat_drift
        sc = [saturated_coefficients(p, mc, cfe[i], qv0[i] + qc0[i]) for i in 1:nz]
        Ccell = drift_cloud_fraction(p, mc, prog ? [(ρ = e.ρ, ρv = e.ρv, ρc = e.ρc, E = e.E) for e in ev] :
                                     [(ρ = st.rho[i], ρv = st.rv[i], ρc = st.rc[i], E = st.E[i]) for i in 1:nz],
                                     cfe, st.sv)
    end
    for f in 2:nz
        a, b = cfe[f-1], cfe[f]
        Js, jv, jc = flux(σ, σ0, f), flux(qv, qv0, f), flux(qc, qc0, f)
        Jh[f] = 0.5 * (a.T + b.T) * Js + 0.5 * (a.Δμv + b.Δμv) * jv + 0.5 * (a.Δμc + b.Δμc) * jc
        υσ, υv, υc = 0.5 * (a.υσ + b.υσ), 0.5 * (a.υv + b.υv), 0.5 * (a.υc + b.υc)
        vd = υσ * Js + υv * jv + υc * jc
        δp = pr[f] - pr[f-1]
        if mc.sat_drift && min(Ccell[f-1], Ccell[f]) > 0
            vs = 0.5 * (sc[f-1].υσ + sc[f].υσ) * Js + 0.5 * (sc[f-1].υq + sc[f].υq) * (jv + jc)
            Da = 0.5 * (st.k[f-1] + st.k[f]) / max(0.5 * (st.eps[f-1] + st.eps[f]), p.eps_min) / mc.tau_c
            φ = min(Ccell[f-1], Ccell[f]) * Da / (1 + Da)
            gain = -(vs - vd) * δp                     # extra work to the TKE for φ = 1 [W/m²]
            if gain > 0                                # limiter: at most the frozen entropy production × T
                TΠ = -(Js * (b.T - a.T - υσ * δp) + jv * (b.Δμv - a.Δμv - υv * δp) + jc * (b.Δμc - a.Δμc - υc * δp))
                φ = min(φ, max(TΠ, 0.0) / gain)
            end
            vd += φ * (vs - vd)
        end
        Wk[f] = vd * δp
        Fq[f] = jv + jc
    end
    Pb = zeros(nz)
    for i in 1:nz
        wk = (i == 1 ? Wk[1] : 0.5 * Wk[i]) + (i < nz ? 0.5 * Wk[i+1] : 0.0)
        st.E[i] += dt * (Jh[i] - Jh[i+1] + wk) / g.dz[i]
        Pb[i] = -wk / m[i]
        st.rv[i] = (me[i] * qv[i] + st.mu[i] * st.qvu[i]) / g.dz[i]
        st.rc[i] = (me[i] * qc[i] + st.mu[i] * st.qcu[i]) / g.dz[i]
    end
    Pb[1] -= inj.dKE / (m[1] * dt)                     # kinetic energy of the injected updraft air
    S_ed = total_entropy(p, mc, g, st)
    # mass-flux part: the plume exchanges of the start state (explicit), buoyancy work to the TKE
    for i in 1:nz
        heat = (1 - mc.c_pk) * max(mf.Pb[i], 0.0)    # plume dissipation, ≥ 0
        st.E[i] += dt * (mf.dH[i] / g.dz[i] + st.rho[i] * heat)
        st.rv[i] += dt * mf.dqv[i] / g.dz[i]
        st.rc[i] += dt * mf.dqc[i] / g.dz[i]
        Pb[i] += mf.Pb[i] - heat
    end
    if prog                                            # prognostic updraft step
        st.E[1] += (1 - mc.c_pk) * inj.L / g.dz[1]
        Pb[1] += mc.c_pk * inj.L / (m[1] * dt)
        pu = prog_updraft!(p, mc, g, st, pr, dt)
        Pb .+= pu.Pb
        up = merge(pu.up, (src = (i = 1, M0 = inj.M0, σ = 0.0, qv = 0.0, qc = 0.0),))
        mf = merge(mf, (nu = pu.nu,))
    end
    S_mf = total_entropy(p, mc, g, st)
    set_theta!(p, mc, st)

    # dissipation rate and TKE (as the dry columns)
    Dk = conductance(p, g, st, c.Kk)
    if p.closure == :keps
        k_old = max.(st.k, p.k_min)
        e_old = max.(st.eps, p.eps_min)
        De = conductance(p, g, st, c.Ke)
        Se = zeros(nz)
        sink_e = zeros(nz)
        for i in 1:nz
            C3 = Pb[i] > 0 ? p.C_eps3u : p.C_eps3s
            rr = e_old[i] / k_old[i]
            src = rr * (p.C_eps1 * Ps[i] + C3 * Pb[i])
            Se[i] = max(src, 0.0)
            sink_e[i] = p.C_eps2 * rr + max(-src, 0.0) / e_old[i]
        end
        diffusion_step!(st.eps, m, De, 0.0, Se, dt; sink = sink_e, w, fix1 = eps_surface(p, g, ustar, zeta))
        limit_eps!(p, g, st, c.N2)
        sink = st.eps ./ k_old
        sink[1] = eps_layer(p, g, ustar, zeta) / k_old[1]
        diffusion_step!(st.k, m, Dk, 0.0, Ps .+ Pb, dt; sink, w)
        eps = sink .* st.k
    else
        sink = [p.c_eps * sqrt(max(st.k[i], p.k_min)) / c.lm[i] for i in 1:nz]
        diffusion_step!(st.k, m, Dk, 0.0, Ps .+ Pb, dt; sink, w)
        eps = sink .* st.k
        st.eps .= eps
    end
    st.E .+= st.rho .* eps .* dt                       # dissipative heating at constant volume
    S_diss = total_entropy(p, mc, g, st)

    # large-scale forcing (external energy Fext)
    IE0 = sum(g.dz .* st.E)
    Wt0 = sum(g.dz .* (st.rv .+ st.rc))
    wls = mc.w_ls.(g.zc)
    if any(!iszero, wls)
        cf2 = [mixing_coefficients(p, mc, st.rho[i], st.rv[i], st.rc[i], st.E[i]) for i in 1:nz]
        σs = [x.σ for x in cf2]
        qvs, qcs = st.rv ./ st.rho, st.rc ./ st.rho
        for i in 1:nz-1                               # upwind from above (w_ls ≤ 0)
            wls[i] < 0 || continue
            fac = -dt * wls[i] / g.dzf[i+1]
            σn = σs[i] + fac * (σs[i+1] - σs[i])
            st.rv[i] = st.rho[i] * (qvs[i] + fac * (qvs[i+1] - qvs[i]))
            st.rc[i] = st.rho[i] * max(qcs[i] + fac * (qcs[i+1] - qcs[i]), 0.0)
            ρd = st.rho[i] - st.rv[i] - st.rc[i]
            T = temperature_of_entropy(p, mc, st.rho[i] * σn, ρd, st.rv[i], st.rc[i], cf2[i].T)
            st.E[i] = ie_moist(p, mc, T, ρd, st.rv[i], st.rc[i])
        end
    end
    for i in 1:nz
        ρd = st.rho[i] - st.rv[i] - st.rc[i]
        T = temperature(p, mc, ρd, st.rv[i], st.rc[i], st.E[i])
        Π = (pressure_moist(p, mc, ρd, st.rv[i], st.rc[i], st.E[i]) / p.p00)^(p.Rd / p.cp)
        cpm = (p.cp * ρd + mc.cpv * st.rv[i] + mc.cl * st.rc[i]) / st.rho[i]
        st.E[i] += st.rho[i] * cpm * Π * mc.dthdt_rad(g.zc[i]) * dt
        dq = mc.dqdt_ls(g.zc[i]) * dt * st.rho[i]       # vapour exchanged against dry air at fixed T
        if dq != 0
            T = temperature(p, mc, ρd, st.rv[i], st.rc[i], st.E[i])   # after the radiative heating
            dq = max(dq, -st.rv[i])
            st.rv[i] += dq
            ρd -= dq
            st.E[i] = ie_moist(p, mc, T, ρd, st.rv[i], st.rc[i])
        end
    end
    if mc.radiation !== nothing                        # radiative flux divergence
        Frad = mc.radiation(p, mc, g, st)
        for i in 1:nz
            st.E[i] -= dt * (Frad[i+1] - Frad[i]) / g.dz[i]
        end
    end
    Fext = sum(g.dz .* st.E) - IE0
    Fw = sum(g.dz .* (st.rv .+ st.rc)) - Wt0
    S_ext = total_entropy(p, mc, g, st)

    # condensation (implicit Fischer–Burmeister relaxation at constant E), or with the subgrid cloud
    # fraction: implicit relaxation to the condensate of the Gaussian deficit (at constant E and q_t)
    cond = 0.0
    Cenv = zeros(nz)
    store_ed = store_mf = 0.0
    S_sv = S_ext
    # with a prognostic updraft the condensation and the subgrid cloud act on the environment (densities on
    # its volume V_e); the updraft content is added back afterwards
    stc, dzv = st, g.dz
    if prog
        prc = pressures(p, mc, st)
        ev = [env_state(p, mc, g, st, i, prc[i]) for i in 1:nz]
        stc = copy(st)
        stc.rho .= [e.ρ for e in ev]; stc.rv .= [e.ρv for e in ev]; stc.rc .= [e.ρc for e in ev]
        stc.E .= [e.E for e in ev]
        stc.mu .= 0.0
        dzv = [e.Ve for e in ev]
    end
    function backmap!()
        prog || return
        for i in 1:nz
            st.rv[i] = (stc.rv[i] * dzv[i] + st.mu[i] * st.qvu[i]) / g.dz[i]
            st.rc[i] = (stc.rc[i] * dzv[i] + st.mu[i] * st.qcu[i]) / g.dz[i]
        end
        st.sv .= stc.sv
    end
    if mc.sgs_cloud
        sp = sgs_production(p, mc, g, stc, Kh, up, dn, pressures(p, mc, stc))
        # detrained variance (explicit): the entropy stored in it is bounded by the mixing entropy of the
        # detrainment, so that the net production of the mass flux stays ≥ 0
        for i in 1:nz
            sp.prod_mf[i] > 0 || continue
            Sv(x) = dzv[i] * variance_entropy_density(p, mc, stc.rho[i], stc.rv[i], stc.rc[i], stc.E[i], x)
            S0i = Sv(stc.sv[i])
            add = dt * sp.prod_mf[i]
            if S0i - Sv(stc.sv[i] + add) > sp.Πdet[i]
                lo, hi = 0.0, 1.0
                for _ in 1:50
                    f = 0.5 * (lo + hi)
                    S0i - Sv(stc.sv[i] + f * add) > sp.Πdet[i] ? (hi = f) : (lo = f)
                end
                add *= lo
            end
            store_mf += Sv(stc.sv[i] + add) - S0i
            stc.sv[i] += add
        end
        # implicit diffusion, production by the mean gradients, dissipation over c_sgs τ; the entropy stored
        # by the gradient production (secant slope per cell) is booked against the eddy diffusion
        sv0 = copy(stc.sv)
        diffusion_step!(stc.sv, m, Dh, 0.0, sp.prod_ed, dt; sink = 1 ./ (mc.c_sgs .* sp.τ), w)
        stc.sv .= max.(stc.sv, 0.0)
        for i in 1:nz
            Sv(x) = dzv[i] * variance_entropy_density(p, mc, stc.rho[i], stc.rv[i], stc.rc[i], stc.E[i], x)
            d = stc.sv[i] - sv0[i]
            h = 1e-6 * max(sv0[i], 1e-12)
            k = abs(d) > h ? (Sv(stc.sv[i]) - Sv(sv0[i])) / d : (Sv(sv0[i] + h) - Sv(sv0[i])) / h
            store_ed += k * dt * sp.prod_ed[i]
        end
        backmap!()
        S_sv = total_entropy(p, mc, g, st)
        for i in 1:nz
            gc = sgs_cloud_pdf(mc, sp.sbar[i], sqrt(stc.sv[i]))
            Wt = stc.rv[i] + stc.rc[i]
            ρcs = sgs_equilibrium(p, mc, stc.rho[i], Wt, stc.E[i], stc.sv[i])
            ρc = (stc.rc[i] + dt / mc.tau_c * ρcs) / (1 + dt / mc.tau_c)
            cond += (ρc - stc.rc[i]) * dzv[i]
            stc.rv[i], stc.rc[i] = Wt - ρc, ρc
            Cenv[i] = gc.C
        end
    else
        for i in 1:nz
            r = condense(p, mc, stc.rho[i], stc.rv[i], stc.rc[i], stc.E[i], dt)
            cond += (r.ρc - stc.rc[i]) * dzv[i]
            stc.rv[i], stc.rc[i] = r.ρv, r.ρc
        end
    end
    backmap!()
    set_theta!(p, mc, st)
    S_c = total_entropy(p, mc, g, st)

    clip = 0.0
    for i in 1:nz
        kn = max(st.k[i], p.k_min)
        clip += m[i] * (kn - st.k[i])
        st.k[i] = kn
    end
    tau0 = hypot(Fu, Fv) / rho_s
    # entropy budget of the step [J/(K m²)]: surface input, productions of the eddy diffusion, the mass
    # flux, the dissipation and the condensation, and the change by the external forcing
    ent = (Ssfc = Ssfc, Pi_ed = S_ed - S_inj - Jσ0 * dt + store_ed, Pi_mf = S_mf - S_ed + store_mf + (S_inj - S0 - inj.dS),
           Pi_diss = S_diss - S_mf,
           Sext = S_ext - S_diss, Pi_sv = S_sv - S_ext - store_ed - store_mf, Pi_cond = S_c - S_sv)
    return (; ustar, tau0, c, Ps, Pb, eps, clip, Q = Jh0_in * dt, Qw = Es_in * dt, Fext, Fw, cond, Fq, ps, up, dn, mf, ent, Cenv)
end

"""Exact Coriolis rotation of the ageostrophic wind about the geostrophic profile of the case."""
function mcoriolis!(mc::MoistCase, g::ZGrid, st::MZState, tau)
    c, s = cos(mc.f * tau), sin(mc.f * tau)
    for i in eachindex(st.u)
        ug, vg = mc.ug(g.zc[i]), mc.vg(g.zc[i])
        ua, va = st.u[i] - ug, st.v[i] - vg
        st.u[i] = ug + ua * c + va * s
        st.v[i] = vg - ua * s + va * c
    end
    return st
end

"""
    mzstep!(p, mc, g, st) -> diagnostics

`R(Δt/2) ∘ I(Δt) ∘ D(Δt) ∘ R(Δt/2)` for the moist column; `W` is the work of the geostrophic
pressure gradient.
"""
function mzstep!(p::Params, mc::MoistCase, g::ZGrid, st::MZState)
    ke() = sum(st.rho .* g.dz .* 0.5 .* (st.u .^ 2 .+ st.v .^ 2))
    k0 = ke()
    mcoriolis!(mc, g, st, 0.5 * p.dt)
    W = ke() - k0
    Sa = total_entropy(p, mc, g, st)
    dd = mdynamics!(p, mc, g, st)
    Sdyn = total_entropy(p, mc, g, st) - Sa
    d = mirreversible!(p, mc, g, st)
    k1 = ke()
    mcoriolis!(mc, g, st, 0.5 * p.dt)
    W += ke() - k1
    st.t += p.dt
    return (; d..., dd..., W, Sdyn)
end

"""Liquid-water potential temperature `θ_l = (T - L0 q_c/c_pd)(p00/p)^(R_d/c_pd)` [K]."""
function theta_l(p::Params, mc::MoistCase, st::MZState, i)
    ρd = st.rho[i] - st.rv[i] - st.rc[i]
    T = temperature(p, mc, ρd, st.rv[i], st.rc[i], st.E[i])
    pr = pressure_moist(p, mc, ρd, st.rv[i], st.rc[i], st.E[i])
    return (T - mc.L0 * st.rc[i] / st.rho[i] / p.cp) * (p.p00 / pr)^(p.Rd / p.cp)
end

"""
Cloud fraction of the cells. With `mc.sgs_cloud`: the Gaussian environment fraction `Cenv` plus the
cloudy updraft area. Otherwise: 1 where the grid mean is cloudy (q_c > `qmin` and saturated, q_v ≥ 0.99 q_vs;
condensate detrained into unsaturated air evaporates and is not counted), else the updraft area where
the updraft at a bounding face is cloudy (q_c,u > `qmin`), else 0.
"""
function cloud_fraction(p::Params, mc::MoistCase, g::ZGrid, st::MZState, up; qmin = 1e-6, Cenv = nothing)
    if mc.sgs_cloud && Cenv !== nothing                # environment fraction of the Gaussian scheme + updraft
        return [min(1.0, Cenv[i] + max(up.qcu[i] > qmin ? up.au[i] : 0.0, up.qcu[i+1] > qmin ? up.au[i+1] : 0.0))
                for i in 1:g.nz]
    end
    function sat(i)
        ρd = st.rho[i] - st.rv[i] - st.rc[i]
        T = temperature(p, mc, ρd, st.rv[i], st.rc[i], st.E[i])
        return st.rv[i] >= 0.99 * esat(mc, T) / (mc.Rv * T)
    end
    return [(st.rc[i] / st.rho[i] > qmin && sat(i)) ? 1.0 :
            max(up.qcu[i] > qmin ? up.au[i] : 0.0, up.qcu[i+1] > qmin ? up.au[i+1] : 0.0)
            for i in 1:g.nz]
end

"""Updraft liquid water path `Σ a_u ρ_f q_c,u Δz_f` [kg/m²]."""
updraft_lwp(mc::MoistCase, g::ZGrid, st::MZState, up) =
    sum(up.au[f] * zface_density(g, st.rho, f) * up.qcu[f] * g.dzf[f] for f in 2:g.nz if up.M[f] > 0; init = 0.0)

"""Cloud base and top [m] (faces of the cells with q_c > `qmin`), NaN without cloud."""
function cloud_extent(g::ZGrid, st::MZState; qmin = 1e-6)
    idx = findall(i -> st.rc[i] / st.rho[i] > qmin, 1:g.nz)
    isempty(idx) && return (NaN, NaN)
    return g.zf[first(idx)], g.zf[last(idx)+1]
end

"""
    run_mzscm(p = bomex_params(), mc = bomex(); zf = nothing, verbose = true) -> NamedTuple

Integrates the moist z column. Time series every `p.dt_diag`: surface fluxes, liquid water path,
cloud base and top, energies and the residuals `res = E(t) - E(0) - ΣW - ΣQ - ΣFext - Σclip` (energy)
and `resw = W_t(t) - W_t(0) - Σ E_s Δt - Σ (water forcing)` (water).
"""
function run_mzscm(p::Params = bomex_params(), mc::MoistCase = bomex(); zf = nothing, verbose::Bool = true)
    g = zf === nothing ? ZGrid(p) : ZGrid(p; zf)
    st = init_mzstate(p, mc, g)
    nsteps = round(Int, p.t_end / p.dt)
    ndiag = round(Int, p.dt_diag / p.dt)
    nhour = round(Int, 3600.0 / p.dt)
    e0 = energy(p, mc, g, st)
    W = Q = Qw = Fw = Fext = clip = Qnum = 0.0
    en = Dict(k => 0.0 for k in (:Ssfc, :Pi_ed, :Pi_mf, :Pi_diss, :Sext, :Pi_sv, :Pi_cond, :Sdyn))
    Pimf_min = Pied_min = Pisv_min = Picond_min = Inf
    S0 = total_entropy(p, mc, g, st)
    ts = NamedTuple[]
    hourly = Dict{Int,MZState}(0 => copy(st))
    d = nothing
    verbose && @printf("TKE.jl moist z column  %s  H = %g m  dz = %g m  dt = %g s  τ_c = %g s\n", p.closure,
                       g.zf[end], g.dz[1], p.dt, mc.tau_c)
    for n in 1:nsteps
        d = mzstep!(p, mc, g, st)
        W += d.W
        Q += d.Q
        Fext += d.Fext
        clip += d.clip
        Qnum += d.Qnum
        Qw += d.Qw
        Fw += d.Fw
        for k in (:Ssfc, :Pi_ed, :Pi_mf, :Pi_diss, :Sext, :Pi_sv, :Pi_cond)
            en[k] += d.ent[k]
        end
        en[:Sdyn] += d.Sdyn
        Pimf_min = min(Pimf_min, d.ent.Pi_mf)
        Pied_min = min(Pied_min, d.ent.Pi_ed)
        Pisv_min = min(Pisv_min, d.ent.Pi_sv)
        Picond_min = min(Picond_min, d.ent.Pi_cond)
        if n % ndiag == 0 || n == 1
            e = energy(p, mc, g, st)
            zb, zt = cloud_extent(g, st)
            tau = stress(p, g, st, d.c.Km, d.tau0)
            cfr = cloud_fraction(p, mc, g, st, d.up; Cenv = d.Cenv)
            cl = findall(>(1e-3), cfr)
            ztop_u = (f = findlast(>(0), d.up.M); f === nothing ? NaN : g.zf[f])
            push!(ts, (time_h = st.t / 3600, ustar = d.ustar, lwp = sum(g.dz .* st.rc), zbase = zb, ztop = zt,
                       lwp_u = updraft_lwp(mc, g, st, d.up), cover = maximum(cfr),
                       cbase = isempty(cl) ? NaN : g.zf[first(cl)], ctop = isempty(cl) ? NaN : g.zf[last(cl)+1],
                       ztop_u = ztop_u, Mmax = maximum(d.up.M), Mdmin = minimum(d.dn.M),
                       zbot_d = (f = findfirst(<(0), d.dn.M); f === nothing ? NaN : g.zf[f]), zi = d.up.zi,
                       qcmax = maximum(st.rc ./ st.rho), h = bl_depth(g, tau), p_s = d.ps,
                       KE = e.KE, KEw = e.KEw, TKE = e.TKE, IE = e.IE, PE = e.PE, E = e.E, Wt = e.Wt,
                       wmax = d.wmax, iters = d.iters, W = W, Q = Q, Fext = Fext, clip = clip, Qnum = Qnum,
                       Qw = Qw, res = e.E - e0.E - W - Q - Fext - clip, resw = e.Wt - e0.Wt - Qw - Fw, dM = e.M - e0.M,
                       dS = total_entropy(p, mc, g, st) - S0, Ssfc = en[:Ssfc], Pi_ed = en[:Pi_ed], Pi_mf = en[:Pi_mf],
                       Pi_diss = en[:Pi_diss], Pi_cond = en[:Pi_cond], Sext = en[:Sext], Sdyn = en[:Sdyn],
                       Pi_sv = en[:Pi_sv], Pimf_min = Pimf_min, Pied_min = Pied_min, Pisv_min = Pisv_min,
                       Picond_min = Picond_min, nu_mf = d.mf.nu))
        end
        if n % nhour == 0
            hr = n ÷ nhour
            hourly[hr] = copy(st)
            if verbose
                r = ts[end]
                @printf("hour %2d  LWP %6.2f + %5.2f g/m²  cloud %5.0f–%5.0f m  cover %.2f  M_max %.3f  updraft top %5.0f  res/|Q| %.1e\n",
                        hr, 1e3 * r.lwp, 1e3 * r.lwp_u, r.cbase, r.ctop, r.cover, r.Mmax, r.ztop_u,
                        r.res / max(abs(r.Q), 1e-30))
            end
        end
    end
    return (; p, mc, g, state = st, ts, hourly)
end
