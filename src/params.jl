"""
    Params(; kw...)

All parameters of the column model. The defaults are the GABLS1 specification
(400 m domain, 6.25 m grid, TKE initialised with `0.4 (1 - z/250)^3`), the k–ε closure of the
compressible GENERIC formulation, backward-Euler diffusion and implicit surface fluxes.

`closure = :keps` (default) uses `ν_t = C_μ k²/ε` with a prognostic dissipation rate,
`closure = :mixing_length` the 1.5-order closure `K_m = c_k l √k f_stab`, `ε = c_ε k^{3/2}/l`.
"""
Base.@kwdef struct Params
    # domain and time
    H::Float64 = 400.0              # initial domain height [m] (the layers have fixed mass)
    nz::Int = 64                    # number of layers (initial dz = H/nz)
    dt::Float64 = 10.0              # time step [s]
    t_end::Float64 = 9 * 3600.0     # simulated time [s]
    dt_diag::Float64 = 300.0        # interval of the time-series diagnostics [s]
    # GABLS1 forcing
    f::Float64 = 1.39e-4            # Coriolis parameter [1/s]
    Ug::Float64 = 8.0               # geostrophic wind [m/s]
    Vg::Float64 = 0.0
    theta_sfc0::Float64 = 265.0     # initial surface potential temperature [K]
    cooling::Float64 = -0.25 / 3600 # surface cooling rate [K/s]
    z0::Float64 = 0.1               # roughness length for momentum and heat [m]
    beta_m::Float64 = 4.8           # Businger–Dyer stable constants
    beta_h::Float64 = 7.8
    tke0_exp::Int = 3               # initial TKE 0.4 (1 - z/250)^tke0_exp (GABLS1: 3)
    # dry air
    g::Float64 = 9.81
    cp::Float64 = 1004.0
    Rd::Float64 = 287.04
    p_s::Float64 = 1.0e5            # surface pressure [Pa] (constant: the column mass is fixed)
    p00::Float64 = 1.0e5            # reference pressure of θ [Pa]
    kappa::Float64 = 0.4            # von Kármán constant
    # turbulent entropy s_K = c_S ρ ln(K ρ^(-5/3)), Θ = k/c_S; counter-gradient Γ_d θ/Θ
    c_S::Float64 = 0.0              # [J/(kg K)]; equipartition estimate ~1e-26, 0 switches it off
    # closure
    closure::Symbol = :keps         # :keps or :mixing_length
    # k–ε (Launder & Spalding 1974; C_ε3 = 0 in stable stratification ⇒ R_f,crit = 0.25)
    C_mu::Float64 = 0.09
    C_eps1::Float64 = 1.44
    C_eps2::Float64 = 1.92
    C_eps3s::Float64 = 0.0          # C_ε3 for P_b < 0
    C_eps3u::Float64 = 1.0          # C_ε3 for P_b > 0
    sigma_k::Float64 = 1.0
    sigma_eps::Float64 = 1.3
    Pr_t::Float64 = 1.0             # K_h = ν_t/Pr_t (equal for all scalars)
    eps_min::Float64 = 1e-12        # dissipation floor [m²/s³]
    # mixing-length closure
    c_k::Float64 = 0.4              # K_m = c_k l sqrt(k) f_stab
    c_eps::Float64 = 0.7            # eps = c_eps k^(3/2) / l
    c_h::Float64 = 1.0              # K_h = c_h K_m
    c_e::Float64 = 1.0              # K_k = c_e K_m
    ri_fac::Float64 = 4.0           # f_stab = 1/(1 + ri_fac Ri); 0 switches it off
    # length scales (both closures)
    c_b::Float64 = 0.76             # buoyancy length l_b = c_b sqrt(k)/N
    l_inf::Float64 = 50.0           # Blackadar asymptotic length [m] (mixing-length closure)
    l_max::Float64 = Inf            # upper bound of C_μ^{3/4} k^{3/2}/ε in k–ε [m]
    l_min::Float64 = 0.1            # lower bound of the mixing length [m]
    k_min::Float64 = 1e-5           # TKE floor [m^2/s^2]
    # numerics
    w_impl::Float64 = 1.0           # implicitness of the vertical diffusion (1/2 Crank–Nicolson, 1 backward Euler)
    sfc_implicit::Symbol = :jacobian  # surface fluxes: :jacobian (linearized MOST, full derivative), :frozen (bulk coefficients of level n), :explicit
    # z-coordinate compressible column (ZGrid, run_zscm)
    alpha_ac::Float64 = 0.55        # off-centring of the implicit vertical acoustics (1/2: no damping); the damped
                                    # kinetic energy of w heats the air
    newton_tol::Float64 = 1e-14     # relative update of the Newton iteration of the vertical dynamics
end

"""GABLS1 specification (keyword arguments override)."""
gabls1(; kw...) = Params(; kw...)
