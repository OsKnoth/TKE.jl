"""
    Params(; kw...)

All parameters of the column model. The defaults are the GABLS1 specification
(400 m domain, 6.25 m grid, TKE initialised with `0.4 (1 - z/250)^3`) combined with the
closure constants and the surface layer of the original `v2` script, and the energy-consistent
scheme. `gabls1_v2()` returns the exact set-up of the original script.
"""
Base.@kwdef struct Params
    # domain and time
    H::Float64 = 400.0              # domain height [m]
    nz::Int = 64                    # number of cells (dz = H/nz)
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
    # physical constants
    g::Float64 = 9.81
    cp::Float64 = 1004.0
    rho0::Float64 = 1.32
    theta0::Float64 = 263.5
    kappa::Float64 = 0.4
    # closure
    c_k::Float64 = 0.4              # K_m = c_k l sqrt(k) f_stab
    c_eps::Float64 = 0.7            # eps = c_eps k^(3/2) / l
    c_h::Float64 = 1.0              # K_h = c_h K_m
    c_e::Float64 = 1.0              # K_k = c_e K_m
    c_b::Float64 = 0.76             # buoyancy length l_b = c_b sqrt(k)/N
    l_inf::Float64 = 50.0           # Blackadar asymptotic length [m]
    l_min::Float64 = 0.1            # lower bound of the mixing length [m]
    k_min::Float64 = 1e-5           # TKE floor [m^2/s^2]
    ri_fac::Float64 = 4.0           # f_stab = 1/(1 + ri_fac Ri); 0 switches it off
    # numerics
    scheme::Symbol = :consistent    # :v2 or :consistent
    w_impl::Float64 = 1.0           # implicitness of the vertical diffusion (1/2 CN, 1 backward Euler; :consistent only)
    sfc_implicit::Bool = true       # implicit bulk surface fluxes (:consistent only)
end

"""GABLS1 specification with the energy-consistent scheme, backward-Euler diffusion and implicit
surface fluxes (keyword arguments override; `w_impl = 0.5, sfc_implicit = false` is the v2 time stepping)."""
gabls1(; kw...) = Params(; kw...)

"""The exact set-up of the original `generic_gabls1_scm-v2.jl` (800 m, 5 m grid, TKE ∝ (1-z/250)^2)."""
gabls1_v2(; kw...) = Params(; H = 800.0, nz = 160, tke0_exp = 2, scheme = :v2, kw...)
