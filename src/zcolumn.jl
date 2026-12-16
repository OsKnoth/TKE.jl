# ==========================================================================================
# Compressible column on fixed heights (the vertical part of the 3D model CutKA)
# ==========================================================================================
#
# State as in the 3D finite-volume model (FV3DKA, pvar = :pi): density ρ, X = ρθ and the horizontal
# momenta ρu, ρv at the cell centres, the vertical momentum W = ρw at the faces (W = 0 at the ground and
# at the rigid lid); u, v, k, ε are stored per unit mass, the momenta are m u, m v with m = ρ Δz.
# All horizontal derivatives vanish; the large-scale pressure gradient enters through the geostrophic
# wind of the Coriolis rotation.
#
# Reversible part (implicit, off-centred midpoint rule, Newton):
#   ρ' = ρ - Δt δ(W_α)/Δz,   X' = X - Δt δ(θ_f W_α)/Δz,
#   W' = W - Δt ρ_f [c_p θ_f δΠ_α/Δz_f + g],
# W_α = α W' + (1 - α) W, ρ_f and θ_f at the midpoint, Π̄ = Δ(ρe_int)/(c_p ΔX) the secant Exner
# function of each cell and Π_α = Π̄ + (α - 1/2) Π_X ΔX (Π_X = dΠ/dX at the midpoint). The same
# θ_f W_α in the X flux and in the pressure work, and ρ_f in the gravity term and the kinetic energy
# W²/(2ρ_f), make the exchange between kinetic, internal and potential energy exact for α = 1/2.
# The off-centring α > 1/2 of both the mass flux and the pressure (both are needed: with Π̄ alone
# the stiff acoustic modes keep the amplification -1 even for α = 1) removes the energies
# (α - 1/2) Σ Δz_f ΔW²/ρ_f and (α - 1/2) Σ Δz c_p Π_X ΔX², which heat the cells. No reference state.
#
# Irreversible part (as `irreversible!` of the mass-coordinate model, at fixed ρ):
#   cell masses m = ρ Δz; momentum, θ (mass-weighted), ε and k diffuse with the conductances
#   ρ_f K/Δz_f; the pressure work of the turbulent drift is P_b = c_p (Π̃_i - Π̃_{i+1}) F with the
#   secant Exner function Π̃ of the realized X change (exact: Σ Δz Δ(ρe_int) = c_p Π̃_1 F_0 Δt - Σ P_b Δt);
#   dissipation heats at constant volume, X from the exact inverse of ρe_int(X).
#
#   ⇒ ΔE = W_geo + c_p Π_s F_0 Δt + (TKE added by the floor k_min)   to round-off,
#   E = Σ m (|u|²/2 + k) + Σ Δz_f W²/(2ρ_f) + Σ Δz ρe_int + Σ m g z.

"""
    ZGrid(p::Params; zf = range(0, p.H; length = p.nz + 1))

Column of fixed heights: faces `zf`, centres `zc`, thicknesses `dz` and the distances `dzf` between
the centres at the faces (`dzf[1] = zc[1]`, `dzf[nz+1] = zf[end] - zc[end]`). Stretched grids are given
by `zf`.
"""
struct ZGrid <: ColumnGrid
    nz::Int
    zf::Vector{Float64}
    zc::Vector{Float64}
    dz::Vector{Float64}
    dzf::Vector{Float64}
end
function ZGrid(p::Params; zf = collect(range(0.0, p.H; length = p.nz + 1)))
    zf = collect(Float64, zf)
    nz = length(zf) - 1
    zc = 0.5 .* (zf[1:end-1] .+ zf[2:end])
    dz = diff(zf)
    dzf = zeros(nz + 1)
    dzf[1] = zc[1]
    dzf[nz+1] = zf[end] - zc[end]
    for f in 2:nz
        dzf[f] = zc[f] - zc[f-1]
    end
    return ZGrid(nz, zf, zc, dz, dzf)
end

"""
Prognostic state of the z column: ρ, X = ρθ, u, v, k, ε (cells), W = ρw (faces 1 … nz+1) and the time;
`theta = X/ρ` is kept for the closure and the surface layer (X is the prognostic variable).
"""
mutable struct ZState <: ColumnState
    rho::Vector{Float64}
    X::Vector{Float64}
    W::Vector{Float64}
    u::Vector{Float64}
    v::Vector{Float64}
    theta::Vector{Float64}
    k::Vector{Float64}
    eps::Vector{Float64}
    t::Float64
end
Base.copy(s::ZState) = ZState(copy(s.rho), copy(s.X), copy(s.W), copy(s.u), copy(s.v), copy(s.theta),
                              copy(s.k), copy(s.eps), s.t)

"""Set X and θ = X/ρ of cell i."""
@inline function setX!(st::ZState, i, X)
    st.X[i] = X
    st.theta[i] = X / st.rho[i]
    return st
end

# ------------------------------------------------------------------------------------------
# Equation of state in X = ρθ
# ------------------------------------------------------------------------------------------
"""Pressure `p = p00 (R X/p00)^(c_p/c_v)`."""
pressure_X(p::Params, X) = p.p00 * (p.Rd * X / p.p00)^(p.cp / (p.cp - p.Rd))
"""Exner function `Π = (R X/p00)^(R/c_v) = ∂(ρe_int)/∂X / c_p`."""
exner_X(p::Params, X) = (p.Rd * X / p.p00)^(p.Rd / (p.cp - p.Rd))
"""`X` of the Exner function."""
X_of_exner(p::Params, Π) = p.p00 / p.Rd * Π^((p.cp - p.Rd) / p.Rd)
"""Internal energy per volume `ρe_int = c_v p/R` [J/m³]."""
ie_X(p::Params, X) = (p.cp - p.Rd) / p.Rd * pressure_X(p, X)
"""Inverse of [`ie_X`](@ref)."""
X_of_ie(p::Params, e) = p.p00 / p.Rd * (p.Rd * e / ((p.cp - p.Rd) * p.p00))^((p.cp - p.Rd) / p.cp)

"""
Secant Exner function `Π̄ = (ρe_int(Xb) - ρe_int(Xa)) / (c_p (Xb - Xa))`, so that
`c_p Π̄ ΔX = Δ(ρe_int)`. With `ρe_int = a X^γ` it is `Π(Xa) (r^γ - 1)/(γ (r - 1))`, `r = Xb/Xa`,
evaluated as `expm1(γ log1p(t))/(γ t)`, `t = (Xb - Xa)/Xa`, without cancellation (accurate to round-off
also for small changes).
"""
function exner_secant(p::Params, Xa, Xb)
    t = (Xb - Xa) / Xa
    t == 0 && return exner_X(p, Xa)
    γ = p.cp / (p.cp - p.Rd)
    return exner_X(p, Xa) * expm1(γ * log1p(t)) / (γ * t)
end

"""`dΠ/dX = (R/c_v) Π/X`."""
exner_dX(p::Params, X) = p.Rd / (p.cp - p.Rd) * exner_X(p, X) / X

"""Density of the dual cell around face `f` (2 … nz): its mass divided by `dzf[f]`."""
zface_density(g::ZGrid, rho, f) = (g.dz[f-1] * rho[f-1] + g.dz[f] * rho[f]) / (2 * g.dzf[f])

"""Exner function at the ground, hydrostatic below the first centre: `Π_s = Π_1 + g z_1/(c_p θ_1)`."""
surface_exner(p::Params, g::ZGrid, st::ZState) =
    exner_X(p, st.X[1]) + p.g * g.zc[1] / (p.cp * st.theta[1])

# ------------------------------------------------------------------------------------------
# Initial state and energy
# ------------------------------------------------------------------------------------------
"""
GABLS1 initial state on fixed heights in discrete hydrostatic balance,
`c_p θ_f (Π_i - Π_{i-1})/Δz_f = -g` with `θ_f` the mean of the neighbours and `p(0) = p_s`; at rest
the vertical dynamics keep it to round-off. u, v, k, ε as [`init_state`](@ref).
"""
function init_zstate(p::Params, g::ZGrid)
    nz = g.nz
    th = theta_init.(g.zc)
    Πs = (p.p_s / p.p00)^(p.Rd / p.cp)
    Π = zeros(nz)
    Π[1] = Πs - p.g * g.zc[1] / (p.cp * th[1])
    for i in 2:nz
        Π[i] = Π[i-1] - p.g * g.dzf[i] / (p.cp * 0.5 * (th[i-1] + th[i]))
    end
    X = [X_of_exner(p, Π[i]) for i in 1:nz]
    rho = X ./ th
    k = [z <= 250.0 ? max(p.k_min, 0.4 * (1.0 - z / 250.0)^p.tke0_exp) : p.k_min for z in g.zc]
    l = [(p.kappa * z) / (1.0 + p.kappa * z / p.l_inf) for z in g.zc]
    eps = max.(p.C_mu^0.75 .* k .^ 1.5 ./ l, p.eps_min)
    return ZState(rho, X, zeros(nz + 1), fill(p.Ug, nz), fill(p.Vg, nz), X ./ rho, k, eps, 0.0)
end

"""
    energy(p, g::ZGrid, st) -> (; KE, KEw, TKE, IE, PE, E)

Column energies per unit area [J/m²]: horizontal kinetic energy `Σ m |u|²/2`, vertical kinetic
energy `Σ Δz_f W²/(2ρ_f)`, TKE `Σ m k`, internal energy `Σ Δz c_v p/R` and potential energy
`Σ m g z`; `E` is their sum (rigid lid: no work against a top pressure).
"""
function energy(p::Params, g::ZGrid, st::ZState)
    m = st.rho .* g.dz
    KE = sum(m .* 0.5 .* (st.u .^ 2 .+ st.v .^ 2))
    KEw = sum(g.dzf[f] * st.W[f]^2 / (2 * zface_density(g, st.rho, f)) for f in 2:g.nz; init = 0.0)
    TKE = sum(m .* st.k)
    IE = sum(g.dz[i] * ie_X(p, st.X[i]) for i in 1:g.nz)
    PE = sum(m .* p.g .* g.zc)
    return (; KE, KEw, TKE, IE, PE, E = KE + KEw + TKE + IE + PE)
end

# ------------------------------------------------------------------------------------------
# Reversible vertical dynamics
# ------------------------------------------------------------------------------------------
# Unknowns y, interleaved per level: y[3i-2] = ρ_i, y[3i-1] = X_i, y[3i] = W_{i+1} (face above cell i,
# i < nz); length 3nz - 1. Bandwidth ≤ 5, so columns with indices congruent mod 11 can be perturbed
# together in the finite-difference Jacobian.

"""Residual of the off-centred midpoint step of the vertical dynamics (see the file header)."""
function dyn_residual!(r, y, p::Params, g::ZGrid, rho0, X0, W0)
    nz, dt, α = g.nz, p.dt, p.alpha_ac
    T = eltype(y)
    θm = Vector{T}(undef, nz)
    ρm = Vector{T}(undef, nz)
    Π̄ = Vector{T}(undef, nz)
    Wa = zeros(T, nz + 1)
    θf = zeros(T, nz + 1)
    for i in 1:nz
        ρm[i] = 0.5 * (rho0[i] + y[3i-2])
        θm[i] = 0.5 * (X0[i] + y[3i-1]) / ρm[i]
        Π̄[i] = exner_secant(p, X0[i], y[3i-1]) + (α - 0.5) * exner_dX(p, 0.5 * (X0[i] + y[3i-1])) * (y[3i-1] - X0[i])
    end
    for f in 2:nz
        Wa[f] = α * y[3(f-1)] + (1 - α) * W0[f]
        θf[f] = 0.5 * (θm[f-1] + θm[f])
    end
    for i in 1:nz
        r[3i-2] = y[3i-2] - rho0[i] + dt * (Wa[i+1] - Wa[i]) / g.dz[i]
        r[3i-1] = y[3i-1] - X0[i] + dt * (θf[i+1] * Wa[i+1] - θf[i] * Wa[i]) / g.dz[i]
    end
    for f in 2:nz
        ρf = zface_density(g, ρm, f)
        r[3(f-1)] = y[3(f-1)] - W0[f] + dt * ρf * (p.cp * θf[f] * (Π̄[f] - Π̄[f-1]) / g.dzf[f] + p.g)
    end
    return r
end

"""Finite-difference Jacobian of [`dyn_residual!`](@ref) (11 colours of the banded structure)."""
function dyn_jacobian(y, p::Params, g::ZGrid, rho0, X0, W0)
    n = length(y)
    J = zeros(n, n)
    r0 = dyn_residual!(zeros(n), y, p, g, rho0, X0, W0)
    r1 = similar(r0)
    yp = copy(y)
    h = zeros(n)
    for c in 1:11
        cols = c:11:n
        isempty(cols) && continue
        copyto!(yp, y)
        for j in cols
            h[j] = 1e-7 * max(abs(y[j]), 1.0)
            yp[j] += h[j]
        end
        dyn_residual!(r1, yp, p, g, rho0, X0, W0)
        for j in cols
            for i in max(1, j - 5):min(n, j + 5)
                J[i, j] = (r1[i] - r0[i]) / h[j]
            end
        end
    end
    return J
end

"""
    dynamics!(p, g::ZGrid, st) -> (; Qnum, iters, wmax)

One step of the reversible vertical dynamics: simplified Newton iteration (Jacobian at the old state)
for ρ, X, W; the damped kinetic energy `Qnum` [J/m²] heats the cells; u, v, k, ε are transported
with the realized mass flux `W_α` (centred, conservative: Σ m k unchanged).
"""
function dynamics!(p::Params, g::ZGrid, st::ZState)
    nz, dt, α = g.nz, p.dt, p.alpha_ac
    rho0 = copy(st.rho)
    X0 = copy(st.X)
    W0 = copy(st.W)
    n = 3nz - 1
    y = zeros(n)
    for i in 1:nz
        y[3i-2] = rho0[i]
        y[3i-1] = X0[i]
        i < nz && (y[3i] = W0[i+1])
    end
    F = lu!(dyn_jacobian(y, p, g, rho0, X0, W0))
    r = zeros(n)
    iters = 0
    for it in 1:50
        iters = it
        dyn_residual!(r, y, p, g, rho0, X0, W0)
        δ = F \ r
        y .-= δ
        err = 0.0
        for j in 1:n
            s = j % 3 == 0 ? max(maximum(abs, view(y, 1:3:n)), 1.0) : abs(y[j])   # W relative to ρ (1 m/s)
            err = max(err, abs(δ[j]) / s)
        end
        err < p.newton_tol && break
    end
    rho1 = [y[3i-2] for i in 1:nz]
    X1 = [y[3i-1] for i in 1:nz]
    W1 = zeros(nz + 1)
    for f in 2:nz
        W1[f] = y[3(f-1)]
    end
    # off-centring: the damped kinetic energy of w heats the neighbouring cells, the energy of the
    # off-centred pressure the cell itself
    ρm = 0.5 .* (rho0 .+ rho1)
    e = [ie_X(p, X1[i]) for i in 1:nz]
    Qnum = 0.0
    for i in 1:nz
        ΔX = X1[i] - X0[i]
        q = (α - 0.5) * p.cp * exner_dX(p, 0.5 * (X0[i] + X1[i])) * ΔX^2
        Qnum += q * g.dz[i]
        e[i] += q
    end
    for f in 2:nz
        q = (α - 0.5) * g.dzf[f] * (W1[f] - W0[f])^2 / zface_density(g, ρm, f)
        Qnum += q
        e[f-1] += 0.5 * q / g.dz[f-1]
        e[f] += 0.5 * q / g.dz[f]
    end
    X1 = [X_of_ie(p, e[i]) for i in 1:nz]
    # transport with the mass flux W_α: u, v kinetic-energy conserving, k and ε conservative
    Wa = α .* W1 .+ (1 - α) .* W0
    m0 = rho0 .* g.dz
    m1 = rho1 .* g.dz
    transport_ke!(st.u, m0, m1, Wa, dt)
    transport_ke!(st.v, m0, m1, Wa, dt)
    for φ in (st.k, st.eps)
        flux = zeros(nz + 1)
        for f in 2:nz
            flux[f] = Wa[f] * 0.5 * (φ[f-1] + φ[f])
        end
        for i in 1:nz
            φ[i] = (m0[i] * φ[i] - dt * (flux[i+1] - flux[i])) / m1[i]
        end
    end
    st.rho .= rho1
    for i in 1:nz
        setX!(st, i, X1[i])
    end
    st.W .= W1
    wmax = maximum(abs(W1[f]) / zface_density(g, rho1, f) for f in 2:nz; init = 0.0)
    return (; Qnum, iters, wmax)
end

"""
    transport_ke!(u, m0, m1, F, dt)

Transport of the velocity `u` with the mass flux `F` (faces, `F[1] = F[nz+1] = 0`) while the cell
masses change from `m0` to `m1 = m0 - dt δF`:

    m1 u1 - m0 u0 = -dt δ(F ψ_f),   ψ_f = (ψ_i + ψ_{i+1})/2,   ψ = (√m0 u0 + √m1 u1)/(√m0 + √m1).

With this average `m1 u1²/2 - m0 u0²/2 = ψ (m1 u1 - m0 u0) - ψ² (m1 - m0)/2` holds exactly, so the
centred flux conserves the momentum Σ m u and the kinetic energy Σ m u²/2 (linear tridiagonal system
in u1).
"""
function transport_ke!(u, m0, m1, F, dt)
    nz = length(u)
    β = zeros(nz)
    c0 = zeros(nz)
    for i in 1:nz
        a, b = sqrt(m0[i]), sqrt(m1[i])
        β[i] = b / (a + b)
        c0[i] = a * u[i] / (a + b)
    end
    lo = zeros(nz)
    di = zeros(nz)
    up = zeros(nz)
    rhs = zeros(nz)
    for i in 1:nz
        h = 0.5 * dt
        di[i] = m1[i] + h * (F[i+1] - F[i]) * β[i]
        rhs[i] = m0[i] * u[i] - h * (F[i+1] - F[i]) * c0[i]
        if i < nz
            up[i] = h * F[i+1] * β[i+1]
            rhs[i] -= h * F[i+1] * c0[i+1]
        end
        if i > 1
            lo[i] = -h * F[i] * β[i-1]
            rhs[i] += h * F[i] * c0[i-1]
        end
    end
    return solve_tridiagonal!(u, lo, di, up, rhs)
end

# ------------------------------------------------------------------------------------------
# Irreversible column physics at fixed density
# ------------------------------------------------------------------------------------------
"""Face conductances `ρ_f K_f/Δz_f` [kg/(m² s)] of the z column."""
function conductance(p::Params, g::ZGrid, st::ColumnState, K)
    D = zeros(g.nz + 1)
    for f in 2:g.nz
        D[f] = zface_density(g, st.rho, f) * K[f] / g.dzf[f]
    end
    return D
end

"""
    irreversible!(p, g::ZGrid, st) -> diagnostics

The irreversible column physics of the mass-coordinate model at fixed ρ (cell masses `m = ρ Δz`),
with the energy exchanges of the compressible column at constant volume: the pressure work of the
turbulent drift `P_b = c_p (Π̃_i - Π̃_{i+1}) F` with the secant Exner function of the realized
change of X, `c_p (Π_s - Π̃_1) F_0` in the first cell, and the dissipative heating at constant volume
from the exact inverse of `ρe_int(X)`.
"""
function irreversible!(p::Params, g::ZGrid, st::ZState)
    nz, dt, w = g.nz, p.dt, p.w_impl
    m = st.rho .* g.dz
    theta_s = p.theta_sfc0 + p.cooling * st.t
    Πs = surface_exner(p, g, st)
    rho_s = p.p00 * Πs^(p.cp / p.Rd) / (p.Rd * Πs * st.theta[1])
    ustar, _, tau_x, tau_y, wth0, zeta = surface_fluxes(p, g, st, theta_s)
    Fu, Fv, Fth = rho_s * tau_x, rho_s * tau_y, rho_s * wth0
    Ru = Rv = Rh = 0.0
    if p.sfc_implicit == :jacobian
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

    # momentum; the lost kinetic energy is the shear production
    Dm = conductance(p, g, st, c.Km)
    u_old = copy(st.u)
    v_old = copy(st.v)
    Fu = diffusion_step!(st.u, m, Dm, Fu, zero_src, dt; w, robin = Ru)
    Fv = diffusion_step!(st.v, m, Dm, Fv, zero_src, dt; w, robin = Rv)
    if p.sfc_implicit == :jacobian
        sj = surface_jacobian(p, g, st.u[1], st.v[1], st.theta[1], theta_s)
        Rh = -rho_s * sj.Jth
        Fth = rho_s * sj.wth0 + Rh * st.theta[1]
    end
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

    # θ: mass-weighted mixing at constant volume, counter-gradient flux, pressure work of the drift
    Dh = conductance(p, g, st, c.Kh)
    Fcg = zeros(nz + 1)
    Scg = zeros(nz)
    if p.c_S != 0
        for f in 2:nz
            thf = 0.5 * (st.theta[f-1] + st.theta[f])
            kf = 0.5 * (st.k[f-1] + st.k[f])
            Fcg[f] = zface_density(g, st.rho, f) * c.Kh[f] * gamma_cg(p, thf, kf)
            Scg[f-1] -= Fcg[f] / m[f-1]
            Scg[f] += Fcg[f] / m[f]
        end
    end
    th_old = copy(st.theta)
    X_old = copy(st.X)
    Fth = diffusion_step!(st.theta, m, Dh, Fth, Scg, dt; w, robin = Rh)
    thm = w .* st.theta .+ (1 - w) .* th_old
    for i in 1:nz
        setX!(st, i, st.rho[i] * st.theta[i])
    end
    Πt = [exner_secant(p, X_old[i], st.X[i]) for i in 1:nz]
    Pb = zeros(nz)
    Fface = zeros(nz + 1)
    Fface[1] = Fth
    for f in 2:nz
        Fface[f] = -Dh[f] * (thm[f] - thm[f-1]) + Fcg[f]
        P = p.cp * (Πt[f-1] - Πt[f]) * Fface[f]
        Pb[f-1] += 0.5 * P
        Pb[f] += 0.5 * P
    end
    Pb[1] += p.cp * (Πs - Πt[1]) * Fth
    Pb ./= m

    # dissipation rate and TKE (as in the mass-coordinate model)
    Dk = conductance(p, g, st, c.Kk)
    if p.closure == :keps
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
        sink[1] = eps_layer(p, g, ustar, zeta) / k_old[1]
        diffusion_step!(st.k, m, Dk, 0.0, Ps .+ Pb, dt; sink, w)
        eps = sink .* st.k
    else
        sink = [p.c_eps * sqrt(max(st.k[i], p.k_min)) / c.lm[i] for i in 1:nz]
        diffusion_step!(st.k, m, Dk, 0.0, Ps .+ Pb, dt; sink, w)
        eps = sink .* st.k
        st.eps .= eps
    end

    # dissipative heating at constant volume (exact in ρe_int)
    for i in 1:nz
        setX!(st, i, X_of_ie(p, ie_X(p, st.X[i]) + st.rho[i] * eps[i] * dt))
    end

    clip = 0.0
    for i in 1:nz
        kn = max(st.k[i], p.k_min)
        clip += m[i] * (kn - st.k[i])
        st.k[i] = kn
    end
    tau0 = hypot(Fu, Fv) / rho_s
    p.sfc_implicit == :explicit || (ustar = sqrt(tau0))
    return (; ustar, wth0 = Fth / rho_s, F0 = Fth, tau0, Fface, c, Ps, Pb, eps, clip, Πs, rho_s)
end

"""
    zstep!(p, g::ZGrid, st) -> diagnostics

`R(Δt/2) ∘ I(Δt) ∘ D(Δt) ∘ R(Δt/2)`: exact Coriolis rotation of the ageostrophic wind `R`, the
reversible vertical dynamics `D` and the irreversible column physics `I`. `W` is the work of the
geostrophic pressure gradient, `Q = c_p Π_s F_0 Δt` the surface heat input.
"""
function zstep!(p::Params, g::ZGrid, st::ZState)
    m = st.rho .* g.dz
    ke(m) = sum(m .* 0.5 .* (st.u .^ 2 .+ st.v .^ 2))
    ke0 = ke(m)
    coriolis!(p, st, 0.5 * p.dt)
    W = ke(m) - ke0
    dd = dynamics!(p, g, st)
    d = irreversible!(p, g, st)
    m = st.rho .* g.dz
    ke1 = ke(m)
    coriolis!(p, st, 0.5 * p.dt)
    W += ke(m) - ke1
    st.t += p.dt
    return (; d..., dd..., W, Q = p.cp * d.Πs * d.F0 * p.dt)
end

"""
    run_zscm(p = gabls1(); zf = nothing, verbose = true) -> NamedTuple

Integrates the z column to `p.t_end` (output as [`run_scm`](@ref)). The energy residual
`res = E(t) - E(0) - ΣW - ΣQ - Σclip` measures the discrete conservation error; `wmax` is the largest
|w| of the step, `iters` the Newton iterations.
"""
function run_zscm(p::Params = gabls1(); zf = nothing, verbose::Bool = true)
    g = zf === nothing ? ZGrid(p) : ZGrid(p; zf)
    st = init_zstate(p, g)
    nsteps = round(Int, p.t_end / p.dt)
    ndiag = round(Int, p.dt_diag / p.dt)
    nhour = round(Int, 3600.0 / p.dt)
    e0 = energy(p, g, st)
    W = Q = clip = Qnum = 0.0
    ts = NamedTuple[]
    hourly = Dict{Int,ZState}(0 => copy(st))
    d = nothing
    verbose && @printf("TKE.jl z column  %s  H = %g m  dz = %g m  dt = %g s  α = %g\n", p.closure,
                       g.zf[end], g.dz[1], p.dt, p.alpha_ac)
    for n in 1:nsteps
        d = zstep!(p, g, st)
        W += d.W
        Q += d.Q
        clip += d.clip
        Qnum += d.Qnum
        if n % ndiag == 0 || n == 1
            e = energy(p, g, st)
            tau = stress(p, g, st, d.c.Km, d.tau0)
            spd = hypot.(st.u, st.v)
            jmax = argmax(spd)
            push!(ts, (time_h = st.t / 3600, ustar = d.ustar, wth0 = d.wth0, h = bl_depth(g, tau),
                       theta_s = p.theta_sfc0 + p.cooling * st.t, theta1 = st.theta[1],
                       llj = spd[jmax], z_llj = g.zc[jmax],
                       turning = atand(st.v[1], st.u[1]) - atand(p.Vg, p.Ug),
                       KE = e.KE, KEw = e.KEw, TKE = e.TKE, IE = e.IE, PE = e.PE, E = e.E,
                       p_s = p.p00 * d.Πs^(p.cp / p.Rd), wmax = d.wmax, iters = d.iters,
                       W = W, Q = Q, clip = clip, Qnum = Qnum, res = e.E - e0.E - W - Q - clip))
        end
        if n % nhour == 0
            hr = n ÷ nhour
            hourly[hr] = copy(st)
            if verbose
                r = ts[end]
                @printf("hour %2d  u* = %.4f  <w'θ'>0 = %+.5f  h = %6.1f  jet %5.2f m/s at %5.1f m  |w| %.1e  res/|Q| = %.1e\n",
                        hr, r.ustar, r.wth0, r.h, r.llj, r.z_llj, r.wmax, r.res / max(abs(r.Q), 1e-30))
            end
        end
    end
    tau = stress(p, g, st, d.c.Km, d.tau0)
    wth = [d.Fface[f] / zface_density(g, st.rho, f) for f in 2:g.nz]
    flux = (; tau, wth = [d.wth0; wth; 0.0], Km = d.c.Km, Kh = d.c.Kh, Ri = d.c.Ri,
            lm = d.c.lm, Ps = d.Ps, Pb = d.Pb, eps = d.eps)
    return (; p, g, state = st, ts, hourly, zhour = Dict(h => copy(g.zc) for h in keys(hourly)), flux)
end
