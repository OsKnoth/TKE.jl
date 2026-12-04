"""Thomas algorithm for `a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = d[i]` (as in v2)."""
function solve_tridiagonal!(x::Vector{Float64}, a::Vector{Float64}, b::Vector{Float64},
                            c::Vector{Float64}, d::Vector{Float64})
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
    return x
end

"""
    cn_diffusion!(phi, K, F_bot, S, dt, dz; sink = nothing, w = 0.5, robin = 0.0)

One θ-weighted step (w = 1/2 Crank–Nicolson, w = 1 backward Euler) of
`∂φ/∂t = ∂z(K ∂z φ) + S - sink φ` with the upward flux `F_bot = <w'φ'>_0` entering the first cell
and zero flux at the top. The optional linear `sink` is treated fully implicitly. With frozen `K`
the step is exactly `φⁿ⁺¹ - φⁿ = dt [D(φ_w) + S - sink φⁿ⁺¹] + dt F_bot/dz e₁`,
`φ_w = w φⁿ⁺¹ + (1 - w) φⁿ`. With `robin = C > 0` the surface flux is `F_bot - C φ_w[1]`
(implicit bulk formula, e.g. `τ = -C_m u`, `<w'θ'> = C_h θ_s - C_h θ`); the realized flux is returned.
"""
function cn_diffusion!(phi::Vector{Float64}, K::Vector{Float64}, F_bot::Float64,
                       S::Vector{Float64}, dt::Float64, dz::Float64; sink = nothing, w = 0.5,
                       robin::Float64 = 0.0)
    phi1 = phi[1]
    nz = length(phi)
    alpha = w * dt / (dz^2)
    alpha_e = (1 - w) * dt / (dz^2)
    a = zeros(nz)
    b = zeros(nz)
    c = zeros(nz)
    rhs = zeros(nz)
    for i in 1:nz
        km = (i == 1) ? 0.0 : K[i]
        kp = (i == nz) ? 0.0 : K[i+1]
        a[i] = -alpha * km
        c[i] = -alpha * kp
        b[i] = 1.0 + alpha * (km + kp)
        sink === nothing || (b[i] += dt * sink[i])
        diff_exp = 0.0
        if i > 1
            diff_exp += km * (phi[i-1] - phi[i])
        end
        if i < nz
            diff_exp += kp * (phi[i+1] - phi[i])
        end
        rhs[i] = phi[i] + alpha_e * diff_exp + dt * S[i]
    end
    rhs[1] += (dt / dz) * F_bot
    if robin != 0.0
        b[1] += w * (dt / dz) * robin
        rhs[1] -= (1 - w) * (dt / dz) * robin * phi1
    end
    solve_tridiagonal!(phi, a, b, c, rhs)
    return F_bot - robin * (w * phi[1] + (1 - w) * phi1)
end

"""Exact Coriolis rotation of the ageostrophic wind over `tau` (energy-neutral for u - Ug)."""
function coriolis!(p::Params, st::State, tau::Float64)
    cf, sf = cos(p.f * tau), sin(p.f * tau)
    @inbounds for i in eachindex(st.u)
        ua = st.u[i] - p.Ug
        va = st.v[i] - p.Vg
        st.u[i] = p.Ug + ua * cf + va * sf
        st.v[i] = p.Vg - ua * sf + va * cf
    end
    return st
end
