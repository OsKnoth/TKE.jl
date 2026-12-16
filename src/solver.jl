"""Thomas algorithm for `a[i] x[i-1] + b[i] x[i] + c[i] x[i+1] = d[i]`."""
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
    diffusion_step!(phi, m, D, F_bot, S, dt; sink = nothing, w = 1.0, robin = 0.0, fix1 = nothing)

One θ-weighted step (w = 1/2 Crank–Nicolson, w = 1 backward Euler) of the mass-weighted diffusion

    m_i (φᵢⁿ⁺¹ - φᵢⁿ) = dt [F_{i-1/2} - F_{i+1/2} + m_i S_i - m_i sink_i φᵢⁿ⁺¹],
    F_{i+1/2} = -D_{i+1/2} (φ_{w,i+1} - φ_{w,i}),   φ_w = w φⁿ⁺¹ + (1 - w) φⁿ,

with layer masses `m` [kg/m²], face conductances `D[f] = ρ_f K_f/Δz_f` (faces 2..nz used), the
upward mass flux `F_bot` into the first layer and zero flux at the top.
With `robin = C > 0` the surface flux is `F_bot - C φ_w[1]` (implicit bulk formula); the realized
surface flux is returned. `fix1 = value` replaces the first equation by `φ₁ = value` (Dirichlet).
"""
function diffusion_step!(phi::Vector{Float64}, m::Vector{Float64}, D::Vector{Float64},
                         F_bot::Float64, S::Vector{Float64}, dt::Float64; sink = nothing,
                         w = 1.0, robin::Float64 = 0.0, fix1 = nothing)
    phi1 = phi[1]
    nz = length(phi)
    a = zeros(nz)
    b = zeros(nz)
    c = zeros(nz)
    rhs = zeros(nz)
    for i in 1:nz
        dm = (i == 1) ? 0.0 : D[i] * dt / m[i]
        dp = (i == nz) ? 0.0 : D[i+1] * dt / m[i]
        a[i] = -w * dm
        c[i] = -w * dp
        b[i] = 1.0 + w * (dm + dp)
        sink === nothing || (b[i] += dt * sink[i])
        ex = 0.0
        i > 1 && (ex += dm * (phi[i-1] - phi[i]))
        i < nz && (ex += dp * (phi[i+1] - phi[i]))
        rhs[i] = phi[i] + (1 - w) * ex + dt * S[i]
    end
    rhs[1] += dt * F_bot / m[1]
    if robin != 0.0
        b[1] += w * dt * robin / m[1]
        rhs[1] -= (1 - w) * dt * robin * phi1 / m[1]
    end
    if fix1 !== nothing
        a[1] = 0.0; b[1] = 1.0; c[1] = 0.0; rhs[1] = fix1
    end
    solve_tridiagonal!(phi, a, b, c, rhs)
    return F_bot - robin * (w * phi[1] + (1 - w) * phi1)
end

"""Exact Coriolis rotation of the ageostrophic wind over `tau` (energy-neutral for u - Ug)."""
function coriolis!(p::Params, st::ColumnState, tau::Float64)
    cf, sf = cos(p.f * tau), sin(p.f * tau)
    @inbounds for i in eachindex(st.u)
        ua = st.u[i] - p.Ug
        va = st.v[i] - p.Vg
        st.u[i] = p.Ug + ua * cf + va * sf
        st.v[i] = p.Vg - ua * sf + va * cf
    end
    return st
end
