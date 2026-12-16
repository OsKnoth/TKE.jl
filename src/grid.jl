"""Column grids: [`Grid`](@ref) (hydrostatic layers of fixed mass) and [`ZGrid`](@ref) (fixed heights)."""
abstract type ColumnGrid end
"""Column states: [`State`](@ref) and [`ZState`](@ref)."""
abstract type ColumnState end

"""
Hydrostatic column of layers with fixed mass `m[i] = (pf[i] - pf[i+1])/g` [kg/m²].

The pressures `pf` (faces) and `pc` (centres) and the Exner function `exn = (pc/p00)^(R/c_p)` are
constant in time; the heights `zf`, `zc` and thicknesses `dz` follow from hydrostatic balance,
`dz = (R T/g) ln(pf[i]/pf[i+1])` with `T = Π θ`, and are updated with [`heights!`](@ref).
The column expands and contracts with heating and cooling: this is the mean vertical velocity
of the compressible column, which the mass coordinate makes implicit.
"""
mutable struct Grid <: ColumnGrid
    nz::Int
    m::Vector{Float64}
    pf::Vector{Float64}
    pc::Vector{Float64}
    exn::Vector{Float64}
    exn_s::Float64
    zf::Vector{Float64}
    zc::Vector{Float64}
    dz::Vector{Float64}
end

"""GABLS1 initial potential temperature: 265 K up to 100 m, 0.01 K/m above."""
theta_init(z) = z <= 100.0 ? 265.0 : 265.0 + 0.01 * (z - 100.0)

"""Layers of fixed mass whose initial interfaces are at `0:H/nz:H` for the GABLS1 θ profile."""
function Grid(p::Params)
    nz = p.nz
    dz0 = p.H / nz
    kap = p.Rd / p.cp
    dpdz(z, pr) = -p.g * pr / (p.Rd * theta_init(z) * (pr / p.p00)^kap)
    pf = zeros(nz + 1)
    pf[1] = p.p_s
    nsub = 16
    h = dz0 / nsub
    for i in 1:nz
        pr, z = pf[i], (i - 1) * dz0
        for _ in 1:nsub                       # RK4 for the hydrostatic pressure
            k1 = dpdz(z, pr)
            k2 = dpdz(z + h / 2, pr + h / 2 * k1)
            k3 = dpdz(z + h / 2, pr + h / 2 * k2)
            k4 = dpdz(z + h, pr + h * k3)
            pr += h / 6 * (k1 + 2k2 + 2k3 + k4)
            z += h
        end
        pf[i+1] = pr
    end
    m = [(pf[i] - pf[i+1]) / p.g for i in 1:nz]
    pc = [0.5 * (pf[i] + pf[i+1]) for i in 1:nz]
    exn = (pc ./ p.p00) .^ kap
    zf = collect(0.0:dz0:p.H)
    zc = [0.5 * (zf[i] + zf[i+1]) for i in 1:nz]
    return Grid(nz, m, pf, pc, exn, (p.p_s / p.p00)^kap, zf, zc, fill(dz0, nz))
end

"""Prognostic state (u, v, θ, k, ε) in the layers and the model time."""
mutable struct State <: ColumnState
    u::Vector{Float64}
    v::Vector{Float64}
    theta::Vector{Float64}
    k::Vector{Float64}
    eps::Vector{Float64}
    t::Float64
end

Base.copy(s::State) = State(copy(s.u), copy(s.v), copy(s.theta), copy(s.k), copy(s.eps), s.t)

"""Hydrostatic heights of the faces and centres from the temperature `T = Π θ`."""
function heights!(g::Grid, p::Params, st::State)
    g.zf[1] = 0.0
    for i in 1:g.nz
        a = p.Rd * g.exn[i] * st.theta[i] / p.g
        g.dz[i] = a * log(g.pf[i] / g.pf[i+1])
        g.zc[i] = g.zf[i] + a * log(g.pf[i] / g.pc[i])
        g.zf[i+1] = g.zf[i] + g.dz[i]
    end
    return g
end

"""
GABLS1 initial state: u = Ug, θ = 265 K up to 100 m and 0.01 K/m above, k = 0.4 (1 - z/250)^n
below 250 m, ε = C_μ^{3/4} k^{3/2}/l with the Blackadar length.
"""
function init_state(p::Params, g::Grid)
    u = fill(p.Ug, g.nz)
    v = fill(p.Vg, g.nz)
    theta = theta_init.(g.zc)
    k = [z <= 250.0 ? max(p.k_min, 0.4 * (1.0 - z / 250.0)^p.tke0_exp) : p.k_min for z in g.zc]
    l = [(p.kappa * z) / (1.0 + p.kappa * z / p.l_inf) for z in g.zc]
    eps = max.(p.C_mu^0.75 .* k .^ 1.5 ./ l, p.eps_min)
    st = State(u, v, theta, k, eps, 0.0)
    heights!(g, p, st)
    return st
end
