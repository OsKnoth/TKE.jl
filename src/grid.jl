"""Uniform staggered column: scalars at cell centres `zc[1:nz]`, fluxes and diffusivities at faces `zf[1:nz+1]`."""
struct Grid
    nz::Int
    dz::Float64
    zc::Vector{Float64}
    zf::Vector{Float64}
end

function Grid(p::Params)
    dz = p.H / p.nz
    zf = collect(0.0:dz:p.H)
    zc = [0.5 * (zf[i] + zf[i+1]) for i in 1:p.nz]
    return Grid(p.nz, dz, zc, zf)
end

"""Prognostic state (u, v, θ, k) at cell centres and the model time."""
mutable struct State
    u::Vector{Float64}
    v::Vector{Float64}
    theta::Vector{Float64}
    k::Vector{Float64}
    t::Float64
end

Base.copy(s::State) = State(copy(s.u), copy(s.v), copy(s.theta), copy(s.k), s.t)

"""GABLS1 initial state: u = Ug, θ = 265 K up to 100 m and 0.01 K/m above, k = 0.4 (1 - z/250)^n below 250 m."""
function init_state(p::Params, g::Grid)
    u = fill(p.Ug, g.nz)
    v = fill(p.Vg, g.nz)
    theta = [z <= 100.0 ? 265.0 : 265.0 + 0.01 * (z - 100.0) for z in g.zc]
    k = [z <= 250.0 ? max(p.k_min, 0.4 * (1.0 - z / 250.0)^p.tke0_exp) : p.k_min for z in g.zc]
    return State(u, v, theta, k, 0.0)
end
