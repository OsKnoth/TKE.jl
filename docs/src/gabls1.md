# GABLS1 results

All runs: GABLS1 forcing, 9 h, Δt = 10 s unless stated. Last-hour means as in Beare et al. (2006).
`h` is the height where the momentum flux falls to 5 % of its surface value, divided by 0.95.
Figures and CSV files: `docs/src/assets`, produced by `examples/gabls1.jl`.

As an orientation, the GABLS1 note quotes for the LES u* ≈ 0.26–0.28 m/s,
⟨w′θ′⟩₀ ≈ −0.010 to −0.012 K m/s, h ≈ 160–190 m and a jet of ≈ 9.5 m/s at 150–180 m.
These numbers still have to be checked against the LES data (see [Proposals](@ref)).

## Original script and energy-consistent scheme

| run | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] | turning [°] | energy residual / heat input |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| original v2 (800 m, 5 m, CN, explicit surface) | 0.259 | -0.0099 | 165 | 9.76 | 162 | 263.19 | 33.3 | 2.8e-03 |
| v2 scheme, GABLS1 set-up (400 m, 6.25 m) | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.22 | 33.6 | 2.7e-03 |
| consistent, CN, explicit surface | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.21 | 33.6 | -2.0e-11 |
| consistent, BE, implicit surface (default) | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.21 | 33.8 | -8.9e-11 |

![Profiles at 9 h](assets/profiles_schemes.png)

![Time series](assets/timeseries_schemes.png)

At Δz = 6.25 m the four variants give practically the same flow: the energy error of the original
scheme is real but small for this case. The jet peaks at ≈9.8 m/s near the top of the boundary
layer; above it the wind stays geostrophic because K vanishes there, so the jet ends abruptly at
≈190 m (the LES show a smoother transition).

Evolution of the default run:

![Evolution](assets/evolution_default.png)

## Energy budget

![Energy budget](assets/energy_budget.png)

Left: residual ``E(t) - E(0) - W_{\rm geo} - Q_{\rm sfc} - {\rm clip}``. The original scheme
accumulates ≈800 J/m² (mostly the double-counted ``-P_b``), the consistent scheme stays at
1e-5 J/m² (round-off on a total of 3·10⁸ J/m²). Right: the budget of the default run — the column
loses enthalpy to the cooled surface; the geostrophic pressure gradient does ≈1.7·10⁴ J/m² of work,
which turbulence dissipates into heat.

## Crank–Nicolson ringing

![Ringing](assets/ringing.png)

Δz = 1.5625 m, Δt = 10 s. With Crank–Nicolson and the explicit surface flux (blue) the stress has
2Δz oscillations in the lowest 50 m and the diagnosed depth jumps. Backward Euler with implicit
surface fluxes (orange) is smooth; Crank–Nicolson with Δt = 1 s gives the same h (155.6 m).

## Resolution and closure constants

| constants | Δz [m] | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] |
|:--|--:|--:|--:|--:|--:|--:|--:|
| c_k = 0.4, c_ε = 0.7 (v2) | 12.500 | 0.272 | -0.0106 | 171 | 9.76 | 169 | 263.31 |
| c_k = 0.4, c_ε = 0.7 (v2) | 6.250 | 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.21 |
| c_k = 0.4, c_ε = 0.7 (v2) | 3.125 | 0.253 | -0.0095 | 161 | 9.76 | 161 | 263.13 |
| c_k = 0.4, c_ε = 0.7 (v2) | 1.562 | 0.245 | -0.0090 | 156 | 9.75 | 155 | 263.06 |
| c_k = 0.4, c_ε = 0.7 (v2) | 0.781 | 0.237 | -0.0086 | 151 | 9.73 | 150 | 262.99 |
| c_k = 0.888, c_ε = 0.7 (c_k³ = c_ε) | 12.500 | 0.317 | -0.0152 | 227 | 9.59 | 221 | 263.40 |
| c_k = 0.888, c_ε = 0.7 (c_k³ = c_ε) | 6.250 | 0.317 | -0.0152 | 227 | 9.61 | 224 | 263.30 |
| c_k = 0.888, c_ε = 0.7 (c_k³ = c_ε) | 3.125 | 0.316 | -0.0152 | 226 | 9.62 | 224 | 263.21 |
| c_k = 0.888, c_ε = 0.7 (c_k³ = c_ε) | 1.562 | 0.315 | -0.0151 | 225 | 9.62 | 224 | 263.12 |
| c_k = 0.888, c_ε = 0.7 (c_k³ = c_ε) | 0.781 | 0.314 | -0.0151 | 225 | 9.62 | 223 | 263.03 |
| c_k = 0.548, c_ε = 0.164 (k–ε, c_μ = 0.09) | 12.500 | 0.321 | -0.0174 | 262 | 9.52 | 256 | 263.48 |
| c_k = 0.548, c_ε = 0.164 (k–ε, c_μ = 0.09) | 6.250 | 0.320 | -0.0174 | 262 | 9.51 | 256 | 263.36 |
| c_k = 0.548, c_ε = 0.164 (k–ε, c_μ = 0.09) | 3.125 | 0.319 | -0.0173 | 261 | 9.51 | 256 | 263.25 |
| c_k = 0.548, c_ε = 0.164 (k–ε, c_μ = 0.09) | 1.562 | 0.318 | -0.0173 | 260 | 9.51 | 254 | 263.15 |
| c_k = 0.548, c_ε = 0.164 (k–ε, c_μ = 0.09) | 0.781 | 0.317 | -0.0171 | 259 | 9.51 | 253 | 263.05 |

![Resolution](assets/resolution.png)

With the original constants, u* and h decrease like ``\log Δz`` and do not converge: the
near-wall K is 45 % too small compared with the surface layer the model is coupled to, so the
result depends on the height of the first level. With constants satisfying ``c_k^3 = c_ε`` the
column converges (u* changes by about 0.001 m/s per halving of Δz, h by at most 3 m between 12.5 m and 0.78 m), but the
boundary layer is 225–260 m deep, the heat flux 50–70 % larger and the jet weaker and higher. The
stability dependence of the closure has to be recalibrated with consistent constants
(see [Proposals](@ref)). (θ(z₁) varies with Δz mainly because z₁ = Δz/2 moves.)

![Profiles for different resolutions](assets/resolution_profiles.png)

![Profiles for different constants](assets/constants_profiles.png)

## Time step

Default run at Δz = 6.25 m: Δt = 60 s instead of 10 s changes u* by 0.0003 m/s and h by 0.3 m; at
Δz = 0.39 m Δt = 60 s is still stable (u* 0.2299 vs 0.2296 m/s).
