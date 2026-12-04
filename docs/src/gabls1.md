# GABLS1 results

Set-up (Beare et al. 2006): domain 400 m, Δz = 6.25 m, Δt = 10 s, 9 h; ``U_g = 8`` m/s,
``f = 1.39\cdot10^{-4}`` s⁻¹, ``z_0 = 0.1`` m; θ = 265 K up to 100 m and 0.01 K/m above;
``k = 0.4\,(1 - z/250\,{\rm m})^3`` m²/s² below 250 m; surface cooling 0.25 K/h.
Means over the last hour; boundary-layer depth ``h = z_{5\%}/0.95`` where the momentum flux has
fallen to 5 % of its surface value. Default closure constants and time stepping.

## Reference run

| u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] | turning [°] |
|--:|--:|--:|--:|--:|--:|--:|
| 0.262 | -0.0101 | 166 | 9.77 | 166 | 263.21 | 33.8 |

![Evolution of the profiles](assets/evolution.png)

![Fluxes, TKE budget and mixing length at 9 h](assets/fluxes.png)

![Time series](assets/timeseries.png)

After about one hour of adjustment the boundary layer is quasi-stationary at a depth of about
165 m. The surface heat flux grows with the surface inversion to −0.010 K m/s, and an inertial
oscillation produces a supergeostrophic jet of 9.8 m/s at the top of the boundary layer. Above it the
diffusivity vanishes and the wind stays geostrophic, so the jet ends abruptly at about 190 m.
The momentum and heat flux profiles are nearly linear. (In the TKE budget panel the axis is zoomed;
near the surface ``P_s ≈ ε`` reaches 2·10⁻² m²/s³.)

## Energy budget

| time stepping | ΔE [J/m²] | W [J/m²] | Q [J/m²] | C [J/m²] | residual / Q |
|:--|--:|--:|--:|--:|--:|
| w = 1/2, explicit surface fluxes | −280880 | 17249 | −298131 | 1.41 | 2.0e-11 |
| w = 1, implicit surface fluxes | −280888 | 17258 | −298147 | 1.41 | 8.9e-11 |

![Energy budget](assets/energy.png)

ΔE: change of the column energy, W: work of the geostrophic pressure gradient, Q: surface heat input,
C: energy added by the TKE floor. The column loses 2.8·10⁵ J/m² of enthalpy to the cooled surface;
the geostrophic pressure gradient does 1.7·10⁴ J/m² of work, which turbulence dissipates into heat.
The residual is round-off on a column energy of 3·10⁸ J/m².

## Implicitness

![Crank–Nicolson versus backward Euler](assets/implicitness.png)

At Δz = 1.5625 m, Crank–Nicolson with explicit surface fluxes produces ``2Δz`` oscillations of the
stress in the lowest 50 m, and the diagnosed depth jumps between 20 and 160 m. Backward Euler with
implicit surface fluxes is smooth and gives the same depth (155.6 m) as Crank–Nicolson with
Δt = 1 s. At Δz = 0.78 m explicit surface fluxes are unstable.

## Time step

| Δz [m] | Δt [s] | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] |
|--:|--:|--:|--:|--:|
| 6.25 | 1 | 0.2623 | -0.01007 | 166.1 |
| 6.25 | 10 | 0.2624 | -0.01007 | 166.2 |
| 6.25 | 60 | 0.2627 | -0.01010 | 166.5 |
| 0.3906 | 1 | 0.2295 | -0.00814 | 146.3 |
| 0.3906 | 10 | 0.2296 | -0.00814 | 146.3 |
| 0.3906 | 60 | 0.2299 | -0.00816 | 146.1 |

## Resolution and closure constants

| constants | Δz [m] | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] |
|:--|--:|--:|--:|--:|--:|--:|
| c_k = 0.4, c_ε = 0.7 | 12.5 | 0.272 | -0.0106 | 171 | 9.76 | 169 |
| | 6.25 | 0.262 | -0.0101 | 166 | 9.77 | 166 |
| | 3.125 | 0.253 | -0.0095 | 161 | 9.76 | 161 |
| | 1.5625 | 0.245 | -0.0090 | 156 | 9.75 | 155 |
| | 0.78125 | 0.237 | -0.0086 | 151 | 9.73 | 150 |
| c_k = 0.888, c_ε = 0.7 | 12.5 | 0.317 | -0.0152 | 227 | 9.59 | 221 |
| | 6.25 | 0.317 | -0.0152 | 227 | 9.61 | 224 |
| | 3.125 | 0.316 | -0.0152 | 226 | 9.62 | 224 |
| | 1.5625 | 0.315 | -0.0151 | 225 | 9.62 | 224 |
| | 0.78125 | 0.314 | -0.0151 | 225 | 9.62 | 223 |
| c_k = 0.548, c_ε = 0.164 | 12.5 | 0.321 | -0.0174 | 262 | 9.52 | 256 |
| | 6.25 | 0.320 | -0.0174 | 262 | 9.51 | 256 |
| | 3.125 | 0.319 | -0.0173 | 261 | 9.51 | 256 |
| | 1.5625 | 0.318 | -0.0173 | 260 | 9.51 | 254 |
| | 0.78125 | 0.317 | -0.0171 | 259 | 9.51 | 253 |

![Resolution](assets/resolution.png)

![Profiles for the three sets of constants](assets/constants.png)

With the default constants u* and h decrease like ``\log Δz``: per halving of the grid spacing u*
drops by about 0.009 m/s and h by about 5 m. The near-wall diffusivity is 45 % smaller than in the
Monin–Obukhov surface layer, so the solution depends on the height of the first level. With
constants satisfying ``c_k^3 = c_ε`` — ``c_k = 0.888`` for ``c_ε = 0.7``, or the k–ε values
``c_k = c_μ^{1/4}``, ``c_ε = c_μ^{3/4}`` with ``c_μ = 0.09`` — the solution converges (u* changes by
about 0.001 m/s per halving, h by less than 3 m over the whole range), but the boundary layer is
deeper (225–260 m), the heat flux 50–70 % larger and the jet weaker and higher. A grid-independent
closure therefore needs a recalibrated stability dependence with constants satisfying ``c_k^3 = c_ε``
(see [Outlook](@ref)).
