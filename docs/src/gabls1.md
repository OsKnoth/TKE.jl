# GABLS1 results

Set-up (Beare et al. 2006): initial domain 400 m, 64 layers of fixed mass (initially 6.25 m),
Δt = 10 s, 9 h; ``U_g = 8`` m/s, ``f = 1.39\cdot10^{-4}`` s⁻¹, ``z_0 = 0.1`` m, ``p_s = 1000`` hPa;
θ = 265 K up to 100 m and 0.01 K/m above; ``k = 0.4\,(1 - z/250\,{\rm m})^3`` m²/s² below 250 m;
surface cooling 0.25 K/h. Means over the last hour; boundary-layer depth ``h = z_{5\%}/0.95`` where
the momentum flux has fallen to 5 % of its surface value. Backward Euler; surface fluxes linearized with their full Jacobian.

## Reference runs

| closure | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] | θ(z₁) [K] | turning [°] |
|:--|--:|--:|--:|--:|--:|--:|--:|
| k–ε | 0.303 | -0.0142 | 220 | 9.63 | 218 | 263.29 | 32.4  |
| mixing length | 0.262 | -0.0100 | 167 | 9.76 | 165 | 263.21 | 33.9  |

![Evolution of the profiles](assets/evolution.png)

![Fluxes, TKE budget and length scale at 9 h](assets/fluxes.png)

![Time series](assets/timeseries.png)

With k–ε the boundary layer reaches about 210 m after two hours and deepens slowly to 220 m. The heat
flux grows with the surface inversion to −0.014 K m/s, and the inertial oscillation produces a
supergeostrophic jet of 9.6 m/s at the top of the boundary layer. The momentum and heat fluxes decrease
almost linearly with height. TKE is slightly smaller in the first layer than in the second, because its
sink is the layer mean of the Monin–Obukhov dissipation. The mixing-length closure gives a shallower
boundary layer (167 m), a smaller heat flux and a stronger jet.

## Energy budget

| run | ΔE | ΔIE | Δ(PE + p_top z_top) | W | Q | C | residual / Q |
|:--|--:|--:|--:|--:|--:|--:|--:|
| k–ε, w = 1/2, expl. | -407807 | -290428 | -116275 | 22831 | -430638 | 0.91 | 2.6e-12  |
| k–ε, w = 1, impl. | -405626 | -288881 | -115656 | 22723 | -428350 | 0.91 | 1.1e-12  |
| mixing length, w = 1, impl. | -279876 | -199373 | -79821 | 17145 | -297023 | 1.35 | -1.5e-11  |

![Energy budget](assets/energy.png)

Energies in J/m². ΔE: change of the column energy; ΔIE and Δ(PE + p_top z_top): its internal and
potential parts; W: work of the geostrophic pressure gradient; Q: surface heat input; C: energy added
by the TKE floor. The k–ε column loses 4.3·10⁵ J/m² of enthalpy to the cooled surface, in the ratio
``c_v : R`` between internal and potential energy; it contracts and its top sinks by 1.2 m. The
residual is round-off on a column energy of 4·10⁸ J/m².

## Implicitness and time step

![Crank–Nicolson versus backward Euler](assets/implicitness.png)

Mixing-length closure at Δz = 1.5625 m: Crank–Nicolson with explicit surface fluxes produces ``2Δz``
oscillations of the stress, and the diagnosed depth jumps between 20 and 160 m; backward Euler with
implicit surface fluxes is smooth. At Δz = 0.78 m explicit surface fluxes are unstable with both
closures.

### Surface fluxes in the Jacobian

The Monin–Obukhov fluxes depend nonlinearly on ``\mathbf u_1`` and ``θ_1``, also through the stability.
The realized flux is the linearization ``F_0(φ^n) + (\partial F_0/\partial φ_1)(φ_{w,1} - φ_1^n)``
with the derivative of the converged MOST iteration — a Robin condition in the tridiagonal system
(momentum first, then heat at the new wind). In stable conditions
``\partial F_θ/\partial θ_1 > -ρ_s C_h``: a larger temperature difference increases the stability.
Bulk formulas with ``C_m``, ``C_h`` frozen at the old level miss this:

![Jacobian versus frozen exchange coefficients](assets/surface.png)

k–ε at Δz = 0.78 m, Δt = 10 s: with frozen coefficients the surface heat flux oscillates from step to
step between −0.006 and −0.028 K m/s and the TKE of the first layer doubles; with the Jacobian it is
smooth. At Δz ≥ 1.56 m both give the same results.

| closure | Δz [m] | Δt [s] | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] |
|:--|--:|--:|--:|--:|--:|
| k–ε | 6.25 | 1 | 0.3037 | -0.01422 | 220.8  |
| k–ε | 6.25 | 10 | 0.3031 | -0.01418 | 220.3  |
| k–ε | 6.25 | 30 | 0.3015 | -0.01406 | 217.6  |
| k–ε | 6.25 | 60 | 0.2979 | -0.01357 | 202.8  |
| k–ε | 1.562 | 1 | 0.3077 | -0.01456 | 222.9  |
| k–ε | 1.562 | 10 | 0.3070 | -0.01450 | 222.0  |
| k–ε | 1.562 | 30 | 0.2856 | -0.01155 | 166.4  |
| k–ε | 1.562 | 60 | 0.2724 | -0.00901 | 113.2  |
| k–ε | 0.7812 | 1 | 0.3089 | -0.01466 | 223.7  |
| k–ε | 0.7812 | 10 | 0.2934 | -0.01300 | 184.0  |
| k–ε | 0.7812 | 30 | 0.2485 | -0.00853 | 92.9  |
| k–ε | 0.7812 | 60 | 0.2114 | -0.00700 | 91.8  |
| mixing length | 6.25 | 1 | 0.2618 | -0.01002 | 166.6  |
| mixing length | 6.25 | 10 | 0.2619 | -0.01002 | 166.6  |
| mixing length | 6.25 | 30 | 0.2620 | -0.01003 | 166.7  |
| mixing length | 6.25 | 60 | 0.2623 | -0.01004 | 166.9  |
| mixing length | 1.562 | 1 | 0.2444 | -0.00899 | 156.0  |
| mixing length | 1.562 | 10 | 0.2445 | -0.00900 | 156.1  |
| mixing length | 1.562 | 30 | 0.2447 | -0.00900 | 156.1  |
| mixing length | 1.562 | 60 | 0.2450 | -0.00901 | 156.3  |
| mixing length | 0.7812 | 1 | 0.2363 | -0.00852 | 151.1  |
| mixing length | 0.7812 | 10 | 0.2363 | -0.00852 | 151.1  |
| mixing length | 0.7812 | 30 | 0.2365 | -0.00853 | 151.2  |
| mixing length | 0.7812 | 60 | 0.2369 | -0.00854 | 151.4  |

The mixing-length closure is insensitive to the time step up to 60 s. k–ε needs Δt ≲ 10 s at
Δz ≥ 1.56 m and Δt ≲ 2.5 s at 0.78 m; larger steps make the boundary layer too shallow, because the
turbulence time scale ``k/ε`` near the ground is a few seconds and the ε–k block is linearized with
``k^n/ε^n``.

## Resolution and closures

| closure | Δz [m] | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] | jet [m/s] | z_jet [m] |
|:--|--:|--:|--:|--:|--:|--:|
| k–ε | 12.5 | 0.299 | -0.0138 | 219 | 9.65 | 218  |
|  | 6.25 | 0.303 | -0.0142 | 220 | 9.63 | 218  |
|  | 3.125 | 0.306 | -0.0144 | 221 | 9.63 | 219  |
|  | 1.562 | 0.307 | -0.0145 | 222 | 9.63 | 220  |
|  | 0.7812 | 0.309 | -0.0146 | 224 | 9.63 | 221  |
| mixing length, c_k = 0.4 | 12.5 | 0.271 | -0.0106 | 172 | 9.75 | 168  |
|  | 6.25 | 0.262 | -0.0100 | 167 | 9.76 | 165  |
|  | 3.125 | 0.253 | -0.0095 | 161 | 9.76 | 160  |
|  | 1.562 | 0.244 | -0.0090 | 156 | 9.74 | 155  |
|  | 0.7812 | 0.236 | -0.0085 | 151 | 9.73 | 150  |
| mixing length, c_k = 0.888 | 12.5 | 0.316 | -0.0151 | 228 | 9.59 | 228  |
|  | 6.25 | 0.316 | -0.0151 | 227 | 9.61 | 227  |
|  | 3.125 | 0.315 | -0.0151 | 227 | 9.61 | 225  |
|  | 1.562 | 0.314 | -0.0150 | 226 | 9.61 | 224  |
|  | 0.7812 | 0.313 | -0.0150 | 225 | 9.62 | 223  |

![Resolution](assets/resolution.png)

![Profiles for the three closures](assets/constants.png)

Δt = 10 s, at Δz = 0.78 m 2.5 s. k–ε is log-law consistent by construction and grid independent from
12.5 m to 0.78 m (u* 0.299–0.309 m/s, h 219–224 m). The mixing-length closure
with the default constants violates ``c_k^3 = c_ε``, and u* and h decrease like ``\log Δz``; with
``c_k = c_ε^{1/3}`` it converges to a boundary layer as deep as k–ε. A shallower boundary layer needs
a stronger stability dependence: ``C_{ε3} = -0.4`` gives h = 205 m, ``C_{ε3} = -1`` 186 m,
``c_b = 0.3`` 211 m, while ``Pr_t = 1.5`` gives 244 m — to be calibrated against the LES.

## Counter-gradient flux

| c_S [J/(kg K)] | u* [m/s] | ⟨w′θ′⟩₀ [K m/s] | h [m] |
|:--|--:|--:|--:|
| 0 | 0.3033 | -0.01419 | 220.5  |
| 1e-26 | 0.3033 | -0.01419 | 220.5  |
| 1e-8 | 0.3033 | -0.01419 | 220.5  |
| 1e-6 | 0.3035 | -0.01420 | 220.6  |
| 1e-4 | 0.2991 | -0.01396 | 325.1  |

For the equipartition estimate ``c_S ≈ 10^{-26}`` J/(kg K) the counter-gradient term
``γ = (g/c_p) c_S θ/k`` has no effect. For ``c_S = 10^{-4}`` it exceeds the free-atmosphere lapse rate
wherever ``k`` is at its floor, and the boundary layer grows to the domain top: ``Θ \gg T`` is also a
practical requirement.
