# Model and energetics

Details and derivations: [theory (PDF)](assets/generic_tke_compressible_atmosphere.pdf) and
[GABLS1 note (PDF)](assets/gabls1_scm.pdf). The model is the boundary-layer column (Section 8 of the
theory) for dry air.

## Hydrostatic column in mass coordinates

Layers of fixed mass ``m_i = (p_{i-1/2} - p_{i+1/2})/g`` between the constant surface and top
pressures. Pressures and the Exner function ``Π_i = (p_i/p_{00})^{R/c_p}`` are constant in time;
``T_i = Π_i θ_i`` and the heights follow from hydrostatic balance,
``Δz_i = (R T_i/g)\ln(p_{i-1/2}/p_{i+1/2})``. When the column cools it contracts: the mean vertical
velocity of the compressible column is implicit in the mass coordinate.

## Energy and entropy

For a hydrostatic column internal and potential energy combine to the enthalpy,
``\int ρ(c_v T + g z)\,dz + p_{\rm top} z_{\rm top} = \int ρ c_p T\,dz``, so the column energy is

```math
E = \sum_i m_i \Big( \tfrac12 |\mathbf u_i|^2 + k_i + c_p Π_i θ_i \Big) .
```

The entropy is ``σ = c_p \ln θ`` per unit mass, and the temperature conjugate to θ is ``T = Πθ``.

## Column equations

```math
\begin{aligned}
\partial_t \mathbf u &= -f\,\hat{\mathbf z}\times(\mathbf u - \mathbf u_g) + \tfrac1ρ\partial_z (ρ K_m \partial_z \mathbf u), \\
\partial_t θ &= -\tfrac1ρ\partial_z F_θ + \frac{ε}{c_p Π}, \qquad F_θ = -ρ K_h (\partial_z θ - γ), \\
\partial_t k &= \tfrac1ρ\partial_z (ρ K_k \partial_z k) + P_s + P_b - ε, \\
\partial_t ε &= \tfrac1ρ\partial_z (ρ K_ε \partial_z ε) + \frac{ε}{k}(C_{ε1} P_s + C_{ε3} P_b) - C_{ε2}\frac{ε^2}{k},
\end{aligned}
```

with ``P_s = K_m |\partial_z\mathbf u|^2`` and the pressure work of the turbulent drift
``v_d = J_σ/(ρ c_p)``, ``J_σ = c_p F_θ/θ``:

```math
P_b = -\frac{1}{ρ} v_d\,\partial_z p = \frac{g}{θ}\,\frac{F_θ}{ρ} .
```

The counter-gradient term ``γ = Γ_d θ/Θ = (g/c_p) c_S θ/k`` comes from the turbulent temperature
``Θ = k/c_S`` of the Sackur–Tetrode turbulent entropy; for the equipartition estimate
``c_S ≈ 10^{-26}`` J/(kg K) it vanishes (default ``c_S = 0``).

## Energy budget

With ``\partial_z Π = -g/(c_p θ)`` the heat-flux divergence contains the conversion:

```math
-\int c_p Π\, \partial_z F_θ\, dz = c_p Π_s F_{θ,0} - \int ρ P_b\, dz ,
```

which cancels ``+\int ρ P_b`` in the TKE equation. Shear production cancels the kinetic-energy loss,
and ``ε/(c_pΠ)`` cancels the TKE dissipation; ε carries no energy. Only the work of the geostrophic
pressure gradient and the surface heat flux change ``E``; the work of the surface stress is the shear
production of the surface layer and goes to the TKE of the lowest layer.

## GENERIC structure

| process | bracket of the theory | column term |
|:--|:--|:--|
| shear production | ``M_{\rm turb}`` (Sect. 5.4) | ``\partial_z(ρK_m\partial_z\mathbf u)``, ``P_s`` |
| cascade to heat | ``M_{\rm diss}`` (Sect. 5.5) | ``-ε`` in ``k``, ``ε/(c_pΠ)`` in θ |
| TKE diffusion | ``M_{\rm diff}`` (Sect. 5.6) | ``\partial_z(ρK_k\partial_z k)`` |
| heat mixing, buoyancy | ``M_{\rm mix}`` (Sect. 7.6) | ``F_θ``, ``P_b = -v_d\partial_z p/ρ`` |
| dissipation rate | imposed (Sect. 6.3), ``δE/δε = 0`` | ε equation |

Each bracket is ``M = \mathcal D^* W \mathcal D`` with ``\mathcal D\,δE/δx = 0`` (Lemma 3.2),
so energy is conserved and entropy produced by construction:

```math
Σ_S = \int ρ\Big( c_p K_h \frac{(\partial_z θ)^2}{θ^2} + \frac{ε}{T} \Big)\, dz + O(1/Θ) \ge 0 .
```

## Closures

**k–ε** (default): ``ν_t = C_μ k^2/ε``, ``K_m = ν_t``, ``K_h = ν_t/Pr_t``, ``K_k = ν_t/σ_k``,
``K_ε = ν_t/σ_ε`` with ``C_μ = 0.09``, ``C_{ε1} = 1.44``, ``C_{ε2} = 1.92``, ``σ_k = 1``,
``σ_ε = 1.3``, ``Pr_t = 1``; ``C_{ε3} = 0`` for ``P_b < 0`` (critical flux Richardson number
``(C_{ε2} - C_{ε1})/(C_{ε2} - C_{ε3}) = 0.25``), ``1`` for ``P_b > 0``. The length scale
``C_μ^{3/4} k^{3/2}/ε`` is bounded by the buoyancy length ``c_b\sqrt{k}/N``,
``N^2 = (g/θ)(\partial_zθ - γ)``, as a lower bound on ε. The closure is log-law consistent:
``k = u_*^2/\sqrt{C_μ}``, ``ν_t = κ u_* z`` in a neutral surface layer.

**Mixing length**: ``l = \max(l_{\min}, \min(l_0, c_b \sqrt{k}/N))``,
``l_0 = κz/(1 + κz/λ)``, ``K_m = c_k l \sqrt{k} f_{\rm stab}(Ri)``, ``ε = c_ε k^{3/2}/l``,
``f_{\rm stab} = 1/(1 + 4 Ri)``; defaults ``c_k = 0.4``, ``c_ε = 0.7``. It is log-law consistent
only if ``c_k^3 = c_ε``.

## Surface layer

Monin–Obukhov similarity between the surface and the first layer centre with
``ψ_m = -4.8 ζ``, ``ψ_h = -7.8 ζ`` and the surface buoyancy flux ``(g/θ_1)\langle w'θ'\rangle_0``,
linearized in the implicit step with their full Jacobian (stability dependence included),
``F_0 = F_0(φ_1^n) + (\partial F_0/\partial φ_1)(φ_{w,1} - φ_1^n)`` for ``φ = u, v, θ``. For k–ε, ε at the first level is the local-equilibrium value
``u_*^3 φ_ε(ζ)/(κ z_1)``, ``φ_ε = φ_m - ζ`` (Dirichlet); TKE stays prognostic there, and its sink
is the layer mean of the Monin–Obukhov dissipation, which balances the shear production integrated over
the layer. With the point value the solution drifts with resolution.

## Discretization

Strang splitting ``R(Δt/2) ∘ I(Δt) ∘ R(Δt/2)`` of the exact Coriolis rotation ``R`` and the column
physics ``I``. In ``I`` every diffusion is the mass-weighted θ-method with weight ``w`` and the
diffusivities of the old time level,

```math
m_i(φ_i^{n+1} - φ_i^n) = Δt\,(F_{i-1/2} - F_{i+1/2}), \qquad
F_{i+1/2} = -\frac{ρ_{i+1/2} K_{i+1/2}}{z_{i+1} - z_i}\,(φ_{w,i+1} - φ_{w,i}), \qquad φ_w = w φ^{n+1} + (1-w) φ^n ,
```

and in this order:

1. momentum with the linearized surface stress;
2. shear production from the same fluxes, the surface work ``-\mathbf u_{w,1}\cdot\mathbf F_{1/2}``
   and, for ``w > 1/2``, the numerical damping ``(w - \frac12)|Δ\mathbf u|^2/Δt``;
3. θ with the surface heat flux linearized at the new wind and the counter-gradient flux;
4. buoyancy production ``c_p(Π_i - Π_{i+1}) F_{i+1/2}``, the discrete pressure work of the drift,
   and ``c_p(Π_s - Π_1)F_{1/2}`` in layer 1;
5. ε (k–ε) with the Dirichlet value, the implicit sink ``C_{ε2}(ε^n/k^n)ε^{n+1}`` and the length-scale bound;
6. TKE with the sources and the fully implicit dissipation ``(ε_i/k_i^n)\,k_i^{n+1}``;
7. dissipative heating ``Δt\, ε_i/(c_p Π_i)``;
8. TKE floor ``k_{\min}``.

Summation by parts gives exactly

```math
E^{n+1} - E^n = W_{\rm geo} + c_p Π_s F_{θ,0} Δt + C ,
```

the geostrophic work, the surface heat input and the energy added by the floor, for any
``w ∈ [\frac12, 1]``, any ``Δt``, either closure and any ``c_S``.
