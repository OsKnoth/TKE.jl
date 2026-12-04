# Model and energetics

Details and derivations: [GABLS1 note (PDF)](assets/gabls1_scm.pdf) and
[GENERIC note (PDF)](assets/tke_generic.pdf).

## Column equations

Horizontally homogeneous dry Boussinesq column, state ``(u, v, θ, k)`` at cell centres,
diffusivities and fluxes at faces:

```math
\begin{aligned}
\partial_t u &= f(v - V_g) + \partial_z (K_m \partial_z u), &
\partial_t v &= -f(u - U_g) + \partial_z (K_m \partial_z v),\\
\partial_t θ &= \partial_z (K_h \partial_z θ) + \frac{ε}{c_p Π}, &
\partial_t k &= \partial_z (K_k \partial_z k) + P_s + P_b - ε,
\end{aligned}
```

with ``P_s = K_m |\partial_z \mathbf u|^2``, ``P_b = -\frac{g}{θ_0} K_h \partial_z θ``,
``ε = c_ε k^{3/2}/l``.

## Energy and entropy

With the Exner function of the reference state ``Π(z) = 1 - g z/(c_p θ_0)`` the column energy is

```math
E = ρ_0 \int_0^H \Big( \tfrac12 |\mathbf u|^2 + k + c_p Π θ \Big)\, dz
  = ρ_0 \int_0^H \Big( \tfrac12 |\mathbf u|^2 + k + c_p θ - \frac{g z θ}{θ_0} \Big)\, dz ,
```

kinetic energy, TKE, internal and potential energy. The entropy is ``S = ρ_0\int c_p \ln θ\, dz``, so
θ is an entropy variable and the temperature conjugate to it is ``T = Πθ``.

The heat-flux divergence contains the conversion between potential energy and TKE:

```math
\int_0^H c_p Π\, \partial_z (K_h \partial_z θ)\, dz = c_p \langle w'θ'\rangle_0 - \int_0^H P_b\, dz ,
\qquad Π' = -\frac{g}{c_p θ_0},
```

which cancels ``+\int P_b`` in the TKE equation. Shear production cancels the kinetic-energy loss,
and the dissipative heating ``ε/(c_pΠ)`` cancels the TKE dissipation. Only the work of the
geostrophic pressure gradient and the surface heat flux change ``E``; the work of the surface stress
is the shear production of the surface layer and is added to the TKE of the lowest cell.

## GENERIC structure

The turbulent terms are the dissipative part of a metriplectic system
``\partial_t x = L\, δE/δx + M\, δ\mathcal S/δx`` with ``M\,δE/δx = 0``. TKE receives a formal entropy
with turbulent temperature ``T_k = k/c_k^S \to \infty``,
``\mathcal S = ρ_0 \int (c_p \ln θ + c_k^S \ln k)\, dz``. Each process is a bracket
``[A,B] = \int λ\, X_A X_B\, dz`` with a force that vanishes for the energy
(``φ_A = (δA/δθ)/(ρ_0 c_p)``):

| process | force ``X_A`` | ``λ`` |
|:--|:--|:--|
| shear production | ``\partial_z(δ_u A/ρ_0) - \partial_z u\; δ_k A/ρ_0`` | ``ρ_0 K_m T_k`` |
| heat mixing, buoyancy | ``\partial_z φ_A - Π'\, δ_k A/ρ_0`` | ``ρ_0 c_p K_h θ^2`` |
| dissipation | ``φ_A/Π - δ_k A/ρ_0`` | ``ρ_0 ε\, T T_k/(T_k - T)`` |
| TKE transport | ``\partial_z(δ_k A/ρ_0)`` | ``ρ_0 K_k k\, T_k`` |

The entropy production is

```math
\frac{d\mathcal S}{dt} = ρ_0 \int_0^H \Big( c_p K_h \frac{(\partial_z θ)^2}{θ^2} + \frac{ε}{T} \Big)\, dz \ge 0 :
```

entropy is produced by the mixing of potential temperature and by dissipation; the buoyancy
exchange is reversible in energy.

## Closure

```math
l = \max\big(l_{\min}, \min(l_0, c_b \sqrt{k}/N)\big), \quad l_0 = \frac{κ z}{1 + κ z/λ}, \quad
K_m = c_k\, l \sqrt{k}\, f_{\rm stab}(Ri), \quad K_h = c_h K_m, \quad K_k = c_e K_m,
```

``f_{\rm stab} = 1/(1 + 4 Ri)``; defaults ``c_k = 0.4``, ``c_ε = 0.7``, ``c_h = c_e = 1``,
``c_b = 0.76``, ``λ = 50`` m, ``l_{\min} = 0.1`` m, ``k_{\min} = 10^{-5}`` m²/s².

In a neutral surface layer the closure gives ``K_m = (c_k^3/c_ε)^{1/4} κ z u_*``. It matches the
logarithmic wind profile — and the Monin–Obukhov surface layer it is coupled to — only if

```math
c_k^3 = c_ε .
```

The surface fluxes follow Monin–Obukhov similarity with ``ψ_m = -4.8 ζ``, ``ψ_h = -7.8 ζ`` and are
used as implicit bulk formulas ``\langle w'\mathbf u'\rangle_0 = -C_m \mathbf u_1``,
``\langle w'θ'\rangle_0 = -C_h (θ_1 - θ_s)``.

## Discretization

Strang splitting ``R(Δt/2) ∘ I(Δt) ∘ R(Δt/2)`` of the exact Coriolis rotation ``R`` and the column
physics ``I``. In ``I`` every diffusion uses the θ-method with weight ``w`` and the diffusivities of the
old time level,

```math
φ_i^{n+1} - φ_i^n = \frac{Δt}{Δz}\big(F_{i-1/2} - F_{i+1/2}\big), \qquad
F_{i+1/2} = -K_{i+1/2} \frac{φ_{w,i+1} - φ_{w,i}}{Δz}, \qquad φ_w = w φ^{n+1} + (1-w) φ^n ,
```

and in this order:

1. momentum with the implicit surface stress;
2. shear production from the same fluxes: ``K_m |Δ\mathbf u_w|^2/Δz^2`` at faces (half to each cell),
   the surface work ``-\mathbf u_{w,1}\cdot F_{1/2}/Δz`` and, for ``w > 1/2``, the numerical damping
   ``(w - \frac12)|Δ\mathbf u|^2/Δt``;
3. θ with the implicit surface heat flux;
4. buoyancy production ``(g/θ_0) F`` from these fluxes;
5. TKE with the sources and the fully implicit dissipation ``ε_i = c_ε \sqrt{k_i^n}/l_i\, k_i^{n+1}``;
6. dissipative heating ``Δt\, ε_i/(c_p Π_i)``;
7. TKE floor ``k_{\min}``.

Summation by parts gives exactly

```math
E^{n+1} - E^n = W_{\rm geo} + ρ_0 c_p \langle w'θ'\rangle_0 Δt + C ,
```

the geostrophic work of the rotations, the surface heat input and the energy added by the floor,
for any ``w ∈ [\frac12, 1]`` and any ``Δt``. The default ``w = 1`` avoids the ``2Δz`` oscillations of
Crank–Nicolson at fine grids; the implicit surface fluxes avoid the instability of explicit fluxes
for thin first layers.
