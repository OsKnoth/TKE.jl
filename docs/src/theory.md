# Model and energetics

The original notes are kept as
[GABLS1 SCM note (PDF)](assets/generic_gabls1_scm-v3.pdf) and
[TKE and GENERIC note (PDF)](assets/generic_tke_geophysical_fluids-v3.pdf).
This page states the equations as implemented and the energy argument behind the scheme `:consistent`.

## Column equations

Horizontally homogeneous dry Boussinesq column, state ``(u, v, θ, k)`` at cell centres,
diffusivities at faces:

```math
\begin{aligned}
\partial_t u &= f(v - V_g) + \partial_z (K_m \partial_z u), &
\partial_t v &= -f(u - U_g) + \partial_z (K_m \partial_z v),\\
\partial_t θ &= \partial_z (K_h \partial_z θ) + \frac{ε}{c_p Π}, &
\partial_t k &= \partial_z (K_k \partial_z k) + P_s + P_b - ε,
\end{aligned}
```

with ``P_s = K_m |\partial_z \mathbf u|^2``, ``P_b = -\frac{g}{θ_0} K_h \partial_z θ``,
``ε = c_ε k^{3/2}/l``, ``K_m = c_k\, l \sqrt{k}\, f_{\rm stab}(Ri)``, ``K_h = c_h K_m``, ``K_k = c_e K_m``,
``l = \max(l_{\min}, \min(l_0, c_b \sqrt{k}/N))``, ``l_0 = κ z/(1 + κ z/λ)`` and
``f_{\rm stab} = 1/(1 + 4\,Ri)`` (the closure of the original script). Surface fluxes follow
Monin–Obukhov similarity with ``ψ_m = -4.8 ζ``, ``ψ_h = -7.8 ζ`` between the surface and the first
cell centre.

## Total energy

With the linear Exner function of the Boussinesq reference state ``Π(z) = 1 - g z/(c_p θ_0)`` the
column energy per unit area is

```math
E = ρ_0 \int_0^H \Big( \tfrac12 |\mathbf u|^2 + k + c_p Π θ \Big)\, dz
  = ρ_0 \int_0^H \Big( \tfrac12 |\mathbf u|^2 + k + c_p θ - \frac{g z θ}{θ_0} \Big)\, dz ,
```

i.e. kinetic energy, TKE, internal energy and potential energy. This is the energy the original
script prints (`KE + TKE + IE + PE`). Its functional derivative with respect to ``θ`` is
``ρ_0 c_p Π``, **not** ``ρ_0 c_p``. Consequently the heat-flux divergence already contains the
conversion between potential energy and TKE:

```math
\frac{d}{dt}\int c_p Π θ\, dz \Big|_{\rm mixing}
 = \Big[c_p Π K_h \partial_z θ\Big]_0^H - \int c_p Π' K_h \partial_z θ\, dz
 = c_p\,\langle w'θ'\rangle_0 - \int P_b\, dz ,
\qquad Π' = -\frac{g}{c_p θ_0}.
```

The buoyancy flux therefore needs no extra term in the θ equation; only the dissipation heats,
``ε/(c_p Π)``. The original notes add ``(ε - P_b)/c_p`` and define the energy as
``\int ρ_0 (\frac12|\mathbf u|^2 + k + c_p θ)``. That functional omits the potential energy, and
with the physical energy the term ``-P_b/c_p`` counts the buoyancy conversion twice (see
[Review of the original material](@ref)).

## Discrete energy conservation (scheme `:consistent`)

One step is the Strang splitting ``R(Δt/2) ∘ I(Δt) ∘ R(Δt/2)`` of the exact Coriolis rotation
``R`` and the column physics ``I``. In ``I`` the diffusion of ``u, v, θ, k`` uses the θ-method with
weight ``w`` (``w = 1/2`` Crank–Nicolson, ``w = 1`` backward Euler) and the diffusivities of time
level ``n``, so that exactly

```math
φ^{n+1} - φ^n = Δt\, D(φ_w) + \frac{Δt}{Δz} F_0\, e_1, \qquad φ_w = w φ^{n+1} + (1-w) φ^n .
```

The production terms are built from the same quantities:

* **Shear.** With ``u_{\rm mid} = u_w + (\tfrac12 - w) Δu``,
  ``ΔKE = Δt\, u_w\cdot D u_w + Δt\, u_{w,1} τ_0 - (w - \tfrac12)|Δu|^2``.
  The face values ``K_m |Δ u_w|^2/Δz^2`` (split half/half to the adjacent cells), the surface work
  ``-u_{w,1}\cdot τ_0/Δz`` and the numerical damping ``(w-\tfrac12)|Δu|^2/Δt`` all go to TKE.
* **Buoyancy.** ``P_b = (g/θ_0) F`` with the fluxes ``F = -K_h ∂_z θ_w`` that moved ``θ``, and
  ``(g/θ_0) F_0 z_1/Δz`` from the surface flux; summation by parts gives exactly the change of
  ``-ρ_0 \int g z θ/θ_0``.
* **Dissipation.** ``k^{n+1}`` is solved with the fully implicit sink ``c_ε \sqrt{k^n}/l\, k^{n+1}``;
  the realized ``ε_i = c_ε \sqrt{k_i^n}/l_i\, k_i^{n+1}`` heats ``θ`` by ``Δt\, ε_i/(c_p Π_i)``.
* **Surface fluxes** (optional, default) are implicit bulk formulas ``τ_0 = -C_m u_{w,1}``,
  ``\langle w'θ'\rangle_0 = -C_h (θ_{w,1} - θ_s)`` with ``C_m = u_*^2/|u_1|``,
  ``C_h = u_* θ_*/(θ_1 - θ_s)`` from the Monin–Obukhov iteration at time level ``n``.

The budget is then

```math
E^{n+1} - E^n = W_{\rm geo} + ρ_0 c_p \langle w'θ'\rangle_0 Δt + ρ_0 Δz \sum_i (k_{\min} - k_i)_+ ,
```

the work of the geostrophic pressure gradient in the rotations, the surface heat input and the
energy added by the TKE floor. `run_scm` accumulates these terms; the residual is ≈1e-11 of the
heat input for all four combinations of ``w ∈ \{1/2, 1\}`` and explicit/implicit surface fluxes
(test suite).

## Why backward Euler and implicit surface fluxes

* Crank–Nicolson is A- but not L-stable: for ``K Δt/Δz^2 \gg 1`` (≈3 at Δz = 1.56 m, Δt = 10 s)
  the shortest waves are multiplied by ≈ -1 each step. Together with the lagged ``K`` this gives
  persistent 2Δz noise in the stress (figure in [GABLS1 results](@ref)).
* The explicit surface stress is unstable when ``Δt\, C_m / Δz ≳ 2``; at Δz = 0.78 m
  (``z_1 = 0.39`` m, ``C_d ≈ 0.09``) the original time stepping blows up within 8 steps.
