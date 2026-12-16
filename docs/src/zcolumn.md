# Compressible column on fixed heights

`run_zscm` is a second column model: the vertical part of a fully compressible 3D finite-volume
model (the cut-cell model CutKA), reduced to one column as ClimaAtmos does with its `column`
configuration. All horizontal derivatives vanish; the large-scale pressure gradient enters through
the geostrophic wind.

```julia
using TKE
r = run_zscm(gabls1())                          # Δz = 6.25 m, Δt = 10 s, α = 0.55
TKE.summary_table(r)
zf = [400 * (s + 1.5s^2) / 2.5 for s in range(0, 1; length = 65)]
run_zscm(gabls1(); zf)                          # stretched grid
```

## State

ρ, X = ρθ, u, v, k, ε at the cell centres, W = ρw at the faces (W = 0 at the ground and at the
rigid lid). Equation of state ``p = p_{00}(RX/p_{00})^{c_p/c_v}``, ``ρe_{\rm int} = c_v p/R``,
``∂(ρe_{\rm int})/∂X = c_pΠ``. The column energy is
``E = Σ m(|\mathbf u|^2/2 + k + gz) + Σ Δz\,ρe_{\rm int} + Σ Δz_f W^2/(2ρ_f)``.

## Step

``\mathcal R_{Δt/2}\,\mathcal I_{Δt}\,\mathcal D_{Δt}\,\mathcal R_{Δt/2}``: Coriolis rotation, reversible
vertical dynamics, irreversible physics at fixed density.

**Dynamics** (off-centred implicit midpoint rule, simplified Newton):

```math
ρ' = ρ - Δt\,δW_α/Δz,\qquad X' = X - Δt\,δ(θ_f W_α)/Δz,\qquad
W' = W - Δt\,ρ_f\,(c_pθ_f\,δΠ_α/Δz_f + g),
```

``W_α = αW' + (1-α)W``, ``Π_α = \bar Π + (α-\tfrac12)Π_X ΔX`` with the secant Exner function
``\bar Π = Δ(ρe_{\rm int})/(c_pΔX)``. The exchange between kinetic, internal and potential energy is
exact; the energy removed by ``α > 1/2`` heats the cells. Both the mass flux and the pressure must be
off-centred: with ``\bar Π`` alone the stiff acoustic modes keep the amplification −1, and the
cooling of the lowest cell sustains a 2Δt pressure oscillation. No reference state.

u and v are transported with the average ``ψ = (\sqrt{m}u + \sqrt{m'}u')/(\sqrt m + \sqrt{m'})``,
which conserves momentum and kinetic energy exactly.

**Physics**: as in the mass-coordinate model, with ``m = ρΔz``, buoyancy production
``P_b = c_p(\tilde Π_i - \tilde Π_{i+1})F`` from the secant Exner function of the realized change of X,
and dissipative heating at constant volume through the exact inverse of ``ρe_{\rm int}(X)``.

``E^{n+1} - E^n = W + c_pΠ_sF_0Δt + C`` up to round-off (6e-11 of the surface heat input after 9 h).

## GABLS1

| grid | model | u* | ⟨w'θ'⟩₀ | h [m] | p_s [hPa] |
|---|---|---|---|---|---|
| Δz = 12.5 m | z | 0.2989 | −0.01381 | 219.2 | 996.12 |
| | mass | 0.2989 | −0.01382 | 218.9 | 1000 |
| Δz = 6.25 m | z | 0.3032 | −0.01418 | 220.7 | 996.01 |
| | mass | 0.3031 | −0.01418 | 220.3 | 1000 |
| Δz = 3.125 m | z | 0.3056 | −0.01438 | 221.8 | 995.94 |
| | mass | 0.3055 | −0.01438 | 221.4 | 1000 |

The rigid lid keeps the column volume: the cooling lowers the surface pressure by about 4 hPa.
The details are in Sect. 7 of the GABLS1 note.

## Moist column

`run_mzscm(bomex_params(), bomex())` is the moist version (Sect. 8 of the GABLS1 note): ρ, ρ_v, ρ_c
and the internal energy density E = ρe (CutKA `thvar = :energy`, the GENERIC state), Rankine–Kirchhoff
moist air, no saturation adjustment. Condensation is the Fischer–Burmeister relaxation
``∂_tρ_c = -φ_{FB}(ρ_{vs} - ρ_v, ρ_c)/τ_c`` at constant E (backward Euler), the non-equilibrium
condensation block of the GENERIC note.

* Dynamics: the pressure work ``-p^*δw`` in E and ``-δp^*`` in W cancel by summation by parts for any
  ``p^*``; the pressure is taken at the off-centred level, no discrete gradient is needed.
* Mixing: σ (moist entropy), q_v, q_c with one diffusivity; ``J_h = TJ_σ + Δμ_v j_v + Δμ_c j_c`` into E,
  ``P_b = -v_d δp``, ``v_d = υ_σJ_σ + υ_v j_v + υ_c j_c`` (exact frozen-composition coefficients) into TKE.
* Without water it reproduces the dry z column (GABLS1: u* and h to four digits).

BOMEX (6 h, Δz = 40 m, Δt = 10 s): energy conserved to 2e-13 of the surface input, water to 1e-13 of
the content, mass to round-off. The eddy-diffusivity column forms a cloud deck at 520–920 m with LWP
28 g/m² instead of the LES shallow cumulus (cover of a few per cent up to 1500–1700 m, LWP 5–10 g/m²):
a mass-flux part or a subgrid cloud fraction is needed.
