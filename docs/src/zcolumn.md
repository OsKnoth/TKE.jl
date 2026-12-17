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

**EDMF** (`MoistCase(edmf = true)`, default of `bomex()`): one diagnostic steady updraft
(Siebesma et al. 2007) of σ and q_t, started with the surface excess β⟨w'φ'⟩₀/σ_w, entrainment
ε = 0.4/z + 10⁻³ m⁻¹, Fischer–Burmeister condensation over the rise time, ∂z(w_u²/2) = B − 2εw_u²,
M = ρ a_u w_u (a_u = 0.07) while dry and net detrainment ∂z ln M = −δ_c (δ_c = 2·10⁻³ m⁻¹) when cloudy.
Its fluxes M(σ_u − σ̄), M(q_t,u − q̄_t) join the eddy-diffusion fluxes in J_h, v_d and P_b, so the
energy stays exact; the updraft buoyancy work goes to the TKE.

BOMEX, hours 3–6 (energy, water and mass conserved to round-off):

| run | LWP updraft | LWP mean | cover | cloud [m] | M_max [kg/(m²s)] |
|---|---|---|---|---|---|
| EDMF (a_u = 0.07, default) | 4.7 g/m² | 0 | 0.056 | 673–1669 | 0.045 |
| EDMF, a_u = 0.1 | 6.3 g/m² | 0 | 0.087 | 696–1698 | 0.062 |
| EDMF, a_u = 0.05 | 3.7 g/m² | 0.7 g/m² | 0.95 | 651–1649 | 0.034 |
| eddy diffusion only | – | 21.3 g/m² | 1 | 520–876 | 0 |
| LES (Siebesma et al. 2003) | 5–10 g/m² | | 0.07–0.1 | 500–1500/1700 | ≈ 0.03 |

With EDMF the environment stays unsaturated and the cloud is the updraft; the result is independent
of Δt, Δz and τ_c. With a_u ≤ 0.05 or δ_c ≥ 3·10⁻³ m⁻¹ the environment saturates. The subcloud layer
becomes about 0.7 K too warm and 0.3 g/kg too dry (cloud-base mass flux about 1.5 times the LES value);
the calibration of β is open.

## Further moist cases

| case | call | result (k–ε) |
|---|---|---|
| DYCOMS-II RF01 stratocumulus (Stevens et al. 2005), idealized longwave radiation | `run_mzscm(dycoms_params(), dycoms_rf01())` | EDMF up- and downdraft with the BOMEX parameters: deck persists, LWP 40–53 g/m², cloud 530–810 m, entrainment 4.1 mm/s (eddy diffusion only: LWP 48–61 g/m², 3–4 mm/s) |
| Convective boundary layer (Soares et al. 2004) | `run_mzscm(soares_params(), soares())` | z_i 1375 → 2450 m in 8 h; EDMF reduces the superadiabatic mixed-layer gradient from −1.9e-4 to −1.5e-4 K/m; entrainment ratio ≈ 0.5 (too large) |
| Radiation fog: humid GABLS1, saturated cooling surface | `run_mzscm(gabls1(sfc_implicit = :explicit), gabls1_fog())` | fog fills the 230 m stable layer, LWP 33–40 g/m² after 9 h; evaporation first, dew after about 3 h |

Energy and water close to round-off in all cases. In DYCOMS the surface-driven EDMF updraft alone
(a_u = 0.1) evaporates the deck: it accelerates through the radiatively cooled cloud layer and carries about
70 W/m² into the top cell. Stratocumulus needs cloud-top downdrafts.

**Cloud-top downdraft** (`MoistCase(downdraft = true)`, default of `dycoms_rf01()`): it starts in the
highest grid-mean cloudy cell, driven by the radiative cooling ΔF of the cloud top
(w*_d = (gΔF z_ct/(ρc_pT))^(1/3), deficit −β_d ΔF/(ρTσ_w,d)), entrains the grid mean, evaporates its
condensate by the Fischer–Burmeister relaxation and is accelerated by its negative buoyancy;
M_d = −ρ a_d w_d. Its fluxes join the same GENERIC exchanges (energy exact, TKE from the sinking cooled
air). DYCOMS: downdraft alone keeps the deck (LWP 55–75 g/m², entrainment 4.1 mm/s, column TKE 443 →
556 J/m²).

**One updraft parameter set for BOMEX and DYCOMS.** A scan over a_u ∈ {0.05, 0.07, 0.1},
ε₀ ∈ {1, 2, 3}·10⁻³ m⁻¹ and δ_c ∈ {2, 4, 6}·10⁻³ m⁻¹ with the downdraft on (BOMEX: updraft LWP 4–12 g/m²,
unsaturated environment, cover 0.04–0.15, top 1400–1900 m; DYCOMS: LWP 40–90 g/m², entrainment
2.5–5.5 mm/s) leaves a narrow window: a_u = 0.06–0.07, ε₀ = 10⁻³ m⁻¹, δ_c = 2·10⁻³ m⁻¹. Larger ε₀ or δ_c
keep the deck but saturate the BOMEX environment; a_u ≥ 0.085 evaporates the deck. The default is
a_u = 0.07 for all cases, and `dycoms_rf01()` runs with up- and downdraft
(M_u = 0.05, M_d = −0.11 kg/(m²s)).
