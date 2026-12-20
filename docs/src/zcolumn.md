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
(Siebesma et al. 2007), started with the surface excess β⟨w'φ'⟩₀/σ_w and the mass flux ρ₁a_uσ_w,
entrainment ε = 0.4/z + 10⁻³ m⁻¹, isobaric mixing in enthalpy, Fischer–Burmeister condensation over
the rise time at constant h and p, ∂z(w_u²/2) = B − 2εw_u², M = ρ a_u w_u (a_u = 0.065) while dry and
net detrainment ∂z ln M = −δ_c (δ_c = 2·10⁻³ m⁻¹) when cloudy; M grows at most by the entrained mass.

**GENERIC form of the mass flux** (`mf_form = :exchange`, default). The plume is a chain of layer
exchanges with the cells: each cell receives detrained plume air (with its condensate) and air of the
neighbour cell moved by the compensating flow, and gives away the same mass. Parcels move
adiabatically and mix with the cell at its pressure with exact enthalpies. Since h(σ, q; p) is convex,
every cell ends at least at the linear mix of σ: the exchange produces entropy (Π_mf ≥ 0 in every step).
The enthalpy change of the adiabatic displacements is the buoyancy work of the plumes; the fraction
`c_pk` (default 0.15) of the positive work goes to the TKE, the rest is dissipated in the plumes and heats
the cells (negative work is taken from the TKE), so the energy is exact and the dissipation produces
entropy. The earlier face-flux form (`mf_form = :flux`: M(σ_u − σ̄) added to the
local mixing with face-mean T, Δμ) is energy-exact too, but its entropy production has no sign and its
buoyancy work is slightly negative in a cloud layer.

| process | GENERIC part |
|---|---|
| vertical dynamics, Coriolis | reversible L (geostrophic pressure work external) |
| eddy diffusion of σ, q_v, q_c, buoyancy exchange P_b = −v_d δp | M_mix, W = (ρK/T)H⁻¹ |
| shear production, TKE diffusion, dissipation | M_turb, M_diff, M_diss |
| condensation in cells and plumes (Fischer–Burmeister) | non-quadratic dissipation potential, rate with the sign of μ_v − μ_l |
| updraft, downdraft | non-local exchange, isobaric mixing of exchanged parcels |
| subgrid variance σ_s² of the saturation deficit | entropy S_var = −½∫ρGσ_s²v(z) ≤ 0 (turbulent subsystem like ε); production stores entropy taken from Π_ed, Π_mf, dissipation returns it (Π_sv ≥ 0) |
| condensation with subgrid cloud | relaxation to the maximum of S + S_var (≈ Gaussian q_c*) |
| surface fluxes | boundary port, J_σ0 = (J_h0 − Δμ_v E_s)/T₁ |
| radiation, subsidence, moisture sink | external forcing (energy and entropy recorded) |

`run_mzscm` records the column entropy budget ΔS = S_sfc + S_ext + ΔS_dyn + Π_ed + Π_mf + Π_diss + Π_sv + Π_cond
of the functional S = Σ Δz s + S_var (`total_entropy`; time-series fields `dS`, `Ssfc`, `Sext`, `Sdyn`,
`Pi_ed`, `Pi_mf`, `Pi_diss`, `Pi_sv`, `Pi_cond`, and the smallest per-step `Pimf_min`, `Pied_min`,
`Pisv_min`, `Picond_min`); all productions are non-negative in every step of BOMEX, DYCOMS, Soares and
the fog.

BOMEX, hours 3–6 (energy, water and mass conserved to round-off):

| run | LWP updraft | LWP mean | cloud top [m] | M_max [kg/(m²s)] | subcloud Δθ_l, Δq_t (6 h) |
|---|---|---|---|---|---|
| exchange, a_u = 0.065, c_pk = 0.15, no subgrid cloud | 4.1 g/m² | 0.6 g/m² | 1640 | 0.039 | +0.33 K, +0.04 g/kg |
| exchange, c_pk = 1 | 3.8 g/m² | 0.5 g/m² | 1642 | 0.037 | +0.37 K, −0.02 g/kg |
| exchange, δ_c = 10⁻³ m⁻¹ | 8.4 g/m² | 0.6 g/m² | 1713 | 0.038 | +0.37 K, +0.02 g/kg |
| face flux | 4.3 g/m² | 0 | 1644 | 0.039 | +0.32 K, +0.09 g/kg |
| mixing length | 4.9 g/m² | 0.6 g/m² | 1667 | 0.072 | +0.25 K, +0.22 g/kg |
| eddy diffusion only | – | 22.9 g/m² | 796 | 0 | +0.02 K, +0.96 g/kg |
| LES (Siebesma et al. 2003) | 5–10 g/m² | | 1500–1700 | ≈ 0.03 | ≈ 0 |

The detrained condensate evaporates in the unsaturated environment (small grid-mean LWP).

**Subcloud bias.** A budget of θ_l and q_t by process (hours 3–6, z < 500 m) found a bug: the moisture
sink of the BOMEX forcing recomputed the internal energy with the temperature from before the radiative
cooling and so discarded the −2 K/day cooling below 500 m. Corrected (and tested), the bias drops from
+0.73 K, −0.34 g/kg to +0.33 K, +0.04 g/kg in 6 h. The rest is a steady warming of about 0.05 K/h by
over-entrainment at the top of the subcloud layer (heat flux about −9·10⁻³ instead of the −3.6·10⁻³ K m/s
of a steady layer; the mixed layer deepens from 560 to 800 m in 12 h), as in the Soares case. It does not
depend on β_u, c_pk, a_u, δ_c, the stable C_ε3, the buoyancy length, a length limit or the closure
(k–ε or mixing length).

Nor on a non-local entrainment closure at the inversion (flux ratio, K_e = A B_s Δz/Δb): the heat does
not enter there. The fluxes implied by the process tendencies show the source: the compensating
subsidence of the updraft deposits heat just above cloud base (plume θ_l flux −0.6·10⁻² K m/s at 680 m,
−1.5·10⁻² at 800 m), and the eddy diffusion carries it down into the mixed layer. A detrainment profile
δ = δ_c + det_cb/(z − z_cb + l_cb) of the cloudy updraft (option `det_cb`) cools the cloud-base
layer as the dying small clouds do in LES: the warming drops to 0.031, 0.019, 0.004 K/h for det_cb = 0.3,
0.6, 1. But without a subgrid cloud fraction of the environment the detrained condensate saturates the
cloud-base cell (thin stratiform layer, grid-mean LWP 1.6–10.5 g/m²); alone it is not used.

**Subgrid cloud fraction of the environment** (`sgs_cloud = true`, `c_sgs`): the saturation deficit
s = q_c + a(q_v − q_vs) of a cell is Gaussian with a prognostic variance (state field `sv`, transported
with W, eddy diffusion, production by the mean gradient and by detrainment of plume air, dissipation
over c_sgs k/ε); condensation relaxes to the
condensate of the distribution, q_c* = σ(QΦ(Q) + φ(Q)), cloud fraction Φ(Q), Q = s̄/σ (σ → 0: the
Fischer–Burmeister equilibrium). The deficit is taken along the isochoric path of the condensation step,
a = 1/(1 + q_v(L − R_vT)²/(R_v c_vm T²)).

**Entropy of the variance**: along that path a parcel has ∂σ/∂q_c ≈ G(s − q_c), G = R_v/(a q_v). The
maximum-entropy distribution of a mean condensate over the Gaussian parcels is c = max(s − λ, 0), and the
cell entropy relative to the uniform cell is S_var = −½ρG Var(min(s, λ)) = −½ρGσ²v(z), z = (λ − s̄)/σ
(`variance_entropy_density`, `clipped_variance`, `condensate_shift`). Its maximum over q̄_c lies at the
Gaussian q_c*; condensation relaxes to the exact maximum (`sgs_equilibrium`), so Π_cond ≥ 0. Variance
production stores entropy: the gradient part is booked against Π_ed, the detrainment part against Π_mf,
bounded by the isobaric mixing entropy of the detrained mass (`Πdet` of `sgs_production`); the
dissipation gives Π_sv ≥ 0.

BOMEX with det_cb = 0.3: partial cloud near cloud base (C ≤ 0.34)
instead of a saturated layer, subcloud warming 0.030 K/h, total LWP 7 g/m², but maximum cover 0.39
(LES ≈ 0.1) and moistening of the subcloud layer by 0.3 g/kg; DYCOMS keeps its deck.

**Skewed distribution** (`sgs_pdf = :gamma`, `sgs_shape = k`, default k = 0.25): s = s̄ + σ(Y − k)/√k,
Y ~ Γ(k, 1), skewness 2/√k (k = 1: exponential); cloud fraction Q(k, x), condensate
σ(kQ(k+1, x) − xQ(k, x))/√k and the clipped variance from regularized incomplete gamma functions
(`gamma_inc`, `gamma_cloud`, `clipped_factor`). For a given condensate the skewed distribution has a
smaller cloud fraction: BOMEX maximum cover 0.37 (Gauss) → 0.26 (k = 1) → 0.24 (k = 0.5) → 0.20 (k = 0.25),
subcloud warming 0.033 K/h, total LWP 2.8 + 4.6 g/m², cloud base 400 m; DYCOMS, Soares and the fog
unchanged. The LES cover ≈ 0.1 is not reached: the evaporation of the cloud-base detrainment, which
removes the subcloud warming, keeps the cloud-base layer close to saturation (s̄ ≈ −0.04 g/kg).

**CliMA-like updraft closure** (`mf_closure = :clima`; the earlier closure `:siebesma` stays the
default): diagnostic plume with the closures of the CliMA extended EDMF (Cohen et al. 2020):
ε = λ/w (c_ε D_ε + c_δ M_ε) + ε_t, δ = λ/w (c_ε D_δ + c_δ M_δ) + ε_t with λ = min(|Δb|/Δw, c_λ|Δb|/√e), the
logistic D_ε(μ/μ₀), the moisture deficits M from the relative humidities, the symmetric turbulent
exchange ε_t = 2c_γ√e/(wH); pressure closure (1+α_a)∂z(w²/2) = (1−α_b)B − εw² − α_d w²/H; variable
area a = M/(ρw) (`updraft_clima`). Coupled by the same GENERIC exchange (energy exact, Π_mf ≥ 0).
With a_s = 0.04 (CliMA: 0.1): BOMEX subcloud +0.27 K / +0.22 g/kg, LWP 6.1 + 3.3 g/m², cover 0.15;
DYCOMS LWP 61–89 g/m², w_e 3.1 mm/s; Soares and the fog unchanged. The surface area sets the same
warming–moistening–cover trade-off as det_cb. The CliMA EDMF itself is not GENERIC (no entropy
functional, linear θ_l/q_t exchanges, pressure work and limiters outside the energy budget), but its
rates fit the GENERIC exchange form used here.

**Prognostic updraft** (`mf_closure = :clima_prog`): state fields `mu, su, qvu, qcu, wu` (updraft mass,
entropy, water, vertical velocity per cell, part of the cell totals). Surface source from the surface
fluxes (`prog_inject!`); vertical advection along the moist adiabat (`displace_up`) with compensating
environment subsidence, buoyancy work δW into ½m_u w_u² (1 − α_b) and the pressure part (α_b);
CliMA entrainment/detrainment as in-cell exchange, drag, condensation (`prog_updraft!`). Kinetic-energy
losses dissipated (c_pk to the TKE, rest heat); eddy diffusion, condensation and subgrid cloud act on the
environment (`env_state`); entropy functional with Σ m_u σ_u (`total_entropy`). Energy (incl. updraft
kinetic energy) and water exact, all productions ≥ 0. With a_s = 0.05: BOMEX +0.26 K / +0.25 g/kg, LWP
5.6 + 3.5 g/m², cover 0.17; DYCOMS 57–86 g/m², 3.1 mm/s.

**Calibration** (scan det_cb ∈ {0.1, 0.2, 0.3, 0.45} × c_sgs ∈ {0.5, 1, 2}): larger det_cb means less
subcloud warming but more moistening and cover. Default: `sgs_cloud = true`, det_cb = 0.2, c_sgs = 0.5.

| | BOMEX subcloud Δθ_l / Δq_t (6 h) | BOMEX LWP updraft + env | max cover | DYCOMS LWP (h2–4), w_e |
|---|---|---|---|---|
| default (gamma, k = 0.25) | +0.25 K / +0.25 g/kg | 2.8 + 4.6 g/m² | 0.20 | 42–59 g/m², 4.9 mm/s |
| Gaussian deficit | +0.27 K / +0.20 g/kg | 3.3 + 2.3 g/m² | 0.37 | 47–57 g/m², 4.9 mm/s |
| without subgrid cloud and det_cb | +0.33 K / +0.04 g/kg | 4.1 + 0.6 g/m² | 0.05 | 43–52 g/m², 4.1 mm/s |
| LES | ≈ 0 | 5–10 g/m² | ≈ 0.1 | ≈ 4 mm/s (obs.) |

The cover stays the weakest point (no setting below 0.28).

## Further moist cases

| case | call | result (k–ε) |
|---|---|---|
| DYCOMS-II RF01 stratocumulus (Stevens et al. 2005), idealized longwave radiation | `run_mzscm(dycoms_params(), dycoms_rf01())` | EDMF up- and downdraft with the BOMEX parameters: deck persists, LWP 43–52 g/m², cloud 530–860 m, entrainment 4.1 mm/s (Δz = 20 m: 64–90 g/m²; eddy diffusion only: LWP 48–61 g/m², 3–4 mm/s) |
| Convective boundary layer (Soares et al. 2004) | `run_mzscm(soares_params(), soares())` | z_i 1375 → 2375 m in 8 h; EDMF reduces the superadiabatic mixed-layer gradient from −1.9e-4 to −1.5e-4 K/m; entrainment ratio ≈ 0.5 (too large) |
| Radiation fog: humid GABLS1, saturated cooling surface | `run_mzscm(gabls1(sfc_implicit = :explicit), gabls1_fog())` | fog fills the 230 m stable layer, LWP 33–40 g/m² after 9 h; evaporation first, dew after about 3 h |

Energy and water close to round-off in all cases. In DYCOMS the surface-driven EDMF updraft alone
(a_u = 0.1) evaporates the deck: it accelerates through the radiatively cooled cloud layer and carries about
70 W/m² into the top cell. Stratocumulus needs cloud-top downdrafts.

**Cloud-top downdraft** (`MoistCase(downdraft = true)`, default of `dycoms_rf01()`): it starts in the
cloudy cell of the strongest radiative cooling, driven by the cooling ΔF of the cloud top
(w*_d = (gΔF z_ct/(ρc_pT))^(1/3), deficit −β_d ΔF/(ρTσ_w,d)), entrains the grid mean, evaporates its
condensate by the Fischer–Burmeister relaxation and is accelerated by its negative buoyancy;
M_d = −ρ a_d w_d. It is the same GENERIC exchange as the updraft. DYCOMS: downdraft alone keeps the deck
(LWP 55–75 g/m², entrainment 4.1 mm/s, column TKE 443 → 556 J/m²).

**One updraft parameter set for BOMEX and DYCOMS.** In the face-flux form a scan over a_u, ε₀ and δ_c
left the window a_u = 0.06–0.07 (ε₀ = 10⁻³, δ_c = 2·10⁻³ m⁻¹). As GENERIC exchange with all plume work in the
TKE (c_pk = 1) the cloud layer gets about 30 % more TKE and the deck survives only for a_u ≤ 0.045, where the
BOMEX updraft LWP is half the LES value. Dissipating most of the plume work inside the plumes restores
one set: the window is c_pk = 0.1–0.15 with a_u = 0.06–0.07 (BOMEX updraft LWP 4.1–4.7 g/m², cover
0.05–0.06; DYCOMS LWP 40–53 g/m², entrainment 3.2–4.1 mm/s). c_pk = 0 lets the inversion sink, c_pk ≥ 0.25
thins or evaporates the deck at a_u = 0.07. Default: c_pk = 0.15, a_u = 0.065.
