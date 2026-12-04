# Proposals

Ordered by what is needed for a convincing GABLS1 simulation.

## 1. Reference data and comparison (first)

* Obtain the GABLS1 LES ensemble (Beare et al. 2006: profiles averaged over hour 8–9 at 12.5 m to
  1 m resolution, time series of u*, ⟨w′θ′⟩₀, h) and the SCM ensemble of Cuxart et al. (2006).
  The numbers in the original note are unverified.
* Add `compare(r, les)`: profile errors of wind speed, wind direction, θ, momentum and heat flux
  normalised by the LES spread, and the time series of u*, ⟨w′θ′⟩₀, h. The flux profiles are
  already available in `r.flux`.

## 2. Closure with log-law consistent constants

The present constants only agree with the LES ranges because the near-wall diffusivity is
inconsistent (Review, item 10). Proposal:

* fix ``c_k^3 = c_ε`` (e.g. ``c_k = 0.5477, c_ε = 0.1643`` as in k–ε with c_μ = 0.09, or
  Cuxart–Bougeault–Redelsperger / MYNN values), so that the surface layer matches Monin–Obukhov and the
  result is grid independent;
* remove the double stability correction (``l_b`` and ``f_{\rm stab}``) and calibrate one of them,
  together with a turbulent Prandtl number ``Pr_t(Ri)`` (``0.85 + 2 Ri`` as in the note, or the
  Zilitinkevich/Mauritsen form), against the LES depth and fluxes;
* make the stable surface functions consistent with the closure in the limit ``z/L → ∞``
  (``β_m = 4.8``, ``β_h = 7.8`` imply ``Ri → 1/β`` ratios that the interior closure should reproduce).

## 3. Total turbulent energy (TTE) within the energy-consistent scheme

The GENERIC note asks how to add the turbulent potential energy ``E_p = \frac12 (g/θ_0)^2
\overline{θ'^2}/N^2``. Mauritsen et al. (2007) and Zilitinkevich et al. (2007, 2013) show that the
sum ``k + E_p`` does not collapse at a critical Ri. In the present scheme this is a second prognostic
variable with an exchange term ``k ↔ E_p`` that cancels in the budget exactly as ``P_b`` does now;
the energy accounting of `:consistent` carries over directly.

## 4. Surface layer

* For Δz ≲ 1 m the first level approaches z₀ (z₁/z₀ = 3.9 at Δz = 0.78 m). Use the
  Monin–Obukhov profile between z₀ and z₁ with ``\log((z_1+z_0)/z_0)`` or place the lowest level at a
  fixed height above z₀.
* Iterate the surface fluxes with the new state (Picard) or linearize them fully implicitly in
  ``u_1, θ_1``, including the stability dependence (the present implicit bulk formula freezes C_m, C_h).

## 5. Vertical grid and time integration

* Stretched grid (fine near the surface), with the same exact energy accounting (cell thicknesses in
  the sums). In 1-D this is cheap and makes 0.5 m near the ground affordable.
* Nonlinear implicit TKE (Picard or Newton on ``K(k)``) to remove the lagging of K; check the
  temporal order of the Strang splitting.
* Replace the TKE floor (energy source of 1.4 J/m² in 9 h) by a positivity-preserving update,
  e.g. for ``\log k``, or by counting it as an explicit source.
* Discrete entropy production (second law) as a diagnostic: ``ε/T ≥ 0`` and the heat-flux term.

## 6. Beyond GABLS1

* GABLS2 (CASES-99 diurnal cycle; prescribed skin temperature), GABLS3 (Cabauw; needs radiation and
  a land surface), GABLS4 (Dome C, very stable; turbulence collapse).
* Moist extension with the relaxation microphysics already used in the 3-D codes.
* The column operator (θ-method diffusion with exact energy exchange) is the vertically implicit
  part of a TKE scheme for the 3-D models (MIS/cut-cell codes): same face/cell placement, same budget.

## 7. Repository

* GitHub Actions: tests and documentation deployment (`docs/make.jl` already calls `deploydocs`).
* License to be chosen.
* Clean up the two notes: correct the energy functional (``c_p Π θ``), remove ``-P_b/c_p``,
  make the model description match the code, remove the draft passage in Sect. 4.2, verify the
  references.
