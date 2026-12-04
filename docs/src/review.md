# Review of the original material

Material checked (December 2026): `generic_gabls1_scm-v2.jl`, `generic_gabls1_scm-v3.tex`
(and the older `-v2.tex`), `generic_tke_geophysical_fluids-v3.tex`. All findings below were
verified by running the code; the numbers refer to the 9 h results.

## 1. The script `generic_gabls1_scm-v2.jl`

**It does not run as delivered.**

1. *Parse error* in line 500: the string
   `"…Pkg.add(["Plots", "UnicodePlots"])…"` contains unescaped quotes. With that one fix it runs in 8 s.
2. `using DelimitedFiles` is unused and fails in an environment without that package.

**Deviations from the GABLS1 specification** (Beare et al. 2006, Cuxart et al. 2006: domain 400 m,
θ = 265 K up to 100 m, 0.01 K/m above, cooling 0.25 K/h, U_g = 8 m/s, f = 1.39e-4 s⁻¹, z₀ = 0.1 m,
initial TKE ``0.4 (1 - z/250)^3``):

3. Domain 800 m with Δz = 5 m (instead of 400 m), initial TKE with exponent 2 instead of 3. The
   effect on the 9 h result is small (u* 0.259 vs 0.262 m/s, h 165 vs 166 m).

**Energetics** (the central claim of the notes):

4. The θ equation carries the source ``(ε - P_b)/c_p``. With the column energy that the script
   itself prints, KE + TKE + IE + PE, the term ``-P_b/c_p`` counts the buoyancy conversion twice: the
   heat-flux divergence already raises the potential energy by ``-∫P_b`` (see
   [Model and energetics](@ref)). After 9 h the budget error is 818 J/m², 0.28 % of the surface heat
   input. Physically the effect is small here (θ changes by ≈1e-3 K), but the scheme is not
   conservative.
5. ``P_b`` is computed from θⁿ, not from the fluxes that actually change θ.
6. The "semi-implicit dissipation" divides the whole TKE source ``P_s + P_b - ε`` by
   ``1 + Δt ε/k``, so production is damped as well, and the dissipation that disappears from k is not
   the ε that heats θ. The "exact realized dissipation" of the note (Sect. 5) is not implemented.
7. The surface production uses ``|τ_0||u_{\rm mid}|`` instead of ``-u_{\rm mid}\cdot τ_0``
   (τ₀ is parallel to uⁿ, not to u_mid).

   Items 4–7 together give the residual shown in the energy figure of [GABLS1 results](@ref); the
   scheme `:consistent` removes all of them and closes the budget to round-off.

**Numerics**

8. Crank–Nicolson with lagged K produces 2Δz oscillations once ``K Δt/Δz^2 ≫ 1``: at Δz = 1.56 m,
   Δt = 10 s the stress profile oscillates below 50 m and the diagnosed boundary-layer depth jumps
   between 20 and 160 m.
9. The explicit surface stress is unstable for thin first layers: Δz = 0.78 m blows up after 8 steps.

**Closure**

10. The constants ``c_k = 0.4``, ``c_ε = 0.7`` violate the log-law condition ``c_k^3 = c_ε``
    (``k = u_*^2/\sqrt{c_k c_ε}``, ``K_m = c_k^{3/4} c_ε^{-1/4} κ z u_*``). Near the wall ``K_m`` is
    only 0.55 ``κ z u_*``, inconsistent with the Monin–Obukhov surface layer the model is coupled to.
    Consequence: no grid convergence; per halving of Δz, u* drops by ≈0.009 m/s and h by ≈5 m
    (12.5 m → 0.78 m: u* 0.272 → 0.237, h 171 → 151 m). With ``c_k^3 = c_ε`` the results converge
    (u* changes by 0.001 m/s per halving) — but the boundary layer becomes 225–260 m deep.
    The good agreement of the script with the LES ranges is therefore partly due to this inconsistency.
11. Stability enters twice — through the buoyancy length ``l_b`` and through
    ``f_{\rm stab} = 1/(1 + 4 Ri)`` — while ``K_h = K_m`` (``Pr_t = 1``).
12. Mixing length floor 0.1 m and TKE floor 1e-5 m²/s²: the floor adds 1.4 J/m² of energy in 9 h (counted in the budget).

**Output**

13. The script prints column energies but does not accumulate the boundary fluxes, so the claimed
    conservation is never checked. The CSV files contain fewer columns than described in the note
    (no K_m, K_h, l_m, P_s, P_b, ε, wind direction, jet, cumulative fluxes), and the figure has
    different panels from those described.

## 2. The note `generic_gabls1_scm-v3.tex`

The model description does not match the code:

| quantity | note | code |
|:--|:--|:--|
| asymptotic length ``λ`` | 40 m | 50 m |
| ``c_k`` | 0.10 | 0.4 |
| ``C_ε`` | 0.19 | 0.7 |
| ``l_{\min}`` | 0.5 m | 0.1 m |
| ``Pr_t`` | ``0.85 + 2 Ri`` | 1, plus ``f_{\rm stab}(Ri)`` on ``K_m`` |
| face TKE | harmonic mean | arithmetic mean |
| initial TKE | ``(1 - z/250)^3`` | ``(1 - z/250)^2`` |
| ``ψ_h`` | ``= ψ_m``, ``β = 4.8`` | ``β_h = 7.8`` |
| surface TKE | ``k_0 = u_*^2/\sqrt{c_μ}`` | zero flux |
| ``c_p`` | 1005 | 1004 |

The constants of the note (``c_k = 0.1, C_ε = 0.19``) violate ``c_k^3 = c_ε`` even more strongly.

* The energy functional ``∫ρ_0(\frac12|u|^2 + k + c_p θ)`` omits the potential energy; the remark that
  ``c_p θ`` "captures" it is incorrect (the correct density is ``c_p Π θ``). The "proof of exact interior
  energy conservation" is correct only for that functional, and it is exactly the step that makes the
  physical energy non-conservative (item 4).
* The LES values quoted for GABLS1 (u* 0.26–0.28 m/s, ⟨w′θ′⟩₀ −0.010 to −0.012 K m/s, h 160–190 m, jet
  ≈9.5 m/s at 150–180 m) could not be verified yet; the extended abstract of Beare et al. confirms the
  set-up but gives no numbers. They are used below only as an orientation.
* References to check: `Eldred2022` is cited here as a JAMES paper on GENERIC subgrid closures, in the
  other note as a QJRMS paper on moist approximations (same key, different papers); `Boville2000`
  refers to a 2003 paper; the title given for `Basu2012` could not be confirmed.

## 3. The note `generic_tke_geophysical_fluids-v3.tex`

* Sect. 4.2 contains a leftover draft: the first ``M_{\rm diss}`` is wrong, followed by
  "(Wait: let us balance ``T_k`` exact!)" inside an equation, and then a corrected matrix. The
  corrected ``M_{\rm diss}`` is fine (``M δE/δx = 0``, positive semi-definite).
* The limit ``T_k → ∞`` makes ``δ\tilde S/δK = 1/T_k → 0``, but ``M_{\rm diff}`` then needs
  ``T_k^{-1} ∝ k`` to recover down-gradient TKE diffusion — the two assumptions contradict each other.
* For ``M_{\rm buoy}`` the degeneracy ``M δE/δx = 0`` is not shown; the text resorts to an unspecified
  rescaling of the coefficients with ``T_k``.
* The entropy equation of the closed system has the source ``(ρε - P_b)/T``. As in the column model,
  the buoyancy flux is a reversible exchange between potential energy and TKE: the entropy source is
  ``ρε/T`` plus the production by the turbulent heat flux, not ``-P_b/T``.
* The Nambu part (Névir–Blender, Névir–Sommer) is a summary of known results and was not checked in
  detail.
