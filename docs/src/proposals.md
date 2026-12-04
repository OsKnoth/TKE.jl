# Outlook

Steps towards a convincing GABLS1 simulation and beyond.

## Comparison with the reference data

* GABLS1 LES ensemble (Beare et al. 2006): profiles averaged over hour 8–9 for grid lengths from
  12.5 m to 1 m, time series of u*, ⟨w′θ′⟩₀ and h; SCM results of Cuxart et al. (2006).
* A comparison routine: errors of wind speed, wind direction, θ, momentum and heat flux relative to
  the LES spread; the flux profiles are available in `r.flux`.

## Closure

* Constants satisfying ``c_k^3 = c_ε`` (e.g. ``c_k = 0.5477``, ``c_ε = 0.1643``, or
  Cuxart–Bougeault–Redelsperger / MYNN values), so that the surface layer matches Monin–Obukhov
  similarity and the result is grid independent.
* One stability correction instead of two (buoyancy length and ``f_{\rm stab}``), together with a
  turbulent Prandtl number ``Pr_t(Ri)``, calibrated against the LES.
* Consistency of the interior closure with the stable surface functions ``β_m = 4.8``, ``β_h = 7.8``
  in the limit ``z/L → ∞``.

## Total turbulent energy

The turbulent potential energy ``E_p = \frac12 (g/θ_0)^2\, \overline{θ'^2}/N^2`` as a second
prognostic variable (Mauritsen et al. 2007; Zilitinkevich et al. 2007, 2013). Its exchange with ``k``
is a further dissipative bracket whose force vanishes for the energy; in the discretization it is
handled like the buoyancy production now.

## Surface layer, grid and time integration

* Surface layer for ``z_1 → z_0`` (``z_1/z_0 = 3.9`` at Δz = 0.78 m): Monin–Obukhov profile with
  ``\log((z_1 + z_0)/z_0)`` or a fixed lowest level.
* Fully implicit surface fluxes including the stability dependence of ``C_m``, ``C_h``.
* Stretched vertical grids with the same discrete energy budget.
* Nonlinear implicit TKE (Picard or Newton on ``K(k)``); a positivity-preserving TKE update instead of
  the floor; a discrete entropy diagnostic.

## Beyond GABLS1

* GABLS2 (CASES-99 diurnal cycle), GABLS3 (Cabauw, with radiation and land surface), GABLS4
  (Dome C, very stable).
* Moist extension: phase changes as an energy-neutral bracket, moist mixing of total water and liquid
  water potential temperature (outlined in the GENERIC note).
* The column operator as the vertically implicit part of a TKE scheme in three-dimensional models.
