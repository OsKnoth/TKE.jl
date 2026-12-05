# Outlook

## Comparison with the reference data

* GABLS1 LES ensemble (Beare et al. 2006): profiles averaged over hour 8–9 for grid lengths from
  12.5 m to 1 m, time series of u*, ⟨w′θ′⟩₀ and h; SCM results of Cuxart et al. (2006).
* A comparison routine: errors of wind speed, wind direction, θ, momentum and heat flux relative to
  the LES spread; the flux profiles are available in `r.flux`.

## Closure

* Calibration of the stability dependence of the log-law consistent closures against the LES:
  ``C_{ε3}`` in stable stratification (critical flux Richardson number), a Richardson-dependent
  ``Pr_t`` (equal for all scalars, as the GENERIC construction prefers), the buoyancy length.
* A coupled implicit step (Newton) for the local ε–k sources, for time steps beyond 10 s on fine
  grids.
* Consistency of the interior closure with the stable surface functions ``β_m = 4.8``,
  ``β_h = 7.8`` in the limit ``z/L → ∞``; surface layer for ``z_1 → z_0``.

## Moist column

The theory gives the moist column directly: moist entropy σ and total water ``q_t`` mixed with equal
diffusivities, the exact Rankine–Kirchhoff coefficients ``υ_σ``, ``υ_q`` and the buoyancy production
``P_b = -\mathbf v_d\cdot\nabla p`` with ``\mathbf v_d = υ_σ\mathbf J_σ + υ_q\mathbf j``, which conserves
energy exactly also in saturated air. Cases: GABLS2 (CASES-99 diurnal cycle), GABLS3 (Cabauw, with
radiation and land surface), GABLS4 (Dome C, very stable), stratocumulus with cloud-top cooling.

## Total turbulent energy

The turbulent potential energy ``E_p = \frac12 (g/θ)^2\, \overline{θ'^2}/N^2`` as a second
prognostic variable (Mauritsen et al. 2007; Zilitinkevich et al. 2007, 2013); its exchange with ``k``
is a further dissipative bracket whose force vanishes for the energy.

## Beyond the column

The column operator as the vertically implicit part of a TKE scheme in three-dimensional compressible
models, with the same discrete energy budget.
