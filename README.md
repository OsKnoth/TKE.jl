# TKE.jl

Physically and mathematically based TKE in weather models.

[![CI](https://github.com/OsKnoth/TKE.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OsKnoth/TKE.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://osknoth.github.io/TKE.jl/dev/)

Single-column model of the stable atmospheric boundary layer derived from a GENERIC formulation of
TKE closures for the compressible atmosphere, aimed at the GABLS1 case (Beare et al. 2006,
Cuxart et al. 2006). The column is hydrostatic and compressible (layers of fixed mass, exact Exner
function). Turbulent mixing of θ conserves enthalpy at constant pressure, and the pressure work of the
turbulent drift, `P_b = -v_d·∇p = (g/θ) ρ<w'θ'>`, moves energy between enthalpy and TKE without a
reference state. The discretization conserves the total energy — kinetic energy, TKE, internal and
potential energy — to round-off: implicit vertical diffusion, surface fluxes linearized with their full Jacobian, shear and buoyancy
production from the fluxes of the time step, fully implicit dissipation whose realized rate heats the
air. Default closure k–ε with Monin–Obukhov conditions at the first level (grid independent from
Δz = 12.5 m to 0.78 m); a 1.5-order mixing-length closure is available.

```julia
using TKE
r = run_scm(gabls1())                        # GABLS1, k–ε: 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
TKE.summary_table(r)                         # last-hour means of u*, <w'θ'>₀, h, low-level jet
run_scm(gabls1(closure = :mixing_length))    # 1.5-order mixing-length closure
run_zscm(gabls1())                           # compressible column on fixed heights (see below)
run_mzscm(bomex_params(), bomex())           # moist column (ρ, ρ_v, ρ_c, ρe), BOMEX
run_mzscm(dycoms_params(), dycoms_rf01())    # stratocumulus with longwave radiation
run_mzscm(soares_params(), soares())         # convective boundary layer (EDMF)
run_mzscm(gabls1(sfc_implicit = :explicit), gabls1_fog())   # radiation fog
```

A second model, `run_zscm`, is the vertical column of a fully compressible 3D finite-volume model
(ρ, X = ρθ, momenta, W = ρw on the faces, Exner pressure, rigid lid; as the cut-cell model CutKA):
implicit vertical acoustics by an off-centred midpoint rule with the secant Exner function, the same
GENERIC physics at constant volume, and the same round-off energy budget; the damped acoustic energy
heats the air. It agrees with the mass-coordinate model to 0.2 % in u* and ⟨w'θ'⟩₀. Its moist version, `run_mzscm`,
carries ρ, ρ_v, ρ_c and the internal energy ρe (Rankine–Kirchhoff air, Fischer–Burmeister condensation
without saturation adjustment, GENERIC mixing of moist entropy and water with P_b = -v_d·∇p) and
conserves energy, water and mass to round-off in BOMEX. An optional EDMF updraft (default in `bomex()`) and a
cloud-top downdraft driven by the radiative cooling (default in `dycoms_rf01()`) are GENERIC exchanges:
the cells mix isobarically with exchanged parcels at exact enthalpies, which produces entropy, and the
buoyancy work goes partly (c_pk = 0.15) to the TKE and is otherwise dissipated in the plumes. Every
process has its place in the GENERIC structure, and the column entropy budget (surface, forcing,
dynamics, productions of eddy diffusion, mass flux, dissipation, subgrid variance and condensation) is
recorded; all productions are non-negative in every step. The environment has a subgrid cloud fraction
(skewed gamma distribution of the saturation deficit with prognostic variance, whose entropy is part of
the entropy functional)
and the updraft a cloud-base detrainment peak. One
parameter set (a_u = 0.065, c_pk = 0.15, det_cb = 0.2, c_sgs = 0.5) gives BOMEX shallow cumulus (total LWP
7.4 g/m², maximum cover 0.20) and keeps the DYCOMS-II stratocumulus deck (LWP 38–59 g/m², entrainment 4.9 mm/s). An alternative updraft
closure after the CliMA extended EDMF (`mf_closure = :clima`: buoyancy- and humidity-dependent
entrainment/detrainment, turbulent exchange, variable area, pressure drag) uses the same GENERIC exchange
(BOMEX cover 0.15, DYCOMS LWP 61–89 g/m², entrainment 3.1 mm/s); `mf_closure = :clima_prog` makes that
updraft prognostic (mass, entropy, water and vertical velocity per cell, its kinetic energy and entropy in
the GENERIC functionals).

```
julia --project=. -e 'using Pkg; Pkg.test()'                # tests
julia --project=examples examples/gabls1.jl [outdir] [keps|mixing_length]   # CSV files and a figure
julia --project=examples Documentation/make_figures.jl      # all figures and tables of the notes
julia --project=docs docs/make.jl                           # documentation in docs/build
```

* `Documentation/` — two notes (LaTeX and PDF): *Thermodynamic derivation of turbulent kinetic energy
  models in the GENERIC formalism* (the theory, from continuum mechanics to the compressible moist
  atmospheric boundary layer) and *An energy-consistent compressible single-column TKE model for the
  GABLS1 stable boundary layer*.
* Online documentation: https://osknoth.github.io/TKE.jl/dev/ — model and energetics, GABLS1
  results, outlook, API.

## License

MIT, see [LICENSE](LICENSE).
