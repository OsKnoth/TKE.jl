# TKE.jl

A single-column model of the stable atmospheric boundary layer derived from a GENERIC formulation of
TKE closures for the compressible atmosphere, aimed at the GABLS1 case (Beare et al. 2006,
Cuxart et al. 2006): a quasi-steady stable boundary layer over Arctic sea ice, 9 h, surface cooling
of 0.25 K/h, geostrophic wind 8 m/s.

The column is hydrostatic and compressible — layers of fixed mass, exact Exner function, heights from
hydrostatic balance — and is built around its total energy: resolved kinetic energy, TKE, internal and
potential energy. Every turbulent process only moves energy between these reservoirs, and the time
discretization keeps this exactly:

* enthalpy-conserving mixing of θ at constant pressure; the pressure work of the turbulent drift,
  ``P_b = -\mathbf v_d\cdot\nabla p = (g/θ)\,ρ\langle w'θ'\rangle``, moves energy between enthalpy
  and TKE, with the local θ and no reference state;
* θ-weighted implicit vertical diffusion (default backward Euler) with surface fluxes linearized with their full Jacobian;
* shear and buoyancy production built from the fluxes of the time step;
* fully implicit dissipation whose realized rate heats the air by ``ε/(c_p Π)``.

The discrete energy budget closes to round-off (≈1e-11 of the surface heat input). The default
closure is k–ε with Monin–Obukhov conditions at the first level, grid independent from
Δz = 12.5 m to 0.78 m; a 1.5-order mixing-length closure is available for comparison.

## Notes

LaTeX sources and PDFs in `Documentation/`:

* [Thermodynamic derivation of TKE models in the GENERIC formalism: from continuum mechanics and open boundaries to the compressible moist atmospheric boundary layer (PDF)](assets/generic_tke_compressible_atmosphere.pdf) — the theory
* [An energy-consistent compressible single-column TKE model for the GABLS1 stable boundary layer (PDF)](assets/gabls1_scm.pdf) — the column model, its discretization and the GABLS1 results

## Quick start

```julia
using TKE
r = run_scm(gabls1())                 # GABLS1, k–ε, 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
TKE.summary_table(r)                  # last-hour means: u*, <w'θ'>₀, h, low-level jet, ...
write_profiles("profiles.csv", r)
write_timeseries("timeseries.csv", r)

run_scm(gabls1(closure = :mixing_length))   # 1.5-order mixing-length closure
run_scm(gabls1(nz = 256))                   # Δz = 1.5625 m
```

All parameters are keyword arguments of `gabls1` (see [`Params`](@ref)); `closure` selects the
closure, `w_impl` the implicitness, `sfc_implicit` the surface fluxes (`:jacobian`, `:frozen`, `:explicit`), `c_S` the turbulent-entropy constant of the
counter-gradient term. `examples/gabls1.jl` runs the case and writes CSV files and a figure;
`Documentation/make_figures.jl` produces all figures of these pages.

Reference run (k–ε), CSV: [profiles at 9 h](assets/gabls1_profiles.csv),
[time series](assets/gabls1_timeseries.csv).
