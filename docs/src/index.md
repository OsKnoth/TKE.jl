# TKE.jl

A single-column model with a prognostic turbulent kinetic energy (1.5-order closure) for the
stable atmospheric boundary layer, aimed at the GABLS1 case (Beare et al. 2006, Cuxart et al. 2006):
a quasi-steady stable boundary layer over Arctic sea ice, 9 h, surface cooling of 0.25 K/h,
geostrophic wind 8 m/s.

The model is built around the total energy of the column — resolved kinetic energy, TKE, internal and
potential energy. Every turbulent process only moves energy between these reservoirs, and the time
discretization keeps this exactly:

* θ-weighted implicit vertical diffusion (default backward Euler) with implicit bulk surface fluxes,
* shear and buoyancy production built from the fluxes of the time step,
* fully implicit dissipation whose realized rate heats the air by ``ε/(c_p Π)``.

The discrete energy budget closes to round-off (≈1e-11 of the surface heat input), and the scheme is
stable from Δz = 12.5 m to 0.4 m and for time steps up to 60 s.

## Notes

The theory and the GABLS1 results are written up in two notes (LaTeX sources in `Documentation/`):

* [An energy-consistent single-column TKE model for the GABLS1 stable boundary layer (PDF)](assets/gabls1_scm.pdf)
* [Turbulent kinetic energy, total energy and entropy: a GENERIC formulation of TKE closures (PDF)](assets/tke_generic.pdf)

## Quick start

```julia
using TKE
r = run_scm(gabls1())                 # GABLS1, 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
TKE.summary_table(r)                  # last-hour means: u*, <w'θ'>₀, h, low-level jet, ...
write_profiles("profiles.csv", r)
write_timeseries("timeseries.csv", r)

run_scm(gabls1(nz = 256, c_k = 0.7^(1/3)))   # Δz = 1.5625 m, log-law consistent constants
```

All parameters are keyword arguments of `gabls1` (see [`Params`](@ref)); `w_impl` and
`sfc_implicit` select the time stepping. `examples/gabls1.jl` runs the case and writes CSV files and a
figure; `Documentation/make_figures.jl` produces all figures of these pages.

Reference run, CSV: [profiles at 9 h](assets/gabls1_profiles.csv),
[time series](assets/gabls1_timeseries.csv).
