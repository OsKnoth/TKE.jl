# TKE.jl

Physically and mathematically based TKE in weather models.

[![CI](https://github.com/OsKnoth/TKE.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OsKnoth/TKE.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://osknoth.github.io/TKE.jl/dev/)

Single-column model with a prognostic turbulent kinetic energy (1.5-order closure) for the stable
atmospheric boundary layer, aimed at the GABLS1 case (Beare et al. 2006, Cuxart et al. 2006).
The column physics conserves the total energy — kinetic energy, TKE, internal and potential energy —
exactly in the discretization: implicit vertical diffusion and surface fluxes, shear and buoyancy
production from the fluxes of the time step, fully implicit dissipation whose realized rate heats the
air. The discrete energy budget closes to round-off; the scheme is stable from Δz = 12.5 m to 0.4 m
and for time steps up to 60 s.

```julia
using TKE
r = run_scm(gabls1())                        # GABLS1: 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
TKE.summary_table(r)                         # last-hour means of u*, <w'θ'>₀, h, low-level jet
run_scm(gabls1(nz = 256, c_k = 0.7^(1/3)))   # Δz = 1.5625 m, log-law consistent constants
```

```
julia --project=. -e 'using Pkg; Pkg.test()'                # tests
julia --project=examples examples/gabls1.jl [outdir]        # GABLS1 run, CSV files and a figure
julia --project=examples Documentation/make_figures.jl      # all figures and tables of the notes
julia --project=docs docs/make.jl                           # documentation in docs/build
```

* `Documentation/` — two notes (LaTeX and PDF): *An energy-consistent single-column TKE model for the
  GABLS1 stable boundary layer* and *Turbulent kinetic energy, total energy and entropy: a GENERIC
  formulation of TKE closures*.
* Online documentation: https://osknoth.github.io/TKE.jl/dev/ — model and energetics, GABLS1
  results, outlook, API.
* `original/` — the script and notes the package started from (kept for reference).

## License

MIT, see [LICENSE](LICENSE).
