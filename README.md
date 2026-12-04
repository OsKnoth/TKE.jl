# TKE.jl

Physically and mathematically based TKE in weather models.

[![CI](https://github.com/OsKnoth/TKE.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OsKnoth/TKE.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://osknoth.github.io/TKE.jl/dev/)

Single-column model with a prognostic turbulent kinetic energy (1.5-order closure) for the stable
atmospheric boundary layer, aimed at the GABLS1 case (Beare et al. 2006, Cuxart et al. 2006).

* scheme `:v2` — the original script `original/generic_gabls1_scm-v2.jl`, reproduced bit for bit;
* scheme `:consistent` — the same closure with a discrete total-energy budget
  (kinetic + TKE + internal + potential energy) that closes to round-off, backward-Euler diffusion and
  implicit surface fluxes; stable from Δz = 12.5 m to 0.4 m and Δt up to 60 s.

```julia
using TKE
r = run_scm(gabls1())          # GABLS1: 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
TKE.summary_table(r)           # last-hour means of u*, <w'θ'>₀, h, low-level jet
run_scm(gabls1_v2())           # the original script
```

```
julia --project=. -e 'using Pkg; Pkg.test()'             # tests (incl. regression against the original)
julia --project=examples examples/gabls1.jl              # GABLS1 runs, figures and tables in docs/src/assets
julia --project=docs docs/make.jl                        # documentation in docs/build (online: https://osknoth.github.io/TKE.jl/dev/)
```

The documentation contains the model and its energetics, a review of the original script and notes,
the GABLS1 results (schemes, energy budget, resolution and closure constants) and proposals for the
next steps.

`original/` holds the material the package started from: the script `generic_gabls1_scm-v2.jl` and the
notes `generic_gabls1_scm-v3` (GABLS literature and model) and `generic_tke_geophysical_fluids-v3`
(TKE, total energy and the GENERIC formalism), LaTeX sources and PDFs.

## License

MIT, see [LICENSE](LICENSE).
