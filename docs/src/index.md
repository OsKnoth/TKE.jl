# TKE.jl

A single-column model with a prognostic turbulent kinetic energy (1.5-order closure) for the
stable atmospheric boundary layer. The goal is a careful simulation of the GABLS1 case
(Beare et al. 2006, Cuxart et al. 2006): a quasi-steady stable boundary layer over Arctic sea
ice, 9 h, surface cooling of 0.25 K/h, geostrophic wind 8 m/s.

The package grew out of a Julia script and two LaTeX notes (`original/`):

* `generic_gabls1_scm-v2.jl` — the column model ("Nambu–GENERIC SCM"),
* `generic_gabls1_scm-v3.tex/.pdf` — GABLS literature review and model description,
* `generic_tke_geophysical_fluids-v3.tex/.pdf` — TKE, total energy and the GENERIC formalism.

What the package adds:

* the original model as scheme `:v2`, **bit-identical** to the original script (regression test);
* an energy-consistent scheme `:consistent` whose discrete total-energy budget closes to round-off,
  with backward-Euler diffusion and implicit surface fluxes, stable from Δz = 12.5 m to 0.4 m and
  for Δt up to 60 s;
* a review of the original material ([Review of the original material](@ref)),
  results for GABLS1 ([GABLS1 results](@ref)) and a work plan ([Proposals](@ref)).

## Quick start

```julia
using TKE
r = run_scm(gabls1())                 # GABLS1, 400 m, Δz = 6.25 m, Δt = 10 s, 9 h
TKE.summary_table(r)                  # last-hour means: u*, <w'θ'>₀, h, low-level jet, ...
write_profiles("profiles.csv", r)
write_timeseries("timeseries.csv", r)

run_scm(gabls1_v2())                  # the original script
run_scm(gabls1(nz = 256, c_k = 0.7^(1/3)))   # Δz = 1.5625 m, log-law consistent constants
```

The figures of these pages are produced by `examples/gabls1.jl`
(`julia --project=examples examples/gabls1.jl`, about 15 s).

## Status

| item | state |
|:--|:--|
| original script | runs after a one-line fix; reproduced exactly by `:v2` |
| energy budget | closed to ≈1e-11 of the surface heat input with `:consistent` (0.3 % error in `:v2`) |
| numerical robustness | CN ringing and the explicit surface flux instability removed |
| grid convergence | only with log-law consistent constants `c_k³ = c_ε` |
| agreement with LES | not yet assessed against the LES data; see [Proposals](@ref) |
