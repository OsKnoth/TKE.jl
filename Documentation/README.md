# Documentation

Two notes on the model of TKE.jl (LaTeX sources and PDFs):

* `generic_tke_compressible_atmosphere.tex` / `.pdf` — *Thermodynamic derivation of turbulent kinetic
  energy models in the GENERIC formalism: from continuum mechanics and open boundaries to the
  compressible moist atmospheric boundary layer*: turbulent entropy and temperature, turbulent pressure,
  the friction operators of shear production, cascade and TKE diffusion, boundaries and the dissipation
  rate, the compressible moist atmosphere with buoyancy production as pressure work of the turbulent
  drift, the boundary-layer column and the Boussinesq limit.
* `gabls1_scm.tex` / `.pdf` — *An energy-consistent compressible single-column TKE model for the GABLS1
  stable boundary layer*: the column of the theory for dry air in mass coordinates, k–ε and
  mixing-length closures, surface layer, the energy-conserving discretization, and the GABLS1 results
  (reference runs, energy budget, implicitness, time step, resolution, counter-gradient flux).

The figures and tables in `figures/` are produced by

    julia --project=examples Documentation/make_figures.jl

and the PDFs by `pdflatex` (twice) in this folder.
