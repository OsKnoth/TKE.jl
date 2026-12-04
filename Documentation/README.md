# Documentation

Two notes on the model of TKE.jl (LaTeX sources and PDFs):

* `gabls1_scm.tex` / `.pdf` — *An energy-consistent single-column TKE model for the GABLS1 stable
  boundary layer*: GABLS background, column model with its energy and entropy structure, closure,
  surface layer, the energy-conserving discretization, and the GABLS1 results (reference run, energy
  budget, implicitness, time step, resolution and closure constants).
* `tke_generic.tex` / `.pdf` — *Turbulent kinetic energy, total energy and entropy: a metriplectic
  (GENERIC) formulation of TKE closures*: TKE and total energy, Hamiltonian and Nambu form, the
  dissipative brackets of shear production, dissipation, heat mixing with buoyancy exchange and TKE
  transport, the closed dry equations, the Boussinesq column and the moist extension.

The figures and tables in `figures/` are produced by

    julia --project=examples Documentation/make_figures.jl

and the PDFs by `pdflatex` (twice) in this folder.
