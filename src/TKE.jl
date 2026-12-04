"""
    TKE

Single-column model with a prognostic turbulent kinetic energy (1.5-order closure) for the
GABLS1 stable boundary layer (Beare et al. 2006, Cuxart et al. 2006).

Two time-stepping schemes share the closure and the surface layer:

* `:v2`         – the original `generic_gabls1_scm-v2.jl`, reproduced operation by operation
                  (regression-tested against the original file);
* `:consistent` – the same closure with a discrete total-energy budget that closes to round-off:
                  shear and buoyancy production from the Crank–Nicolson midpoint fluxes, fully
                  implicit dissipation whose realized rate heats θ, no extra `-P_b/c_p` heating.
"""
module TKE

using LinearAlgebra
using Printf

export Params, gabls1, gabls1_v2, Grid, State, init_state, run_scm, step!,
       write_profiles, write_timeseries, summary_table

include("params.jl")
include("grid.jl")
include("surface.jl")
include("closure.jl")
include("solver.jl")
include("model.jl")
include("output.jl")

end
