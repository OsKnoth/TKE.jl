"""
    TKE

Single-column model with a prognostic turbulent kinetic energy (1.5-order closure) for the
GABLS1 stable boundary layer (Beare et al. 2006, Cuxart et al. 2006).

The column physics conserves the total energy (kinetic + TKE + internal + potential) exactly in the
discretization: θ-weighted implicit diffusion, shear and buoyancy production from the fluxes of the
step, fully implicit dissipation whose realized rate heats θ, implicit bulk surface fluxes.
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
