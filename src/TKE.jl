"""
    TKE

Single-column model of the GABLS1 stable boundary layer (Beare et al. 2006, Cuxart et al. 2006)
derived from the GENERIC formulation of TKE closures for the compressible atmosphere.

The column is hydrostatic and compressible: layers of fixed mass, exact Exner function, heights
from hydrostatic balance. Turbulent mixing of θ conserves enthalpy at constant pressure; the
pressure work of the turbulent drift, `P_b = -v_d·∇p = (g/θ) ρ<w'θ'>`, moves energy between enthalpy
and TKE; shear production, dissipation and dissipative heating close the energy exactly in the
discretization. Closures: k–ε (default) or a 1.5-order mixing-length closure.
"""
module TKE

using LinearAlgebra
using Printf

export Params, gabls1, Grid, State, init_state, run_scm, step!,
       ZGrid, ZState, init_zstate, run_zscm, zstep!,
       MoistCase, MZState, bomex, bomex_params, gabls1_moist, init_mzstate, run_mzscm, mzstep!,
       dycoms_rf01, dycoms_params, soares, soares_params, gabls1_fog,
       write_profiles, write_timeseries, summary_table

include("params.jl")
include("grid.jl")
include("surface.jl")
include("closure.jl")
include("solver.jl")
include("model.jl")
include("zcolumn.jl")
include("moist.jl")
include("output.jl")

end
