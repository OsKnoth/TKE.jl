"""Final profiles at the cell centres: wind, θ, TKE, mixing length and the TKE budget terms."""
function write_profiles(file::AbstractString, r)
    g, st, fl = r.g, r.state, r.flux
    open(file, "w") do io
        println(io, "z_m,u_ms,v_ms,speed_ms,theta_K,tke_m2s2,lm_m,Ps_m2s3,Pb_m2s3,eps_m2s3")
        for i in 1:g.nz
            @printf(io, "%.4f,%.8f,%.8f,%.8f,%.8f,%.8e,%.6f,%.8e,%.8e,%.8e\n", g.zc[i], st.u[i], st.v[i],
                    hypot(st.u[i], st.v[i]), st.theta[i], st.k[i], fl.lm[i], fl.Ps[i], fl.Pb[i], fl.eps[i])
        end
    end
    return file
end

"""Time series of surface fluxes, boundary-layer depth, low-level jet and the energy budget."""
function write_timeseries(file::AbstractString, r)
    keys_ = keys(first(r.ts))
    open(file, "w") do io
        println(io, join(keys_, ","))
        for row in r.ts
            println(io, join((@sprintf("%.10g", x) for x in values(row)), ","))
        end
    end
    return file
end

"""Averages over the last hour (as in Beare et al. 2006): u*, <w'θ'>0, h, jet speed and height, θ(z1)."""
function summary_table(r)
    t = r.ts[end].time_h
    rows = filter(x -> x.time_h > t - 1 + 1e-9, r.ts)
    m(f) = sum(getfield.(rows, f)) / length(rows)
    return (; ustar = m(:ustar), wth0 = m(:wth0), h = m(:h), llj = m(:llj), z_llj = m(:z_llj),
            theta1 = m(:theta1), turning = m(:turning),
            res_rel = r.ts[end].res / abs(r.ts[end].Q))
end
