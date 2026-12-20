using TKE
using Test
using LinearAlgebra

@testset "TKE.jl" begin
    @testset "tridiagonal solver" begin
        n = 17
        a, b, c = -rand(n), 3 .+ rand(n), -rand(n)
        d = rand(n)
        A = Tridiagonal(a[2:end], b, c[1:end-1])
        x = zeros(n)
        TKE.solve_tridiagonal!(x, a, b, c, d)
        @test x ≈ A \ d
    end

    @testset "Coriolis rotation" begin
        p = gabls1()
        g = Grid(p)
        st = init_state(p, g)
        st.u .= p.Ug .+ randn(g.nz)
        st.v .= randn(g.nz)
        a0 = hypot.(st.u .- p.Ug, st.v .- p.Vg)
        TKE.coriolis!(p, st, 1234.5)
        @test hypot.(st.u .- p.Ug, st.v .- p.Vg) ≈ a0
    end

    @testset "diffusion conserves the mass-weighted column integral" begin
        n = 40
        phi = rand(n)
        m = 5 .+ rand(n)
        D = [0.0; rand(n - 1); 0.0]
        s0 = sum(m .* phi)
        for w in (0.5, 1.0)
            TKE.diffusion_step!(phi, m, D, 0.0, zeros(n), 50.0; w)
            @test sum(m .* phi) ≈ s0 rtol = 1e-14
        end
    end

    @testset "surface-flux Jacobian" begin
        p = gabls1()
        g = Grid(p)
        z1 = g.zc[1]
        for (u1, th1) in ((5.0, 264.0), (3.0, 264.5), (8.0, 265.2))
            sj = TKE.surface_jacobian(p, g, u1, 0.7, th1, 263.0)
            # stable: θ₁ > θ_s; the derivative differs from the frozen coefficient -C_h
            Ch = -sj.wth0 / (th1 - 263.0)
            h = 1e-3
            fd = (TKE.most_fluxes(p, z1, u1, 0.7, th1 + h, 263.0)[5] - TKE.most_fluxes(p, z1, u1, 0.7, th1 - h, 263.0)[5]) / 2h
            @test sj.Jth ≈ fd rtol = 1e-4
            @test sj.Jth > -Ch                      # stability weakens the response of the heat flux
            @test sj.Jxx < 0
        end
    end

    @testset "hydrostatic column" begin
        p = gabls1()
        g = Grid(p)
        st = init_state(p, g)
        @test sum(g.m) * p.g ≈ g.pf[1] - g.pf[end]
        @test g.zf[end] ≈ p.H rtol = 1e-3
        e = TKE.energy(p, g, st)
        @test abs(e.H - (e.IE + e.PE + e.PW)) < 1e-7 * e.H     # enthalpy = internal + potential + p_top z_top
    end

    @testset "the discrete energy budget closes" begin
        for closure in (:keps, :mixing_length),
            kw in ((w_impl = 0.5, sfc_implicit = :explicit), (w_impl = 1.0, sfc_implicit = :explicit),
                   (w_impl = 1.0, sfc_implicit = :jacobian), (w_impl = 0.5, sfc_implicit = :jacobian),
                   (w_impl = 1.0, sfc_implicit = :frozen))
            r = run_scm(gabls1(; closure, t_end = 2 * 3600.0, kw...); verbose = false)
            @test abs(r.ts[end].res) < 1e-9 * abs(r.ts[end].Q)
        end
        r = run_scm(gabls1(; c_S = 1e-6, t_end = 3600.0); verbose = false)   # counter-gradient flux
        @test abs(r.ts[end].res) < 1e-9 * abs(r.ts[end].Q)
    end

    @testset "z column: equation of state and secant Exner function" begin
        p = gabls1()
        X = 320.0
        @test TKE.X_of_exner(p, TKE.exner_X(p, X)) ≈ X rtol = 1e-14
        @test TKE.X_of_ie(p, TKE.ie_X(p, X)) ≈ X rtol = 1e-14
        @test TKE.exner_secant(p, X, X) ≈ TKE.exner_X(p, X) rtol = 1e-15
        γ = p.cp / (p.cp - p.Rd)
        for d in (1e-10, 1e-6, 1e-2, 3.0)
            Xb = X + d
            # reference in extended precision (the difference of ρe_int cancels in Float64)
            ieb(x) = (big(p.cp) - p.Rd) / p.Rd * p.p00 * (p.Rd * big(x) / p.p00)^(big(p.cp) / (big(p.cp) - p.Rd))
            ref = Float64((ieb(Xb) - ieb(X)) / (p.cp * (big(Xb) - big(X))))
            @test TKE.exner_secant(p, X, Xb) ≈ ref rtol = 1e-14
        end
    end

    @testset "z column: hydrostatic rest state" begin
        p = gabls1()
        g = ZGrid(p)
        st = init_zstate(p, g)
        e0 = TKE.energy(p, g, st)
        for _ in 1:20
            TKE.dynamics!(p, g, st)
        end
        @test maximum(abs, st.W) < 1e-10
        @test abs(TKE.energy(p, g, st).E - e0.E) < 1e-14 * e0.E
        @test p.p00 * TKE.surface_exner(p, g, init_zstate(p, g))^(p.cp / p.Rd) ≈ p.p_s rtol = 1e-14
    end

    @testset "z column: kinetic-energy conserving transport" begin
        n = 30
        u = randn(n)
        m0 = 5 .+ rand(n)
        F = [0.0; 0.3 .* randn(n - 1); 0.0]
        dt = 2.0
        m1 = [m0[i] - dt * (F[i+1] - F[i]) for i in 1:n]
        mom0, ke0 = sum(m0 .* u), sum(m0 .* u .^ 2) / 2
        TKE.transport_ke!(u, m0, m1, F, dt)
        @test sum(m1 .* u) ≈ mom0 rtol = 1e-13
        @test sum(m1 .* u .^ 2) / 2 ≈ ke0 rtol = 1e-13
    end

    @testset "z column: acoustic adjustment without a 2Δt mode" begin
        p = gabls1(; nz = 128, t_end = 3600.0)
        g = ZGrid(p)
        st = init_zstate(p, g)
        st.theta[1:8] .-= 0.5                       # cooling at constant volume
        st.X .= st.rho .* st.theta
        ps = Float64[]
        for _ in 1:200
            TKE.dynamics!(p, g, st)
            push!(ps, TKE.pressure_X(p, st.X[1]))
        end
        # no persistent alternation: the step-to-step changes decay to round-off
        @test abs(ps[end] - ps[end-1]) < 1e-6
        @test abs(ps[end] - ps[end-1]) < 1e-6 * abs(ps[11] - ps[10])
        @test maximum(abs, st.W) < 1e-8
    end

    @testset "z column: energy budget and agreement with the mass coordinates" begin
        for closure in (:keps, :mixing_length),
            kw in ((w_impl = 1.0, sfc_implicit = :jacobian), (w_impl = 0.5, sfc_implicit = :explicit))
            r = run_zscm(gabls1(; closure, t_end = 2 * 3600.0, kw...); verbose = false)
            @test abs(r.ts[end].res) < 1e-9 * abs(r.ts[end].Q)
            @test r.ts[end].wmax < 1e-3
        end
        p = gabls1(; t_end = 3 * 3600.0)
        rz = run_zscm(p; verbose = false)
        rm = run_scm(p; verbose = false)
        @test rz.ts[end].ustar ≈ rm.ts[end].ustar rtol = 0.01
        @test rz.ts[end].wth0 ≈ rm.ts[end].wth0 rtol = 0.01
        @test rz.ts[end].h ≈ rm.ts[end].h rtol = 0.02
    end

    @testset "moist z column: thermodynamics" begin
        p = bomex_params()
        mc = bomex()
        T, ρd, ρv, ρc = 290.0, 1.1, 0.015, 0.001
        E = TKE.ie_moist(p, mc, T, ρd, ρv, ρc)
        @test TKE.temperature(p, mc, ρd, ρv, ρc, E) ≈ T rtol = 1e-14
        s = TKE.entropy_density(p, mc, T, ρd, ρv, ρc)
        @test TKE.temperature_of_entropy(p, mc, s, ρd, ρv, ρc, 280.0) ≈ T rtol = 1e-12
        # Clausius–Clapeyron: d ln e_s/dT = L/(R_v T²)
        L = mc.L0 + (mc.cpv - mc.cl) * (T - mc.T0)
        h = 1e-3
        @test (log(TKE.esat(mc, T + h)) - log(TKE.esat(mc, T - h))) / 2h ≈ L / (mc.Rv * T^2) rtol = 1e-7
        # chemical equilibrium at saturation: μ_v = μ_l when e = e_s
        ρvs = TKE.esat(mc, T) / (mc.Rv * T)
        c = TKE.mixing_coefficients(p, mc, ρd + ρvs + ρc, ρvs, ρc, TKE.ie_moist(p, mc, T, ρd, ρvs, ρc))
        @test abs(c.Δμv - c.Δμc) < 1e-8 * abs(c.Δμv)
        # υ_σ = (∂υ/∂σ) at fixed p and composition
        @test c.υσ ≈ 1 / ((ρd + ρvs + ρc) * c.cpm)
        # condensation: relaxes towards saturation, conserves water and E
        r = TKE.condense(p, mc, ρd + 1.2ρvs, 1.2ρvs, 0.0, TKE.ie_moist(p, mc, T, ρd, 1.2ρvs, 0.0), 1e4)
        @test r.ρc > 0
        @test r.ρv + r.ρc ≈ 1.2ρvs
        Tn = TKE.temperature(p, mc, ρd, r.ρv, r.ρc, TKE.ie_moist(p, mc, T, ρd, 1.2ρvs, 0.0))
        @test Tn > T                                              # latent heating
        @test r.ρv ≈ TKE.esat(mc, Tn) / (mc.Rv * Tn) rtol = 1e-3   # near saturation for Δt ≫ τ
    end

    @testset "moist z column: rest state and dry limit" begin
        p = bomex_params()
        mc = bomex()
        g = ZGrid(p)
        st = init_mzstate(p, mc, g)
        e0 = TKE.energy(p, mc, g, st)
        for _ in 1:5
            TKE.mdynamics!(p, mc, g, st)
        end
        @test maximum(abs, st.W) < 1e-10
        @test abs(TKE.energy(p, mc, g, st).E - e0.E) < 1e-14 * abs(e0.E)
        pg = gabls1(; sfc_implicit = :explicit, t_end = 3 * 3600.0)
        rm = run_mzscm(pg, gabls1_moist(pg); verbose = false)
        rz = run_zscm(pg; verbose = false)
        @test rm.ts[end].ustar ≈ rz.ts[end].ustar rtol = 1e-3
        @test rm.ts[end].h ≈ rz.ts[end].h rtol = 1e-3
        @test abs(rm.ts[end].res) < 1e-11 * abs(rm.ts[end].Q)
    end

    @testset "moist z column: BOMEX energy, water and mass budgets" begin
        r = run_mzscm(bomex_params(; t_end = 2 * 3600.0), bomex(); verbose = false)
        a = r.ts[end]
        @test abs(a.res) < 1e-11 * abs(a.Q)
        @test abs(a.resw) < 1e-11 * a.Wt
        @test abs(a.dM) < 1e-12 * sum(r.state.rho .* r.g.dz)
        @test a.lwp + a.lwp_u > 0
        @test a.wmax < 1e-3
        r = run_mzscm(bomex_params(; t_end = 2 * 3600.0), bomex(; edmf = false); verbose = false)
        @test abs(r.ts[end].res) < 1e-11 * abs(r.ts[end].Q)
        @test r.ts[end].lwp > 0
        # large-scale forcing: radiative cooling and moisture sink add (the sink must not discard the cooling)
        pf = bomex_params(; t_end = 600.0)
        gf = ZGrid(pf)
        Fx(mc) = TKE.mirreversible!(pf, mc, gf, init_mzstate(pf, mc, gf)).Fext
        rad = z -> -2.315e-5
        dq = z -> z <= 300 ? -1.2e-8 : 0.0
        Fr = Fx(bomex(; edmf = false, w_ls = z -> 0.0, dqdt_ls = z -> 0.0, dthdt_rad = rad))
        Fq = Fx(bomex(; edmf = false, w_ls = z -> 0.0, dqdt_ls = dq, dthdt_rad = z -> 0.0))
        Fb = Fx(bomex(; edmf = false, w_ls = z -> 0.0, dqdt_ls = dq, dthdt_rad = rad))
        @test Fr < 0
        @test abs(Fb - Fr - Fq) < 1e-3 * abs(Fr)
    end

    @testset "moist z column: EDMF updraft" begin
        p = bomex_params()
        mc = bomex()
        # entropy at fixed pressure and its inverse; parcel condensation conserves enthalpy and water
        T, qv, qc, pr = 291.0, 0.016, 0.0005, 9.0e4
        σ = TKE.sigma_p(p, mc, T, 1 - qv - qc, qv, qc, pr)
        @test TKE.T_of_sigma(p, mc, σ, 1 - qv - qc, qv, qc, pr) ≈ T rtol = 1e-13
        qt = 0.02
        r = TKE.plume_condense(p, mc, T, qt, 0.0, pr, 1e4)
        h(T, qv, qc) = (1 - qt) * p.cp * (T - mc.T0) + qv * (mc.L0 + mc.cpv * (T - mc.T0)) + qc * mc.cl * (T - mc.T0)
        @test h(r.T, r.qv, r.qc) ≈ h(T, qt, 0.0) rtol = 1e-12
        @test r.qc > 0 && r.qv + r.qc ≈ qt
        # BOMEX: a cumulus layer with small cover above the subcloud layer, budgets to round-off
        res = run_mzscm(bomex_params(; t_end = 3 * 3600.0), mc; verbose = false)
        a = res.ts[end]
        @test abs(a.res) < 1e-11 * abs(a.Q)
        @test abs(a.resw) < 1e-11 * a.Wt
        @test a.lwp < 1e-2                                  # no deck: updraft and partial environment cloud
        @test 1000 < a.ctop < 2200
        @test a.lwp_u > 0
        # stable stratification: no plumes even when switched on, the dry limit is unchanged
        pg = gabls1(; sfc_implicit = :explicit, t_end = 1800.0)
        rg0 = run_mzscm(pg, gabls1_moist(pg); verbose = false)
        rg = run_mzscm(pg, gabls1_moist(pg; edmf = true, downdraft = true); verbose = false)
        @test rg.ts[end].Mmax == 0 && rg.ts[end].Mdmin == 0
        @test rg.ts[end].ustar == rg0.ts[end].ustar && rg.ts[end].h == rg0.ts[end].h
    end

    @testset "moist z column: GENERIC exchanges and entropy budget" begin
        p = bomex_params(; t_end = 3600.0)
        r = run_mzscm(p, bomex(); verbose = false)
        a = r.ts[end]
        # column entropy: surface input + external change + dynamics + productions, each production ≥ 0 in every step
        # (entropy functional with the subgrid variance, Π_sv: dissipation of the variance)
        @test abs(a.dS - (a.Ssfc + a.Sext + a.Sdyn + a.Pi_ed + a.Pi_mf + a.Pi_diss + a.Pi_sv + a.Pi_cond)) < 1e-6 * abs(a.Ssfc)
        @test a.Pimf_min >= 0 && a.Pied_min >= 0 && a.Pisv_min >= 0 && a.Picond_min >= -1e-6
        @test a.Pi_mf > 0 && a.Pi_diss > 0 && a.Pi_cond >= 0
        @test a.nu_mf < 0.2                                 # cells stay convex mixtures
        # the exchange is energy-exact: enthalpy of the cells + buoyancy work to the TKE = 0
        st = copy(r.state)
        d = TKE.mzstep!(p, r.mc, r.g, st)
        m = st.rho .* r.g.dz
        @test abs(sum(d.mf.dH) + sum(d.mf.Pb .* m)) < 1e-10 * sum(abs, d.mf.dH)
        @test sum(d.mf.Pb .* m) > 0                         # net buoyancy work of the updraft
        @test sum(d.up.ent) + d.up.src.M0 ≈ sum(d.up.det)   # plume mass: entrained = detrained
        # the earlier face-flux form (comparison) is energy-exact as well
        rf = run_mzscm(p, bomex(mf_form = :flux); verbose = false)
        @test abs(rf.ts[end].res) < 1e-11 * abs(rf.ts[end].Q)
        # stable cases: the plumes stay off, fog unchanged
        pg = gabls1(; sfc_implicit = :explicit, t_end = 3600.0)
        f0 = run_mzscm(pg, gabls1_fog(pg; rh = 0.98); verbose = false)
        f1 = run_mzscm(pg, gabls1_fog(pg; rh = 0.98, edmf = true, downdraft = true); verbose = false)
        @test f1.ts[end].Mmax == 0 && f1.ts[end].lwp == f0.ts[end].lwp
        @test f1.ts[end].Pi_cond >= 0
    end

    @testset "moist z column: CliMA-like updraft closure" begin
        p = bomex_params(; t_end = 3600.0)
        r = run_mzscm(p, bomex(mf_closure = :clima); verbose = false)
        a = r.ts[end]
        @test abs(a.res) < 1e-11 * abs(a.Q) && abs(a.resw) < 1e-11 * a.Wt
        @test abs(a.dS - (a.Ssfc + a.Sext + a.Sdyn + a.Pi_ed + a.Pi_mf + a.Pi_diss + a.Pi_sv + a.Pi_cond)) < 1e-6 * abs(a.Ssfc)
        @test a.Pimf_min >= 0 && a.Pied_min >= 0 && a.Pisv_min >= 0 && a.Picond_min >= -1e-6
        st = copy(r.state)
        d = TKE.mzstep!(p, r.mc, r.g, st)
        up = d.up
        @test maximum(up.M) > 0 && all(>=(0), up.ent) && all(>=(0), up.det)
        @test sum(up.ent) + up.src.M0 ≈ sum(up.det)                   # entrained + start = detrained
        fa = findall(>(0), up.M)
        @test maximum(up.au[fa]) - minimum(up.au[fa]) > 0.005         # the area varies with height
        @test all(<=(r.mc.a_max + 1e-12), up.au)
        # the earlier closure is unchanged and still the default
        @test bomex().mf_closure === :siebesma
    end

    @testset "moist z column: prognostic CliMA-like updraft" begin
        p = bomex_params(; t_end = 3600.0)
        r = run_mzscm(p, bomex(mf_closure = :clima_prog, a_s = 0.05); verbose = false)
        a = r.ts[end]
        st = r.state
        # energy (with the updraft kinetic energy) and water exact, entropy budget closed, productions ≥ 0
        @test abs(a.res) < 1e-11 * abs(a.Q) && abs(a.resw) < 1e-11 * a.Wt
        @test abs(a.dS - (a.Ssfc + a.Sext + a.Sdyn + a.Pi_ed + a.Pi_mf + a.Pi_diss + a.Pi_sv + a.Pi_cond)) < 1e-6 * abs(a.Ssfc)
        @test a.Pimf_min >= 0 && a.Pied_min >= 0 && a.Pisv_min >= 0 && a.Picond_min >= -1e-6
        e = TKE.energy(p, r.mc, r.g, st)
        @test e.KEu > 0 && sum(st.mu) > 0
        m = st.rho .* r.g.dz
        @test all(>=(0), st.mu) && all(st.mu .<= r.mc.a_max .* m)
        @test maximum(st.qcu) > 0 && a.lwp_u > 0                       # cloudy updraft
        # moist-adiabatic displacement: σ and q_t conserved, saturated after condensation
        mc = r.mc
        T0, P0, P1 = 293.0, 9.5e4, 9.3e4
        qv0 = 0.999 * TKE.esat(mc, T0) * p.Rd / (mc.Rv * P0)
        σ0 = TKE.sigma_p(p, mc, T0, 1 - qv0, qv0, 0.0, P0)
        d = TKE.displace_up(p, mc, σ0, qv0, 0.0, P1)
        T1 = TKE.T_of_h(p, mc, d.h, d.qv, d.qc)
        @test d.qc > 0 && d.qv + d.qc ≈ qv0
        @test TKE.sigma_p(p, mc, T1, 1 - qv0, d.qv, d.qc, P1) ≈ σ0 rtol = 1e-9
    end

    @testset "moist z column: subgrid cloud fraction" begin
        @test TKE.erfc_approx(0.5) ≈ 0.4795001222 atol = 2e-7
        @test TKE.gauss_cloud(1e-3, 1e-12).qc ≈ 1e-3 && TKE.gauss_cloud(-1e-3, 1e-12).qc == 0
        g0 = TKE.gauss_cloud(0.0, 1e-4)
        @test g0.C ≈ 0.5 atol = 1e-6
        @test g0.qc ≈ 1e-4 / sqrt(2π) rtol = 1e-6
        r = run_mzscm(bomex_params(; t_end = 3600.0), bomex(sgs_cloud = true, det_cb = 0.3); verbose = false)
        a = r.ts[end]
        @test abs(a.res) < 1e-11 * abs(a.Q)
        @test abs(a.resw) < 1e-11 * a.Wt
        @test a.Pimf_min >= 0 && a.Pi_cond > 0 && a.Pisv_min >= 0 && a.Picond_min >= -1e-6
        @test abs(a.dS - (a.Ssfc + a.Sext + a.Sdyn + a.Pi_ed + a.Pi_mf + a.Pi_diss + a.Pi_sv + a.Pi_cond)) < 1e-6 * abs(a.Ssfc)
        @test 0 < a.cover < 1                               # partial cloud instead of a saturated layer
        @test all(>=(0), r.state.sv) && maximum(r.state.sv) > 0   # prognostic variance
        r0 = run_mzscm(bomex_params(; t_end = 600.0), bomex(sgs_cloud = false); verbose = false)
        @test all(iszero, r0.state.sv)                      # no variance without the scheme
        @test TKE.variance_entropy(r0.p, r0.mc, r0.g, r0.state) == 0
        # entropy of the variance: v(z) = Var(min(y, z)) of y ~ N(0, 1), ΔS = -ρ G σ² v/2 < 0, maximal
        # over the condensate at the Gaussian q_c*
        @test TKE.clipped_variance(12.0) ≈ 1 && TKE.clipped_variance(-12.0) < 1e-20
        @test TKE.clipped_variance(0.0) ≈ 0.3408451 atol = 1e-6
        Q = TKE.condensate_shift(0.1)
        @test TKE.gauss_cloud(Q, 1.0).qc ≈ 0.1 rtol = 1e-10
        p, mc = bomex_params(), bomex()
        T, ρ = 290.0, 1.1
        ρv = TKE.esat(mc, T) / (mc.Rv * T)
        E = TKE.ie_moist(p, mc, T, ρ - ρv, ρv, 0.0)
        sv = (4e-4)^2
        @test TKE.variance_entropy_density(p, mc, ρ, ρv, 0.0, E, sv) < 0
        @test TKE.variance_entropy_density(p, mc, ρ, ρv, 0.0, E, 4sv) < TKE.variance_entropy_density(p, mc, ρ, ρv, 0.0, E, sv)
        sd = TKE.sat_deficit_v(p, mc, T, ρ, ρv, 0.0)
        mcg = bomex(sgs_pdf = :gauss)
        @test TKE.sgs_equilibrium(p, mcg, ρ, ρv, E, sv) ≈ ρ * TKE.gauss_cloud(sd.s, sqrt(sv)).qc rtol = 2e-3
        # shifted gamma distribution (default, shape k = 0.25): incomplete gamma, k = 1 is the exponential,
        # mean condensate above the threshold, entropy maximum at the gamma condensate
        @test TKE.lgamma_lanczos(0.5) ≈ 0.5log(π) rtol = 1e-13
        @test TKE.gamma_inc(1.0, 2.0)[1] ≈ 1 - exp(-2) rtol = 1e-12
        @test TKE.gamma_inc(2.5, 7.0)[1] + TKE.gamma_inc(2.5, 7.0)[2] ≈ 1
        @test TKE.gamma_cloud(-0.3, 1.0, 1.0).C ≈ exp(-1.3) && TKE.gamma_cloud(-0.3, 1.0, 1.0).qc ≈ exp(-1.3)
        @test TKE.gamma_cloud(3.0, 1.0, 0.25).qc ≈ 3.0 && TKE.gamma_cloud(3.0, 1.0, 0.25).C == 1
        @test TKE.gamma_cloud(-0.5, 1.0, 0.25).C < TKE.gauss_cloud(-0.5, 1.0).C      # skewed: smaller cover
        mce = bomex(sgs_pdf = :gamma, sgs_shape = 1.0)
        @test TKE.clipped_factor(mce, 0.1) ≈ 1 - 2log(10) / 10 - 0.01 rtol = 1e-8
        @test TKE.clipped_factor(mc, 1e-30) == 1 && TKE.clipped_factor(mc, 0.6) == 0
        @test TKE.sgs_equilibrium(p, mc, ρ, ρv, E, sv) ≈ ρ * TKE.gamma_cloud(sd.s, sqrt(sv), 0.25).qc rtol = 2e-3
    end

    @testset "moist z column: DYCOMS-II RF01, Soares, GABLS1 fog" begin
        # stratocumulus with the idealized longwave radiation (EDMF up- and downdraft)
        r = run_mzscm(dycoms_params(; nz = 75, dt = 10.0, t_end = 3600.0), dycoms_rf01(); verbose = false)
        a = r.ts[end]
        @test abs(a.res) < 1e-10 * abs(a.Q)
        @test abs(a.resw) < 1e-11 * a.Wt
        @test a.lwp > 0.02
        @test 780 < TKE.inversion_height(r.g, r.state) < 880
        F = TKE.dycoms_radiation(r.p, r.mc, r.g, r.state)
        @test F[end] > F[1]                                 # net longwave loss of the column
        @test a.Mdmin < 0                                   # cloud-top downdraft (default for DYCOMS)
        @test a.Mmax > 0                                    # updraft with the BOMEX parameters
        dn = TKE.downdraft(r.p, r.mc, r.g, r.state,
                           [TKE.mixing_coefficients(r.p, r.mc, r.state.rho[i], r.state.rv[i], r.state.rc[i], r.state.E[i]) for i in 1:r.g.nz],
                           TKE.pressures(r.p, r.mc, r.state))
        @test dn.ΔF > 0
        @test all(dn.σd[f] < 0.5 * (TKE.mixing_coefficients(r.p, r.mc, r.state.rho[f-1], r.state.rv[f-1], r.state.rc[f-1], r.state.E[f-1]).σ +
                                    TKE.mixing_coefficients(r.p, r.mc, r.state.rho[f], r.state.rv[f], r.state.rc[f], r.state.E[f]).σ)
                  for f in 2:r.g.nz if dn.M[f] < 0)          # the downdraft carries low entropy down
        r0 = run_mzscm(dycoms_params(; nz = 75, dt = 10.0, t_end = 3600.0), dycoms_rf01(; downdraft = false); verbose = false)
        @test r0.ts[end].Mdmin == 0
        @test abs(r0.ts[end].res) < 1e-10 * abs(r0.ts[end].Q)
        # convective boundary layer with EDMF
        r = run_mzscm(soares_params(; t_end = 3600.0), soares(); verbose = false)
        a = r.ts[end]
        @test abs(a.res) < 1e-11 * abs(a.Q)
        @test abs(a.resw) < 1e-11 * a.Wt
        @test a.Mmax > 0
        # radiation fog in the stable boundary layer, dew at the surface
        pg = gabls1(; sfc_implicit = :explicit, t_end = 3 * 3600.0)
        r = run_mzscm(pg, gabls1_fog(pg; rh = 0.98); verbose = false)
        a = r.ts[end]
        @test abs(a.res) < 1e-11 * abs(a.Q)
        @test abs(a.resw) < 1e-11 * a.Wt
        @test a.lwp > 0
        @test r.ts[end].Qw < r.ts[end-6].Qw                 # dew has set in (the flux turns downward)
    end
end
