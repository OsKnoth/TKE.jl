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
end
