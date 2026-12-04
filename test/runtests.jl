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

    @testset "CN diffusion conserves the column integral" begin
        n = 40
        phi = rand(n)
        K = [0.0; rand(n - 1); 0.0]
        s0 = sum(phi)
        TKE.cn_diffusion!(phi, K, 0.0, zeros(n), 50.0, 2.0)
        @test sum(phi) ≈ s0 rtol = 1e-14
    end

    @testset "the discrete energy budget closes" begin
        for kw in ((w_impl = 0.5, sfc_implicit = false), (w_impl = 1.0, sfc_implicit = false),
                   (w_impl = 1.0, sfc_implicit = true), (w_impl = 0.5, sfc_implicit = true))
            r = run_scm(gabls1(; t_end = 2 * 3600.0, kw...); verbose = false)
            @test abs(r.ts[end].res) < 1e-9 * abs(r.ts[end].Q)
        end
    end
end
