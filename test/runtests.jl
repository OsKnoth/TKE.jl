using TKE
using Test
using LinearAlgebra

# The original script as received has one parse error (unescaped quotes in a println, line 500);
# it is loaded with that single fix, and without its unused `using DelimitedFiles`, into its own module.
module Original
const SRC = replace(read(joinpath(@__DIR__, "..", "original", "generic_gabls1_scm-v2.jl"), String),
                    "Pkg.add([\"Plots\", \"UnicodePlots\"])" => "Pkg.add([\\\"Plots\\\", \\\"UnicodePlots\\\"])",
                    "using DelimitedFiles" => "")
include_string(@__MODULE__, SRC, "generic_gabls1_scm-v2.jl")
end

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

    @testset "scheme :v2 reproduces the original script" begin
        po = Original.default_gabls1_extended()
        go = Original.build_grid(po)
        so = Original.init_gabls1_state(po, go)
        p = gabls1_v2()
        g = Grid(p)
        st = init_state(p, g)
        @test st.k == so.k && st.theta == so.theta
        t = 0.0
        for n in 1:360                       # one hour
            Original.step_reversible_nambu!(po, so, 0.5 * po.dt)
            Original.step_irreversible_generic!(po, go, so, t, po.dt)
            Original.step_reversible_nambu!(po, so, 0.5 * po.dt)
            t += po.dt
            TKE.step!(p, g, st)
        end
        @test st.u == so.u
        @test st.v == so.v
        @test st.theta == so.theta
        @test st.k == so.k
    end

    @testset "scheme :consistent closes the energy budget" begin
        for kw in ((w_impl = 0.5, sfc_implicit = false), (w_impl = 1.0, sfc_implicit = false),
                   (w_impl = 1.0, sfc_implicit = true), (w_impl = 0.5, sfc_implicit = true))
            r = run_scm(gabls1(; t_end = 2 * 3600.0, kw...); verbose = false)
            @test abs(r.ts[end].res) < 1e-9 * abs(r.ts[end].Q)
        end
        r2 = run_scm(gabls1_v2(t_end = 2 * 3600.0); verbose = false)
        @test abs(r2.ts[end].res) > 1e-3 * abs(r2.ts[end].Q)   # v2 does not
    end
end
