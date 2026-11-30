# The checks of the BigFloat Gauss, Radau and Lobatto tableaus and pairs that
# test/tableaus/gauss.jl, radau.jl, lobatto_bigfloat.jl, prk.jl and prk_bigfloat.jl share. Each file
# includes this one after `using RungeKutta` and `using Test`, so the names of RungeKutta and
# Test resolve in the file's module.

# The BigFloat tableau of `f` with `s` stages at 256 bits: its classical order is its stated one,
# its predicates are those of the Float64 tableau, and its entries are accurate. Each entry is
# rounded once to the caller's precision, so it lies within 0.5 eps(BigFloat) of the entry built
# at 1024 bits, and A𝟙 adds the rounding of at most six terms: the bounds are eps(BigFloat) for
# an entry and 2eps(BigFloat) for A𝟙 - c. The tableau is built and judged at one precision,
# because the default rtol of the diagnostics follows the current precision.
function _test_bigfloat_tableau(f, s)
    setprecision(BigFloat, 256) do
        tab = f(BigFloat, s)
        ref = f(Float64, s)
        @test eltype(tab) == BigFloat

        co = computed_order(tab)
        @test co.order == order(tab)
        @test co.exact
        @test stage_order(tab) == stage_order(ref)
        @test isconsistent(tab) == isconsistent(ref)
        @test linear_order(tab) == linear_order(ref)
        @test issymmetric(tab) == issymmetric(ref)
        @test issymplectic(tab) == issymplectic(ref)

        exact = setprecision(() -> f(BigFloat, s), BigFloat, 1024)
        for (x, y) in ((tab.a, exact.a), (tab.b, exact.b), (tab.c, exact.c))
            @test maximum(abs.(x .- y)) <= eps(BigFloat)
            # rounded to nearest: within half a unit in the last place of the entry, where the
            # entry is not round-off of an exact zero; the factor 1 + 2^-20 allows for the error
            # of the value computed at twice the precision, which is far smaller
            @test all(abs(xᵢ - yᵢ) <= eps(xᵢ) / 2 * (1 + 2.0^-20)
            for (xᵢ, yᵢ) in zip(x, y) if abs(yᵢ) >= 1e-60)
        end
        if isconsistent(ref)
            @test maximum(abs.(tab.a * ones(BigFloat, s) .- tab.c)) <= 2eps(BigFloat)
        end
    end
end

# The entries of the BigFloat tableau of `f` with `s` stages have the caller's precision p, and
# the caller's precision holds again after the call.
function _test_bigfloat_precision(f, s)
    for p in (128, 256, 512)
        setprecision(BigFloat, p) do
            tab = f(BigFloat, s)
            @test all(x -> precision(x) == p, tab.a)
            @test all(x -> precision(x) == p, tab.b)
            @test all(x -> precision(x) == p, tab.c)
            @test precision(BigFloat) == p
        end
    end
end

# The classical order and the stage order of the BigFloat tableau of `f` with `s` stages at the
# precision p, built and judged at p.
function _test_bigfloat_orders_at(f, s, p)
    setprecision(BigFloat, p) do
        tab = f(BigFloat, s)
        co = computed_order(tab)
        @test co.order == order(tab)
        @test co.exact
        @test stage_order(tab) == stage_order(f(Float64, s))
    end
end

# The classical order of the BigFloat pair of `f` with `s` stages at 256 bits is its stated order,
# for the pair and for each of its two tableaus. The pair is built and judged at one precision,
# because the default rtol of the diagnostics follows the current precision.
function _test_bigfloat_pair(f, s)
    setprecision(BigFloat, 256) do
        tab = f(BigFloat, s)
        @test eltype(tab.q) == eltype(tab.p) == BigFloat

        co = computed_order(tab)
        @test co.order == order(tab)
        @test co.exact
        @test co.q.order == order(tab)
        @test co.q.exact
        @test co.p.order == order(tab)
        @test co.p.exact
    end
end
