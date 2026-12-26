using RungeKutta
using Test

using RungeKutta: order
import RootedTrees

include("../helpers/registry.jl")

# The tolerances of the floating-point comparisons are taken at 256 bits, the precision at which
# the constructors build their `BigFloat` coefficients (issue #99).
@test precision(BigFloat) == 256

@testset "$(rpad("Registry: every tabulated tableau and pair is in the registry",80))" begin
    @test length(LIST_SINGLES) == 23
    @test length(SINGLES) == 124
    @test length(PAIRS) == 61
    @test allunique(SINGLES)
    @test allunique(PAIRS)

    # every exported single-tableau constructor is a function of the registry, and back
    exported = [getfield(RungeKutta.Tableaus, n)
                for n in names(RungeKutta.Tableaus)
                if startswith(string(n), "Tableau") && n != :TableauList]
    exported = filter(f -> f isa Function, exported)
    @test length(exported) == 52
    @test length(unique(exported)) == 43
    @test Set(exported) == Set(vcat(LIST_SINGLES, first.(FAMILIES)))

    # every exported pair constructor is in the pair list, and back
    exported_pairs = [getfield(RungeKutta.PartitionedTableaus, n)
                      for n in names(RungeKutta.PartitionedTableaus)
                      if (startswith(string(n), "Tableau") ||
                          startswith(string(n), "PartitionedTableau")) &&
        n != :PartitionedTableauList]
    exported_pairs = filter(f -> f isa Function, exported_pairs)
    @test length(exported_pairs) == 12
    @test Set(exported_pairs) == Set(first.(PAIR_FAMILIES))
end

@testset "$(rpad("Registry: the rational list",80))" begin
    small(x) = all(v -> denominator(v) < big(2)^64, x)
    smallden(tab::Tableau) = small(tab.a) && small(tab.b) && small(tab.c)
    smallden(tab::PartitionedTableau) = smallden(tab.q) && smallden(tab.p)
    @test Set{Case}(c for c in vcat(SINGLES, PAIRS) if smallden(build(c, QQ))) == RATIONAL
    @test length(RATIONAL) == 41
end

@testset "$(rpad("Registry: stated and computed order",80))" begin
    for c in SINGLES, T in row_types(c)

        tab = build(c, T)
        r = computed_order(tab)
        @test r.order isa Int
        bk = isbroken(c, T, :computed_order)
        got = (r.order, r.route, r.exact)
        @test got == (order(tab), expected_route(c), true) broken=bk # #66
    end
end

@testset "$(rpad("Registry: stated and computed order of the pairs",80))" begin
    for c in PAIRS, T in row_types(c)

        tab = build(c, T)
        r = computed_order(tab)
        o = order(tab)
        @test r.order isa Int
        bk = isbroken(c, T, :pair_computed_order)
        got = (r.order, r.q.order, r.p.order, r.exact, r.route)
        @test got == (o, o, o, true, expected_route(c)) broken=bk # #66
    end
end

@testset "$(rpad("Registry: consistency of the nodes, c = A𝟙",80))" begin
    @test length(INCONSISTENT) == 7
    for c in SINGLES, T in row_types(c)

        bk = isbroken(c, T, :isconsistent)
        @test isconsistent(build(c, T)) == (c ∉ INCONSISTENT) broken=bk # #66
    end
end

@testset "$(rpad("Registry: linear order",80))" begin
    for c in SINGLES, T in row_types(c)

        tab = build(c, T)
        q = linear_order(tab)
        @test q isa Int
        bk = isbroken(c, T, :linear_order)
        @test q == closed_linear_order(c) broken=bk # #66
        # the classical order is at most the linear order
        @test computed_order(tab).order <= q
    end
end

@testset "$(rpad("Registry: R(∞)",80))" begin
    # `bound(T)` of `test/helpers/registry.jl` bounds the finite nonzero values.
    for c in SINGLES, T in row_types(c)

        v = stability_at_infinity(build(c, T))
        @test v isa T
        cf = closed_rinf(c)
        if T == QQ
            @test v == cf
        else
            ref = cf isa Function ? cf(T) : T(cf)
            if isinf(ref) || iszero(ref)
                @test v == ref
            else
                @test abs(v - ref) <= bound(T)
            end
        end
    end
end

# A closed form of R(∞) as a stored value, in the type that the constructors store: `Inf` for
# `1//0`, an `Int` for an integer, and a `Rational{Int}` otherwise.
function stored(cf::Rational)
    iszero(denominator(cf)) ? Inf : isinteger(cf) ? Int(cf) : Rational{Int}(cf)
end

@testset "$(rpad("Registry: stored R∞",80))" begin
    for c in SINGLES, T in row_types(c)

        R∞ = build(c, T).R∞
        cf = closed_rinf(c)
        if cf isa Function
            # Crouzeix: 1 - √3 in the element type of the tableau
            @test R∞ isa T
            @test abs(R∞ - cf(T)) <= bound(T)
        else
            @test R∞ isa typeof(stored(cf))
            @test isequal(R∞, stored(cf))
        end
    end
end

@testset "$(rpad("Registry: stored R∞ of TableauCrouzeix in other element types",80))" begin
    # A real element type stores 1 - √3 in that type; any other keeps the `BigFloat`. Each value
    # comes from the `BigFloat` at 256 bits, so `bound(BigFloat)` bounds it in every type.
    ref = 1 - sqrt(big(3))
    for T in (Rational{BigInt}, ComplexF64, Complex{BigFloat})
        R∞ = TableauCrouzeix(T).R∞
        @test R∞ isa (T <: Real ? T : BigFloat)
        @test abs(R∞ - ref) <= bound(BigFloat)
    end
end

@testset "$(rpad("Registry: stored R∞ of the pairs",80))" begin
    for c in PAIRS, T in row_types(c)

        R∞ = build(c, T).R∞
        @test R∞ isa typeof(stored(closed_pair_rinf(c)))
        @test isequal(R∞, stored(closed_pair_rinf(c)))
    end
end

# The bound of a floating-point residual: 16 eps(T) for each node of the tree, relative to the
# elementary weight of |A| and |b|. It is zero for the trees that an explicit tableau does not
# reach, so the comparison is `<=`.
oracle_bound(t, ::Type{T}, Φabs) where {T} = 16 * RungeKutta.tree_order(t) * eps(T) * Φabs

@testset "$(rpad("Registry: RootedTrees.jl as an oracle of the residuals",80))" begin
    for c in SINGLES, T in row_types(c)

        tab = build(c, T)
        m = min(order(tab) + 1, 8)
        conditions = order_conditions(tab, m)
        @test [count(e -> RungeKutta.tree_order(e.tree) == n, conditions) for n in 1:m] ==
              [RootedTrees.count_trees(n) for n in 1:m]
        A, b = Matrix(tab.a), Vector(tab.b)
        absA, absb = abs.(A), abs.(b)
        A1, absA1 = A * ones(T, tab.s), absA * ones(T, tab.s)
        for e in conditions
            rt = RootedTrees.rootedtree(RungeKutta.levels(e.tree))
            Φ = RootedTrees.elementary_weight(rt, A, b, A1)
            γ = RungeKutta.density(e.tree)
            if T == QQ
                @test e.residual isa QQ
                @test e.residual + 1 // QQ(γ) == Φ
            else
                @test e.residual isa T
                Φabs = RootedTrees.elementary_weight(rt, absA, absb, absA1)
                @test abs(e.residual + 1 / T(γ) - Φ) <= oracle_bound(e.tree, T, Φabs)
            end
        end
        # The residuals of a tableau with `Rational{Int64}` entries are the exact
        # `Rational{BigInt}` ones: `order_conditions` forms 1/γ(t) in BigInt.
        if T == QQ
            r64 = order_conditions(build(c, Rational{Int64}), m)
            @test all(e -> e.residual isa QQ, r64)
            @test [e.residual for e in r64] == [e.residual for e in conditions]
        end
    end
end

@testset "$(rpad("Registry: RootedTrees.jl as an oracle of the pairs",80))" begin
    ntrees = sum(n -> length(collect(RootedTrees.BicoloredRootedTreeIterator(n))), 1:6)
    for c in PAIRS, T in row_types(c)

        tab = build(c, T)
        o = ones(T, tab.s)
        Aq, Ap = Matrix(tab.q.a), Matrix(tab.p.a)
        bq, bp = Vector(tab.q.b), Vector(tab.p.b)
        method = RootedTrees.AdditiveRungeKuttaMethod(
            [Aq, Ap], [bq, bp], [Aq * o, Ap * o])
        absmethod = RootedTrees.AdditiveRungeKuttaMethod(
            [abs.(Aq), abs.(Ap)], [abs.(bq), abs.(bp)], [abs.(Aq) * o, abs.(Ap) * o])
        conditions = order_conditions(tab, 6)
        @test length(conditions) == ntrees
        for e in conditions
            rt = RootedTrees.rootedtree(RungeKutta.levels(e.tree), RungeKutta.colors(e.tree))
            Φ = RootedTrees.elementary_weight(rt, method)
            γ = RungeKutta.density(e.tree)
            if T == QQ
                @test e.residual isa QQ
                @test e.residual + 1 // QQ(γ) == Φ
            else
                @test e.residual isa T
                Φabs = RootedTrees.elementary_weight(rt, absmethod)
                @test abs(e.residual + 1 / T(γ) - Φ) <= oracle_bound(e.tree, T, Φabs)
            end
        end
    end
end

@testset "$(rpad("Registry: every broken case is reached once",80))" begin
    @test isempty(BROKEN)
    @test all(k -> k[3] === BigFloat, keys(BROKEN))
    for (k, n) in BROKEN_REACHED
        @test n == 1
    end
end
