using RungeKutta
using Test

import RootedTrees

const QQ = Rational{BigInt}

# the first three fields of the result of `computed_order` for a pair
first3(r) = (order = r.order, route = r.route, exact = r.exact)

# the result of `computed_order` for a pair whose order and the orders of both tableaus are p,
# all from the trees
function alltrees(p)
    (order = p, route = :trees, exact = true,
        q = (order = p, route = :trees, exact = true), p = (
            order = p, route = :trees, exact = true))
end

const LOBATTO_PAIRS = (
    TableauLobattoIIIAIIIB, TableauLobattoIIIBIIIA, TableauLobattoIIIAIIIĀ,
    TableauLobattoIIIBIIIB̄, TableauLobattoIIICIIIC̄, TableauLobattoIIIC̄IIIC,
    TableauLobattoIIIDIIID̄, TableauLobattoIIIEIIIĒ, TableauLobattoIIIFIIIF̄,
    TableauLobattoIIIF̄IIIF, TableauLobattoIIIGIIIḠ)

# Lobatto IIIA(3) and IIIC(3) in exact arithmetic
const IIIA3 = Tableau{QQ}(:IIIA3, 4, [0 0 0; 5//24 1//3 -1//24; 1//6 2//3 1//6],
    [1 // 6, 2 // 3, 1 // 6], [0, 1 // 2, 1])
const IIIC3 = Tableau{QQ}(:IIIC3, 4, [1//6 -1//3 1//6; 1//6 5//12 -1//12; 1//6 2//3 1//6],
    [1 // 6, 2 // 3, 1 // 6], [0, 1 // 2, 1])

midpoint_heun() = PartitionedTableau(:MH, TableauExplicitMidpoint(QQ), TableauHeun2(QQ))

@testset "$(rpad("Partitioned order conditions: RootedTrees.jl as an oracle",80))" begin
    pairs = (
        (PartitionedTableau(:RK, TableauRK4(QQ), TableauRK438(QQ)), 7),
        (midpoint_heun(), 7),
        (TableauLobattoIIIAIIIB(QQ, 2), 7),
        (TableauLobattoIIIFIIIF̄(BigFloat, 3), 6)
    )

    for (tab, pmax) in pairs
        T = eltype(tab)
        s = tab.s
        Aq, Ap = Matrix(tab.q.a), Matrix(tab.p.a)
        bq, bp = Vector(tab.q.b), Vector(tab.p.b)
        method = RootedTrees.AdditiveRungeKuttaMethod(
            [Aq, Ap], [bq, bp], [Aq * ones(T, s), Ap * ones(T, s)])
        absmethod = RootedTrees.AdditiveRungeKuttaMethod(
            [abs.(Aq), abs.(Ap)], [abs.(bq), abs.(bp)],
            [abs.(Aq) * ones(T, s), abs.(Ap) * ones(T, s)])

        conditions = order_conditions(tab, pmax)
        @test length(conditions) == sum(n -> length(RungeKutta.bicolored_trees(n)), 1:pmax)
        @test issorted([RungeKutta.tree_order(e.tree) for e in conditions])

        for e in conditions
            t = e.tree
            rt = RootedTrees.rootedtree(RungeKutta.levels(t), RungeKutta.colors(t))
            Φref = RootedTrees.elementary_weight(rt, method)
            if T == QQ
                @test e.residual isa QQ
                @test e.residual + 1 // QQ(RungeKutta.density(t)) == Φref
            else
                @test e.residual isa BigFloat
                Φabs = RootedTrees.elementary_weight(rt, absmethod)
                bound = 16 * RungeKutta.tree_order(t) * eps(BigFloat) * Φabs
                @test abs(e.residual - (Φref - 1 / BigFloat(RungeKutta.density(t)))) <=
                      bound
            end
        end
    end
end

@testset "$(rpad("Partitioned order conditions: named residuals",80))" begin
    r = Dict((RungeKutta.levels(e.tree), RungeKutta.colors(e.tree)) => e.residual
    for e in order_conditions(midpoint_heun(), 2))
    @test length(r) == 6
    @test valtype(r) == QQ
    @test r[([1], [false])] == 0
    @test r[([1], [true])] == 0
    @test r[([1, 2], [false, false])] == 0
    @test r[([1, 2], [true, true])] == 0
    @test r[([1, 2], [false, true])] == 1 // 2
    @test r[([1, 2], [true, false])] == -1 // 4
end

@testset "$(rpad("Partitioned order conditions: element types",80))" begin
    for T in (Float32, Float64, BigFloat)
        tab = TableauLobattoIIIAIIIB(T, 3)
        @test eltype(tab) == T
        conditions = order_conditions(tab, 4)
        @test length(conditions) == 72
        @test eltype([e.residual for e in conditions]) == T
    end

    conditions = order_conditions(TableauLobattoIIIAIIIB(QQ, 2), 4)
    @test length(conditions) == 72
    @test eltype([e.residual for e in conditions]) == QQ

    conditions = order_conditions(
        PartitionedTableau(Tableau{Int}(
            :int, 1, [0;;], [1], [0])), 4)
    @test length(conditions) == 72
    @test eltype([e.residual for e in conditions]) == QQ
    # the explicit Euler method with itself: order 1, and the residual -1/γ above it
    @test all(e.residual == (RungeKutta.tree_order(e.tree) == 1 ? 0 :
               -1 // QQ(RungeKutta.density(e.tree))) for e in conditions)

    # each tree is a new object
    c1 = order_conditions(midpoint_heun(), 2)
    c2 = order_conditions(midpoint_heun(), 2)
    @test all(c1[i].tree !== c2[i].tree for i in eachindex(c1))
end

@testset "$(rpad("Partitioned order conditions: guards",80))" begin
    pair = midpoint_heun()
    @test isempty(order_conditions(pair, 0))
    @test_throws r"^ArgumentError: the order p must be nonnegative$" order_conditions(pair, -1)

    ok = Tableau(:ok, 1, [0.0;;], [1.0], [0.0])
    for bad in (Tableau(:bad, 1, [NaN;;], [1.0], [0.0]), Tableau(
        :bad, 1, [0.0;;], [Inf], [0.0]))
        for tab in (PartitionedTableau(:bad, ok, bad), PartitionedTableau(:bad, bad, ok))
            @test_throws r"^ArgumentError: the tableau has a coefficient that is not finite$" order_conditions(
                tab, 1)
            @test_throws r"^ArgumentError: the tableau has a coefficient that is not finite$" computed_order(tab)
        end
    end

    @test_throws r"^ArgumentError: pmax must be at least 1$" computed_order(pair; pmax = 0)
    @test_throws r"^ArgumentError: pmax must be at least 1$" computed_order(pair; pmax = -1)
    for rtol in (-1.0, NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: rtol must be finite and nonnegative" computed_order(
            pair; rtol)
    end
    # pmax is checked first, as for a single tableau
    @test_throws r"^ArgumentError: pmax must be at least 1$" computed_order(
        PartitionedTableau(:bad, ok, Tableau(:bad, 1, [NaN;;], [1.0], [0.0])); pmax = 0)
    # rule 3 at pmax = 1: both tableaus have order 2 > pmax, so the order 1 is a lower bound
    r = computed_order(pair; pmax = 1)
    @test first3(r) == (order = 1, route = :trees, exact = false)
    @test r.q == r.p == (order = 2, route = :simplifying_assumptions, exact = true)
end

@testset "$(rpad("Partitioned computed_order: families",80))" begin
    for (T, srange) in ((Float64, 2:5), (BigFloat, 2:4))
        for f in LOBATTO_PAIRS, s in srange

            tab = f(T, s)
            @test eltype(tab) == T
            r = computed_order(tab)
            @test r == alltrees(2s - 2)
            @test r.order isa Int
            @test r.order == order(tab)
        end
    end

    for (T, srange) in ((Float64, 1:5), (BigFloat, 1:4))
        for s in srange
            tab = PartitionedTableauGauss(T, s)
            @test eltype(tab) == T
            r = computed_order(tab)
            @test r == alltrees(2s)
            @test r.order == order(tab)
        end
    end

    # five stages in BigFloat: the largest ratio of residual to bound is 0.358
    @test computed_order(TableauLobattoIIIAIIIB(BigFloat, 5)) == alltrees(8)

    # six stages in Float64: every tree holds up to pmax = 10, and rule 3 gives an exact order
    for f in (TableauLobattoIIIAIIIB, TableauLobattoIIIFIIIF̄)
        @test computed_order(f(Float64, 6)) == alltrees(10)
    end

    # the exact pairs with two stages
    for f in LOBATTO_PAIRS[1:8]
        tab = f(QQ, 2)
        @test eltype(tab) == QQ
        @test first3(computed_order(tab)) == (order = 2, route = :trees, exact = true)
    end

    # the measured cases in Float32
    for (tab, p) in ((TableauLobattoIIIAIIIB(Float32, 3), 4), (
        TableauLobattoIIIAIIIB(Float32, 4), 6),
        (TableauLobattoIIIGIIIḠ(Float32, 3), 4), (PartitionedTableauGauss(Float32, 2), 4),
        (PartitionedTableauGauss(Float32, 4), 8))
        @test eltype(tab) == Float32
        @test first3(computed_order(tab)) == (order = p, route = :trees, exact = true)
    end
end

@testset "$(rpad("Partitioned computed_order: a pair below its tableaus",80))" begin
    @test computed_order(midpoint_heun()) ==
          (order = 1, route = :trees, exact = true,
        q = (order = 2, route = :trees, exact = true),
        p = (order = 2, route = :trees, exact = true))

    r = computed_order(PartitionedTableau(:RK, TableauRK4(QQ), TableauRK438(QQ)))
    @test first3(r) == (order = 2, route = :trees, exact = true)
    @test r.q.order == r.p.order == 4

    midb = Tableau{QQ}(:midb, 1, [0 0; 1//2 0], [1, 0], [0, 1 // 2])
    r = computed_order(PartitionedTableau(:mm, TableauExplicitMidpoint(QQ), midb))
    @test first3(r) == (order = 1, route = :trees, exact = true)
end

@testset "$(rpad("Partitioned computed_order: equal a, different b",80))" begin
    # rule 3, not rule 2: the explicit midpoint rule (order 2 by its simplifying assumptions)
    # with the same a and the weights (1/2, 1/2) (order 1); exact from the second tableau
    mid = TableauExplicitMidpoint(QQ)
    half = Tableau{QQ}(:half, 1, [0 0; 1//2 0], [1 // 2, 1 // 2], [0, 1 // 2])
    r = computed_order(PartitionedTableau(:mh, mid, half); pmax = 1)
    @test r == (order = 1, route = :trees, exact = true,
        q = (order = 2, route = :simplifying_assumptions, exact = true),
        p = (order = 1, route = :trees, exact = true))
    # and exact from the first tableau
    r = computed_order(PartitionedTableau(:hm, half, mid); pmax = 1)
    @test first3(r) == (order = 1, route = :trees, exact = true)
    @test r.q == (order = 1, route = :trees, exact = true)
end

@testset "$(rpad("Partitioned computed_order: the stored nodes are not read",80))" begin
    # the second tableau is Lobatto IIIB(2) with the stored nodes changed
    IIIBc = Tableau{QQ}(:IIIBc, 2, [1//2 0; 1//2 0], [1 // 2, 1 // 2], [1 // 3, 1 // 5])
    tab = PartitionedTableau(:AB, TableauLobattoIIIA(QQ, 2), IIIBc)
    @test first3(computed_order(tab)) == (order = 2, route = :trees, exact = true)
    @test first3(computed_order(tab)) ==
          first3(computed_order(TableauLobattoIIIAIIIB(QQ, 2)))
end

@testset "$(rpad("Partitioned computed_order: a tableau with itself",80))" begin
    for tab in (TableauRK4(QQ), TableauGauss(BigFloat, 3), TableauLobattoIIIB(BigFloat, 2))
        for pmax in (3, 4, 10)
            r = computed_order(PartitionedTableau(tab); pmax)
            @test first3(r) == computed_order(tab; pmax)
            @test r.q == r.p == computed_order(tab; pmax)
        end
    end

    gauss = PartitionedTableau(TableauGauss(BigFloat, 3))
    @test first3(computed_order(gauss; pmax = 3)) ==
          (order = 6, route = :simplifying_assumptions, exact = true)
    @test first3(computed_order(gauss; pmax = 10)) ==
          (order = 6, route = :trees, exact = true)
    @test first3(computed_order(PartitionedTableau(TableauRK4(QQ)); pmax = 3)) ==
          (order = 3, route = :trees, exact = false)
end

@testset "$(rpad("Partitioned computed_order: all trees hold up to pmax",80))" begin
    @test computed_order(TableauLobattoIIIAIIIB(BigFloat, 3); pmax = 4) == alltrees(4)

    # the tree loop reaches pmax
    r = computed_order(TableauLobattoIIIAIIIB(BigFloat, 3); pmax = 5)
    @test first3(r) == (order = 4, route = :trees, exact = true)

    # Lobatto IIIA(3) with IIIC(3): at pmax = 3 both tableaus have order 4 by their simplifying
    # assumptions, so rule 3 gives the lower bound 3; at the default pmax the trees give order 4
    tab = PartitionedTableau(:AC, IIIA3, IIIC3)
    @test eltype(tab) == QQ
    r = computed_order(tab; pmax = 3)
    @test r == (order = 3, route = :trees, exact = false,
        q = (order = 4, route = :simplifying_assumptions, exact = true),
        p = (order = 4, route = :simplifying_assumptions, exact = true))
    @test first3(computed_order(tab)) == (order = 4, route = :trees, exact = true)
end

@testset "$(rpad("Partitioned computed_order: tolerance",80))" begin
    # the residual of the order-2 tree is 3e-10, and its bound is rtol · 2 · 0.5
    tab = Tableau{Float64}(:mid, 2, [0 0; 0.5+3e-10 0], [0, 1], [0, 0.5])
    @test computed_order(PartitionedTableau(tab); rtol = 3.75e-10).order == 2
    @test computed_order(PartitionedTableau(tab); rtol = 2.4e-10).order == 1

    # the fields q and p take the same rtol: the order of tab is 1 at the default and 2 here
    @test computed_order(tab).order == 1
    other = Tableau{Float64}(:other, 2, [0 0; 0.5 0], [0, 1], [0, 0.5])
    r = computed_order(PartitionedTableau(:qp, tab, other); rtol = 3.75e-10)
    @test r.q == computed_order(tab; rtol = 3.75e-10)
    @test r.q.order == 2
    r = computed_order(PartitionedTableau(:pq, other, tab); rtol = 3.75e-10)
    @test r.p == computed_order(tab; rtol = 3.75e-10)
    @test r.p.order == 2

    # the default tolerance of an exact element type is zero
    q = TableauLobattoIIIA(QQ, 2)
    p = Tableau{QQ}(:IIIBε, 2, [1//2+1//big(10)^30 0; 1//2 0], [1 // 2, 1 // 2], [0, 1])
    @test first3(computed_order(PartitionedTableau(:ε, q, p))) ==
          (order = 1, route = :trees, exact = true)

    # the bound of a tree takes |b| of the colour of its root: the residual of the trees of order
    # 1 with the root colour false is 3e-10, with the bound rtol · (1 + 3e-10); the weights of the
    # second tableau have Σ|b̄| = 5
    q = Tableau{Float64}(:q, 1, [0 0; 0.5 0], [0.5 + 3e-10, 0.5], [0, 0.5])
    p = Tableau{Float64}(:p, 1, [0 0; 0.5 0], [3.0, -2.0], [0, 0.5])
    for tab in (PartitionedTableau(:qp, q, p), PartitionedTableau(:pq, p, q))
        @test computed_order(tab; rtol = 2e-10).order == 0
        @test computed_order(tab; rtol = 4e-10).order == 1
    end

    # the bound of a tree takes |A| of the colour of each child: the residual of the trees of
    # order 2 with a child of colour true is 3e-10, with the bound rtol · 2 · 6.5
    q = Tableau{Float64}(:q, 1, [0 0; 0.5 0], [0, 1], [0, 0.5])
    p = Tableau{Float64}(:p, 1, [0 0; 3.5+3e-10 -3], [0, 1], [0, 0.5])
    for tab in (PartitionedTableau(:qp, q, p), PartitionedTableau(:pq, p, q))
        @test computed_order(tab; rtol = 1e-10).order == 2
        @test computed_order(tab; rtol = 2e-11).order == 1
    end
end

@testset "$(rpad("Partitioned order diagnostics: other names",80))" begin
    pair = PartitionedTableauGauss(2)
    for f in (stage_order, error_constant, isconsistent)
        pattern = Regex("^MethodError: no method matching $(nameof(f))\\(::(RungeKutta\\.)?PartitionedTableau\\{")
        @test_throws pattern f(pair)
    end

    for name in (:BicoloredTree, :bicolored_trees, :colors)
        @test !(name in names(RungeKutta))
    end
end
