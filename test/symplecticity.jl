using RungeKutta
using Test

@testset "$(rpad("Symplecticity",80))" begin
    for s in 1:10
        g = TableauGauss(s)
        g̃ = SymplecticConjugateTableau(g)

        @test g.a ≈ g̃.a atol=1E-15
        @test g.b == g̃.b
        @test g.c == g̃.c

        @test symplecticity_error(g) ≈ zeros(s, s) atol=eps()
        @test check_symplecticity(g) == Array{Bool}(ones(s, s))

        @test issymplectic(g)
        @test issymplectic(g̃)
        @test issymplectic(SymplecticTableau(g))
        @test issymplectic(SymplecticPartitionedTableau(g))
    end

    for s in 2:10
        A = TableauLobattoIIIA(s)
        B = TableauLobattoIIIB(s)
        Ã = SymplecticConjugateTableau(A)
        B̃ = SymplecticConjugateTableau(B)

        @test A.a ≈ B̃.a atol=1E-15
        @test A.b == Ã.b
        @test A.c == Ã.c

        @test B.a ≈ Ã.a atol=1E-15
        @test B.b == Ã.b
        @test B.c == Ã.c

        Â = SymplecticTableau(A)
        B̂ = SymplecticTableau(B)
        E = TableauLobattoIIIE(s)

        @test Â.a ≈ E.a atol=1E-15
        @test Â.b == E.b
        @test Â.c == E.c

        @test B̂.a ≈ E.a atol=1E-15
        @test B̂.b == E.b
        @test B̂.c == E.c

        @test issymplectic(Â)
        @test issymplectic(B̂)
        @test issymplectic(E)
        @test issymplectic(SymplecticPartitionedTableau(A))
        @test issymplectic(SymplecticPartitionedTableau(B))
    end
end

@testset "$(rpad("Symplectic tableaus: stored R∞",80))" begin
    # without the keyword, the three constructors store no R∞
    @test ismissing(SymplecticTableau(TableauLobattoIIIA(2)).R∞)
    @test ismissing(SymplecticConjugateTableau(TableauLobattoIIIC(2)).R∞)
    @test ismissing(SymplecticPartitionedTableau(TableauLobattoIIIA(2)).R∞)

    # an explicit keyword passes through unchanged
    @test SymplecticTableau(TableauLobattoIIIA(2); R∞ = 7).R∞ === 7
    @test SymplecticConjugateTableau(TableauLobattoIIIC(2); R∞ = 7).R∞ === 7
    @test SymplecticPartitionedTableau(TableauLobattoIIIA(2); R∞ = 7).R∞ === 7
end

@testset "$(rpad("Symplectic tableaus: stored order",80))" begin
    # the symplectic conjugate of a method of order p has order p, which differs from the
    # number of stages s for all families below except Lobatto at s = 2
    for f in (TableauGauss, TableauLobattoIIIA, TableauLobattoIIIC, TableauRadauIA),
        s in 2:4

        t = f(s)
        c = SymplecticConjugateTableau(t)
        p = SymplecticPartitionedTableau(t)

        @test c.o == t.o == computed_order(c).order
        @test p.o == t.o == computed_order(p).order
        @test SymplecticTableau(t).o == t.o
    end

    # the conjugate of Lobatto IIIA is Lobatto IIIB, and it stores the order of Lobatto IIIB
    for s in 2:4
        @test SymplecticConjugateTableau(TableauLobattoIIIA(s)).o == TableauLobattoIIIB(s).o
    end
end

@testset "$(rpad("Symplecticity in Rational{BigInt}",80))" begin
    QQ = Rational{BigInt}

    # the default tolerance of an exact element type is exactly zero
    midpoint = Tableau(:midpoint, 2, QQ[1//2;;], QQ[1], QQ[1 // 2])
    @test eltype(midpoint) == QQ
    @test check_symplecticity(midpoint) == trues(1, 1)
    @test issymplectic(midpoint)
    @test !issymplectic(TableauRK4(QQ))

    # the Lobatto IIIA-IIIB pair with two stages is symplectic, the Lobatto IIIA tableau is not;
    # the name of the testset is the identifier of the claim that formalises the symplecticity
    # condition of partitioned Runge-Kutta methods, `b̄ = b` and `bᵢ āᵢⱼ + b̄ⱼ aⱼᵢ = bᵢ b̄ⱼ`
    @testset "claim:spark:vprk-symplecticity-condition" begin
        A = Tableau(:LobattoIIIA2, 2, QQ[0 0; 1//2 1//2], QQ[1 // 2, 1 // 2], QQ[0, 1])
        B = Tableau(:LobattoIIIB2, 2, QQ[1//2 0; 1//2 0], QQ[1 // 2, 1 // 2], QQ[0, 1])
        @test !issymplectic(A)
        @test check_symplecticity(PartitionedTableau(:LobattoIIIAIIIB2, A, B)) ==
              (trues(2, 2), trues(2))
        @test !issymplectic(PartitionedTableau(:LobattoIIIAIIIA2, A, A))
    end
end

@testset "$(rpad("Symplectic tableaus: inferred type",80))" begin
    # the constructors infer a concrete tableau type; Gauss is its own symplectic conjugate, so
    # the conjugate equals the Gauss tableau up to round-off
    for T in (Float64, BigFloat), s in 1:4

        g = TableauGauss(T, s)
        c = @inferred SymplecticConjugateTableau(g)
        p = @inferred SymplecticPartitionedTableau(g)
        @test @inferred(SymplecticTableau(g)) isa Tableau{T, s}

        @test c isa Tableau{T, s}
        @test p isa PartitionedTableau{T, s}
        @test all(isapprox.(c.a, g.a; atol = 8eps(T), rtol = 0))
        @test c.b == g.b
        @test c.c == g.c
        @test p.q.a == g.a
        @test p.p.a == c.a
    end
end
