using RungeKutta
using Random
using Test

Random.seed!(1234)

using RungeKutta: name, order, eachstage, nstages

@testset "$(rpad("Partitioned Tableau",80))" begin
    for s in 1:5
        for T in (Float64, BigFloat)
            q = Tableau(:qTest, 2s, rand(T, s, s), rand(T, s), rand(T, s))
            p = Tableau(:pTest, 2s, rand(T, s, s), rand(T, s), rand(T, s))

            tab1 = PartitionedTableau{T}(:Test, 2s, q, p)
            tab2 = PartitionedTableau{T}(:Test, q, p)
            tab3 = PartitionedTableau(:Test, q, p)
            tab4 = PartitionedTableau(:Test, q)

            @test tab1 ≈ tab2 ≈ tab3
            @test tab1 == tab2 == tab3 != tab4
            @test hash(tab1) == hash(tab2) == hash(tab3) != hash(tab4)

            @test isequal(tab1, tab2)
            @test isequal(tab1, tab3)
            @test !isequal(tab1, tab4)

            @test eltype(tab1) == eltype(tab2) == eltype(tab3) == eltype(tab4) == T

            @test name(tab1) == :Test
            @test order(tab1) == 2s
            @test eachstage(tab1) == 1:s
            @test nstages(tab1) == s

            @test ismissing(tab1.R∞)
            @test ismissing(tab2.R∞)
            @test ismissing(tab3.R∞)
            @test ismissing(tab4.R∞)
        end
    end
end

@testset "$(rpad("Partitioned Tableau: stored R∞",80))" begin
    # a pair of two tableaus stores no R∞ unless it is given
    @test ismissing(PartitionedTableau(:x, TableauLobattoIIIA(2), TableauLobattoIIIB(2)).R∞)
    @test ismissing(PartitionedTableau(:x, TableauGauss(1), TableauImplicitEuler()).R∞)
    @test PartitionedTableau(:x, TableauGauss(2), TableauGauss(2); R∞ = 7).R∞ == 7

    # the pair (q, q) stores R(∞) of q
    @test PartitionedTableau(:x, TableauGauss(2)).R∞ == 1
    @test PartitionedTableau(TableauGauss(3)).R∞ == -1
    @test PartitionedTableau(:x, TableauRK4()).R∞ == Inf
end

@testset "$(rpad("Partitioned Tableau: comparisons with a stored R∞",80))" begin
    rk4 = TableauRK4()
    stored(r) = PartitionedTableau(:PRK4, rk4, rk4; R∞ = r)
    none = PartitionedTableau(:PRK4, rk4, rk4)

    # a stored R∞ against none compares unequal, and each comparison returns a Bool
    @test (PartitionedTableau(:PRK4, rk4) == none) === false
    @test isequal(PartitionedTableau(:PRK4, rk4), none) === false
    @test isapprox(PartitionedTableau(:PRK4, rk4), none) === false
    @test isapprox(none, PartitionedTableau(:PRK4, rk4)) === false

    @test isequal(PartitionedTableau(:PRK4, rk4), stored(Inf))
    @test stored(1) != stored(-1)

    # `isapprox` compares R∞ with the tolerance it is given
    @test stored(1.0) != stored(1.0 + 1e-10)
    @test isapprox(stored(1.0), stored(1.0 + 1e-10))
    @test !isapprox(stored(1.0), stored(1.0 + 1e-10); rtol = 1e-12)
end
