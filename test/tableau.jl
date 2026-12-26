using RungeKutta
using Random
using Test

Random.seed!(1234)

using RungeKutta: name, order, eachstage, nstages, coefficients, weights, nodes, to_array,
                  to_file, from_file

import GeometricBase
import QuadratureRules

@testset "$(rpad("Tableau",80))" begin

    # The accessors are methods on the generic functions GeometricBase declares, not
    # RungeKutta-local functions of the same name. Otherwise they would resolve to
    # nothing as soon as another package of the ecosystem is in scope alongside this
    # one, which is what QuadratureRules stands in for here.
    @test coefficients === GeometricBase.coefficients
    @test nodes === GeometricBase.nodes
    @test weights === GeometricBase.weights

    @test QuadratureRules.nodes === GeometricBase.nodes
    @test QuadratureRules.weights === GeometricBase.weights

    let tab = TableauGauss(3)
        @test nodes(tab) == tab.c
        @test weights(tab) == tab.b
        @test coefficients(tab) == tab.a
    end

    for s in 1:5
        for T in (Float64, BigFloat)
            a = rand(T, s, s)
            b = rand(T, s)
            c = rand(T, s)

            tab1 = Tableau(:Test, 2s, a, b, c)
            tab2 = Tableau(:Test, 2s, s, a, b, c)
            tab3 = Tableau{T}(:Test, 2s, a, b, c)
            tab4 = Tableau{T}(:Test, 2s, s, a, b, c)
            tabϵ = Tableau(:Test, 2s, a .+ 4eps(T) .* rand(T, s, s),
                b .+ 4eps(T) .* rand(T, s),
                c .+ 4eps(T) .* rand(T, s))

            @test tab1 ≈ tab2 ≈ tab3 ≈ tab4
            @test tab1 == tab2 == tab3 == tab4
            @test hash(tab1) == hash(tab2) == hash(tab3) == hash(tab4)

            @test tab1 ≈ tabϵ
            @test tab1 != tabϵ
            @test hash(tab1) != hash(tabϵ)

            @test isequal(tab1, tab2)
            @test isequal(tab1, tab3)
            @test isequal(tab1, tab4)
            @test !isequal(tab1, tabϵ)

            @test eltype(tab1) == eltype(tab2) == eltype(tab3) == eltype(tab4) == T

            @test name(tab1) == :Test
            @test order(tab1) == 2s
            @test eachstage(tab1) == 1:s
            @test nstages(tab1) == s
            @test coefficients(tab1) == a
            @test weights(tab1) == b
            @test nodes(tab1) == c

            @test ismissing(tab1.R∞)
            @test ismissing(tab2.R∞)
            @test ismissing(tab3.R∞)
            @test ismissing(tab4.R∞)

            @test tab1.a == tab2.a == tab3.a == tab4.a == a
            @test tab1.b == tab2.b == tab3.b == tab4.b == b
            @test tab1.c == tab2.c == tab3.c == tab4.c == c

            @test tab1.â == tab2.â == tab3.â == tab4.â == zero(a)
            @test tab1.b̂ == tab2.b̂ == tab3.b̂ == tab4.b̂ == zero(b)
            @test tab1.ĉ == tab2.ĉ == tab3.ĉ == tab4.ĉ == zero(c)

            @test tab1 == Tableau(tab1.name, tab1.o, to_array(tab1))
            @test tab1 == Tableau(tab1.name, tab1.o, convert(Matrix, tab1))
            @test tab1 == Tableau(tab1.name, tab1.o, convert(Array, tab1))
            @test tab1 ==
                  convert(Tableau, convert(Matrix, tab1); name = tab1.name, o = tab1.o)
            @test tab1 ==
                  convert(Tableau, convert(Array, tab1); name = tab1.name, o = tab1.o)
            @test convert(Matrix, tab1) == convert(Matrix{T}, tab1)
            @test convert(Array, tab1) == convert(Array{T}, tab1)

            @test startswith(repr(tab1), "\nRunge-Kutta Tableau")
            @test startswith(repr(MIME("text/markdown"), tab1), "Runge-Kutta Tableau")
        end

        T1 = BigFloat
        T2 = Float64

        a = rand(T1, s, s)
        b = rand(T1, s)
        c = rand(T1, s)

        tab1 = Tableau{T1}(:Test, 2s, s, a, b, c)
        tab2 = Tableau{T2}(:Test, 2s, s, a, b, c)

        @test tab2.â == T2.(tab1.a .- tab2.a)
        @test tab2.b̂ == T2.(tab1.b .- tab2.b)
        @test tab2.ĉ == T2.(tab1.c .- tab2.c)

        tmp = mktempdir()
        to_file(tmp, tab2)
        tabf = from_file(tmp, "Test")
        rm(tmp, recursive = true)

        @test tabf.o == tab2.o
        @test tabf.s == tab2.s
        @test tabf.a == tab2.a
        @test tabf.b == tab2.b
        @test tabf.c == tab2.c
    end

    # `from_file` does not evaluate the third word of a header, so a word that does not
    # parse, or names nothing, or would define a global, is read past like any other.
    for word in (")", "rk_undefined_type_name", "rk_from_file_probe=1")
        tab = TableauGauss(2)
        tmp = mktempdir()
        to_file(tmp, tab)
        file = joinpath(tmp, string(tab.name, ".tsv"))
        lines = readlines(file)
        lines[1] = string("# ", tab.o, " ", tab.s, " ", word)
        write(file, join(lines, "\n") * "\n")
        tabf = from_file(tmp, string(tab.name))
        rm(tmp, recursive = true)

        @test tabf.o == tab.o
        @test tabf.s == tab.s
        @test tabf.a == tab.a
        @test tabf.b == tab.b
        @test tabf.c == tab.c
    end
    @test !isdefined(Main, :rk_from_file_probe)

    # The heading line of the `text/markdown` output is printed as text, so a name with an
    # underscore keeps it literally and is not turned into emphasis.
    gauss = TableauGauss(2)
    underscored = Tableau(:my_tab_name, gauss.o, gauss.a, gauss.b, gauss.c)
    @test first(split(repr("text/markdown", gauss), '\n')) ==
          "Runge-Kutta Tableau Gauss with 2 stages and order 4:"
    @test startswith(repr("text/markdown", gauss),
        "Runge-Kutta Tableau Gauss with 2 stages and order 4:\n```math\n")
    @test first(split(repr("text/markdown", underscored), '\n')) ==
          "Runge-Kutta Tableau my_tab_name with 2 stages and order 4:"
end

@testset "$(rpad("Tableau: comparisons with a stored R∞",80))" begin
    gauss = TableauGauss(2)
    stored(r) = Tableau(:x, gauss.o, gauss.a, gauss.b, gauss.c; R∞ = r)
    none = Tableau(:x, gauss.o, gauss.a, gauss.b, gauss.c)

    # a stored R∞ against none compares unequal, and each comparison returns a Bool
    @test (stored(1) == none) === false
    @test isequal(stored(1), none) === false
    @test isapprox(stored(1), none) === false
    @test isapprox(none, stored(1)) === false

    @test stored(Inf) == stored(Inf)
    @test isequal(stored(Inf), stored(Inf))
    @test stored(1) != stored(-1)
    @test !isapprox(stored(Inf), stored(1.0))

    # `isapprox` compares R∞ with the tolerance it is given
    @test stored(1.0) != stored(1.0 + 1e-10)
    @test isapprox(stored(1.0), stored(1.0 + 1e-10))
    @test !isapprox(stored(1.0), stored(1.0 + 1e-10); rtol = 1e-12)
    @test isapprox(TableauCrouzeix(Float32), TableauCrouzeix(Float64); rtol = 1e-5)
end
