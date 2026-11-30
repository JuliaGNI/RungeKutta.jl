using RungeKutta
using Test

include("../helpers/bigfloat_tableaus.jl")
include("../helpers/lobatto_precision.jl")

import LinearAlgebra

_test_lobatto_precision()

# The linear order of a tableau: the largest q with bᵀA^(k-1)𝟙 = 1/k! for k = 1, …, q, which is
# the order of its stability function as an approximation of exp(z). The coefficients are
# BigFloat; a condition that holds exactly leaves a residual at the rounding level of BigFloat,
# far below √eps(BigFloat) / k!, and a condition that fails leaves one far above it.
function _linear_order(tab::Tableau{BigFloat})
    v = ones(BigFloat, tab.s)
    for k in 1:(2tab.s + 2)
        target = 1 / factorial(big(k))
        abs(LinearAlgebra.dot(tab.b, v) - target) > sqrt(eps(BigFloat)) * target &&
            return k - 1
        v = tab.a * v
    end
    return 2tab.s + 2
end

@testset "$(rpad("Classical and linear order of Lobatto IIIF, IIIF̄, IIIG, IIIḠ",80))" begin
    for s in 2:4
        for f in (TableauLobattoIIIF, TableauLobattoIIIF̄, TableauLobattoIIIG, TableauLobattoIIIḠ)
            @test order(f(s)) == 2s - 2

            tab = f(BigFloat, s)
            @test eltype(tab) == BigFloat
            @test order(tab) == 2s - 2
            @test tab.R∞ == (-1)^s

            # the Lobatto weights satisfy B(2s - 2) and not B(2s - 1)
            for k in 1:(2s - 2)
                @test check_order_conditions_b(tab, k)
            end
            @test !check_order_conditions_b(tab, 2s - 1)
        end

        @test _linear_order(TableauLobattoIIIF(BigFloat, s)) == 2s
        @test _linear_order(TableauLobattoIIIF̄(BigFloat, s)) == 2s
        @test _linear_order(TableauLobattoIIIG(BigFloat, s)) == 2s - 2
        @test _linear_order(TableauLobattoIIIḠ(BigFloat, s)) == 2s - 2
    end
end

@testset "$(rpad("BigFloat Lobatto tableaus",80))" begin
    for f in (TableauLobattoIII, TableauLobattoIIIA, TableauLobattoIIIĀ, TableauLobattoIIIB,
        TableauLobattoIIIB̄, TableauLobattoIIIC, TableauLobattoIIIC̄, TableauLobattoIIID,
        TableauLobattoIIID̄, TableauLobattoIIIE, TableauLobattoIIIĒ, TableauLobattoIIIF,
        TableauLobattoIIIF̄, TableauLobattoIIIG, TableauLobattoIIIḠ)
        for s in 2:6
            _test_bigfloat_tableau(f, s)
        end

        _test_bigfloat_precision(f, 6)
    end

    for f in (TableauLobattoIIIB, TableauLobattoIIIF, TableauLobattoIIIG)
        for p in (128, 512)
            _test_bigfloat_orders_at(f, 6, p)
        end
    end
end

# The working precision 2p holds the loss of Lobatto IIIF with more stages than the tests above
# reach: at 256 bits and twelve stages, each entry is within eps(BigFloat) of the entry built at
# 1024 bits with 2p, and a working precision of p plus 32 bits leaves an entry about
# 1000 eps(BigFloat) away.
@testset "$(rpad("BigFloat Lobatto IIIF with twelve stages",80))" begin
    setprecision(BigFloat, 256) do
        tab = TableauLobattoIIIF(BigFloat, 12)
        exact = setprecision(() -> TableauLobattoIIIF(BigFloat, 12), BigFloat, 1024)
        for (x, y) in ((tab.a, exact.a), (tab.b, exact.b), (tab.c, exact.c))
            @test maximum(abs.(x .- y)) <= eps(BigFloat)
        end
    end
end
