using RungeKutta
using Test

using RungeKutta: order

# The classical order of a BigFloat pair at s = 6 and 256 bits is its stated order, for the pair
# and for each of its two tableaus. The pair is built and judged at one precision, because the
# default rtol of the diagnostics follows the current precision. These pairs take 10 to 14 s
# each, because `computed_order` evaluates the bicoloured trees up to order 10; the cases with
# s ≤ 5 are in prk.jl.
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

@testset "$(rpad("BigFloat partitioned tableaus at s = 6",80))" begin
    _test_bigfloat_pair(PartitionedTableauGauss, 6)

    for f in (TableauLobattoIIIAIIIB, TableauLobattoIIIBIIIA, TableauLobattoIIIAIIIĀ,
        TableauLobattoIIIBIIIB̄, TableauLobattoIIICIIIC̄, TableauLobattoIIIC̄IIIC,
        TableauLobattoIIIDIIID̄, TableauLobattoIIIEIIIĒ, TableauLobattoIIIFIIIF̄,
        TableauLobattoIIIF̄IIIF, TableauLobattoIIIGIIIḠ)
        _test_bigfloat_pair(f, 6)
    end
end
