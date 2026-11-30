using RungeKutta
using Test

using RungeKutta: order

include("../helpers/bigfloat_tableaus.jl")

# The classical order of each BigFloat pair at s = 6 is its stated order. These pairs take 10 to
# 14 s each, because `computed_order` evaluates the bicoloured trees up to order 10; the cases
# with s ≤ 5 are in prk.jl.
@testset "$(rpad("BigFloat partitioned tableaus at s = 6",80))" begin
    _test_bigfloat_pair(PartitionedTableauGauss, 6)

    for f in (TableauLobattoIIIAIIIB, TableauLobattoIIIBIIIA, TableauLobattoIIIAIIIĀ,
        TableauLobattoIIIBIIIB̄, TableauLobattoIIICIIIC̄, TableauLobattoIIIC̄IIIC,
        TableauLobattoIIIDIIID̄, TableauLobattoIIIEIIIĒ, TableauLobattoIIIFIIIF̄,
        TableauLobattoIIIF̄IIIF, TableauLobattoIIIGIIIḠ)
        _test_bigfloat_pair(f, 6)
    end
end
