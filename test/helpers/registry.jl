# The registry of the tabulated tableaus, shared by `test/tableaus/registry.jl`,
# `test/tableaus/observed_order.jl`, `test/tableaus/coefficients.jl` and
# `scripts/checksum_tableaus.jl`: every single tableau and every partitioned pair that the package
# tabulates, the closed forms of their properties, and the table `BROKEN` of the cases that fail at
# the default `rtol` in `BigFloat` because the 256-bit coefficients of their constructors are not
# accurate to `eps(BigFloat)`.

using RungeKutta

const QQ = Rational{BigInt}

# A case is a constructor and its number of stages, or `nothing` for a constructor that takes the
# element type alone.
const Case = Tuple{Function, Union{Int, Nothing}}

build(f, s, ::Type{T}) where {T} = s === nothing ? f(T) : f(T, s)
build((f, s)::Case, ::Type{T}) where {T} = build(f, s, T)
label(f, s) = s === nothing ? string(nameof(f)) : string(nameof(f), "(", s, ")")
label((f, s)::Case) = label(f, s)

# the entries of a matrix row by row, the order of `a` in the reference file of the coefficients
rowmajor(a) = vec(permutedims(a))

# the functions of `TableauList`, each once: the 15 explicit tableaus and 8 implicit ones
const LIST_SINGLES = Function[f for f in unique(values(TableauList))]
const EXPLICIT_SINGLES = Function[
    TableauExplicitEuler, TableauExplicitMidpoint, TableauHeun2, TableauHeun3,
    TableauRalston2, TableauRalston3, TableauRunge, TableauKutta, TableauRK31,
    TableauRK416, TableauRK42, TableauRK438, TableauRK5, TableauSSPRK2, TableauSSPRK3]

# the families and the numbers of stages that the registry covers
const FAMILIES = Pair{Function, UnitRange{Int}}[
    TableauGauss => 1:6,
    TableauRadauIA => 2:6, TableauRadauIB => 2:6, TableauRadauIIA => 2:6,
    TableauRadauIIB => 2:6,
    TableauLobattoIII => 2:6, TableauLobattoIIIA => 2:6, TableauLobattoIIIĀ => 2:6,
    TableauLobattoIIIB => 2:6, TableauLobattoIIIB̄ => 2:6, TableauLobattoIIIC => 2:6,
    TableauLobattoIIIC̄ => 2:6, TableauLobattoIIID => 2:6, TableauLobattoIIID̄ => 2:6,
    TableauLobattoIIIE => 2:6, TableauLobattoIIIĒ => 2:6, TableauLobattoIIIF => 2:6,
    TableauLobattoIIIF̄ => 2:6, TableauLobattoIIIG => 2:6, TableauLobattoIIIḠ => 2:6]

# the partitioned pairs: the exported pair constructors with their numbers of stages, and every
# value of `PartitionedTableauList`
const PAIR_FAMILIES = Pair{Function, UnitRange{Int}}[
    PartitionedTableauGauss => 1:6,
    TableauLobattoIIIAIIIB => 2:6, TableauLobattoIIIBIIIA => 2:6,
    TableauLobattoIIIAIIIĀ => 2:6, TableauLobattoIIIBIIIB̄ => 2:6,
    TableauLobattoIIICIIIC̄ => 2:6, TableauLobattoIIIC̄IIIC => 2:6,
    TableauLobattoIIIDIIID̄ => 2:6, TableauLobattoIIIEIIIĒ => 2:6,
    TableauLobattoIIIFIIIF̄ => 2:6, TableauLobattoIIIF̄IIIF => 2:6,
    TableauLobattoIIIGIIIḠ => 2:6]

const SINGLES = vcat(Case[(f, nothing) for f in LIST_SINGLES],
    Case[(f, s) for (f, r) in FAMILIES for s in r])
const PAIRS = vcat(Case[(f, s) for (f, r) in PAIR_FAMILIES for s in r],
    Case[(f, nothing) for f in unique(values(PartitionedTableauList))])

# The cases whose constructor gives exact coefficients in `Rational{BigInt}`, with every
# denominator of `a`, `b` and `c` below 2^64. The other constructors compute in `BigFloat` and
# rationalise the result.
const RATIONAL = Set{Case}(vcat(
    Case[(f, nothing)
         for f in LIST_SINGLES
         if f ∉ (TableauCrouzeix, TableauIRK3, TableauSRK3)],
    Case[(TableauGauss, 1)],
    Case[(f, 2)
         for f in (TableauLobattoIII, TableauLobattoIIIA, TableauLobattoIIIĀ,
        TableauLobattoIIIB, TableauLobattoIIIB̄, TableauLobattoIIIC, TableauLobattoIIIC̄,
        TableauLobattoIIID, TableauLobattoIIID̄, TableauLobattoIIIE, TableauLobattoIIIĒ)],
    Case[(f, 2)
         for f in (TableauLobattoIIIAIIIB, TableauLobattoIIIBIIIA,
        TableauLobattoIIIAIIIĀ, TableauLobattoIIIBIIIB̄, TableauLobattoIIICIIIC̄,
        TableauLobattoIIIC̄IIIC, TableauLobattoIIIDIIID̄, TableauLobattoIIIEIIIĒ)],
    Case[(PartitionedTableauGauss, 1)]))

# The element types of the rows of a case: `Float64` and `BigFloat` for every case, and
# `Rational{BigInt}` for the cases of `RATIONAL`.
row_types(c::Case) = c in RATIONAL ? (Float64, BigFloat, QQ) : (Float64, BigFloat)

# The single tableaus whose stored nodes are not the row sums of their coefficients, c ≠ A𝟙.
const INCONSISTENT = Set{Case}(Case[(f, 2)
                                    for f in (TableauLobattoIIIB, TableauLobattoIIIĀ,
    TableauLobattoIIIE, TableauLobattoIIIĒ, TableauLobattoIIIF̄, TableauLobattoIIIG,
    TableauLobattoIIIḠ)])

# The route of `computed_order` at `pmax = 10`: the simplifying assumptions where the order is
# above 10.
function expected_route((f, s)::Case)
    s == 6 && f in (TableauGauss, TableauRadauIA, TableauRadauIB, TableauRadauIIA,
        TableauRadauIIB, PartitionedTableauGauss) ? :simplifying_assumptions : :trees
end

# R(∞) of the stability function, in closed form, as a `Rational{BigInt}` with `1//0` for +∞, or
# as a function of the element type for an irrational value.
function closed_rinf((f, s)::Case)
    s === nothing && f in EXPLICIT_SINGLES && return 1 // big(0)
    s === nothing && return Dict{Function, Any}(
        TableauCrankNicolson => big(-1) // 1,
        TableauCrouzeix => T -> 1 - sqrt(T(3)),
        TableauKraaijevangerSpijker => big(1) // 2,
        TableauQinZhang => big(1) // 1,
        TableauImplicitEuler => big(0) // 1,
        TableauImplicitMidpoint => big(-1) // 1,
        TableauIRK3 => big(-1) // 2,
        TableauSRK3 => big(-1) // 1)[f]
    f in (TableauGauss, TableauRadauIB, TableauRadauIIB, TableauLobattoIIID,
        TableauLobattoIIID̄, TableauLobattoIIIE, TableauLobattoIIIĒ, TableauLobattoIIIF,
        TableauLobattoIIIF̄, TableauLobattoIIIG, TableauLobattoIIIḠ) && return big(-1)^s // 1
    f in (TableauRadauIA, TableauRadauIIA, TableauLobattoIIIC) && return big(0) // 1
    f in (TableauLobattoIIIA, TableauLobattoIIIĀ, TableauLobattoIIIB, TableauLobattoIIIB̄) &&
        return big(-1)^(s + 1) // 1
    f in (TableauLobattoIII, TableauLobattoIIIC̄) && return 1 // big(0)
    error("no closed form of R(∞) for $(label(f, s))")
end

# The linear order, the order of the stability function as an approximation of exp, in closed
# form; for a function of `TableauList`, its stated order.
function closed_linear_order((f, s)::Case)
    s === nothing && return RungeKutta.order(f(Float64))
    f in (TableauGauss, TableauRadauIB, TableauRadauIIB, TableauLobattoIIIF,
        TableauLobattoIIIF̄) && return 2s
    f in (TableauRadauIA, TableauRadauIIA) && return 2s - 1
    return 2s - 2
end

# The cases that fail at the default `rtol` in `BigFloat`, by the property that fails, with the
# entry of `KNOWN_ISSUES.md` that measures each. The coefficients of these constructors at 256
# bits differ from a 512-bit build by 12 to 79 707 eps(BigFloat). Every key is tracked by
# JuliaGNI/RungeKutta.jl#66.
const BROKEN = Dict{Tuple{Function, Int, DataType, Symbol}, String}(
    # computed_order of a single tableau
    (TableauRadauIA, 5, BigFloat, :computed_order) => "K26",
    (TableauRadauIA, 6, BigFloat, :computed_order) => "K26",
    (TableauLobattoIIIF, 6, BigFloat, :computed_order) => "K26",
    (TableauLobattoIIIG, 6, BigFloat, :computed_order) => "K36",
    (TableauRadauIB, 6, BigFloat, :computed_order) => "K40",
    (TableauRadauIIB, 6, BigFloat, :computed_order) => "K40",
    (TableauLobattoIIIC̄, 6, BigFloat, :computed_order) => "K40",
    (TableauLobattoIIIF̄, 6, BigFloat, :computed_order) => "K40",
    (TableauLobattoIIIḠ, 6, BigFloat, :computed_order) => "K40",
    # isconsistent
    (TableauRadauIA, 4, BigFloat, :isconsistent) => "K26",
    (TableauRadauIA, 5, BigFloat, :isconsistent) => "K26",
    (TableauRadauIA, 6, BigFloat, :isconsistent) => "K26",
    (TableauRadauIB, 5, BigFloat, :isconsistent) => "K26",
    (TableauLobattoIIIB, 5, BigFloat, :isconsistent) => "K26",
    (TableauLobattoIIIB, 6, BigFloat, :isconsistent) => "K26",
    (TableauLobattoIIIF, 6, BigFloat, :isconsistent) => "K26",
    (TableauRadauIB, 4, BigFloat, :isconsistent) => "K38",
    (TableauRadauIB, 6, BigFloat, :isconsistent) => "K40",
    (TableauRadauIIB, 5, BigFloat, :isconsistent) => "K40",
    (TableauRadauIIB, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIĀ, 5, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIĀ, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIC̄, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIID̄, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIE, 5, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIE, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIĒ, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIF̄, 5, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIF̄, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIG, 5, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIG, 6, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIḠ, 5, BigFloat, :isconsistent) => "K40",
    (TableauLobattoIIIḠ, 6, BigFloat, :isconsistent) => "K40",
    # linear_order
    (TableauLobattoIIIF, 6, BigFloat, :linear_order) => "K16",
    (TableauLobattoIIIC̄, 6, BigFloat, :linear_order) => "K40",
    (TableauLobattoIIIF̄, 6, BigFloat, :linear_order) => "K40",
    (TableauLobattoIIIG, 6, BigFloat, :linear_order) => "K40",
    (TableauLobattoIIIḠ, 6, BigFloat, :linear_order) => "K40",
    # computed_order of a pair
    (TableauLobattoIIIFIIIF̄, 6, BigFloat, :pair_computed_order) => "K36",
    (TableauLobattoIIIF̄IIIF, 6, BigFloat, :pair_computed_order) => "K36",
    (TableauLobattoIIIGIIIḠ, 6, BigFloat, :pair_computed_order) => "K36",
    (TableauLobattoIIICIIIC̄, 6, BigFloat, :pair_computed_order) => "K40",
    (TableauLobattoIIIC̄IIIC, 6, BigFloat, :pair_computed_order) => "K40")

# How often each key of `BROKEN` is looked up; `registry.jl` asserts that each is looked up once.
const BROKEN_REACHED = Dict(k => 0 for k in keys(BROKEN))

# Whether the row of the case `(f, s)` in the element type `T` is broken for the property `prop`.
function isbroken((f, s)::Case, ::Type{T}, prop::Symbol) where {T}
    s === nothing && return false
    k = (f, s, T, prop)
    haskey(BROKEN, k) || return false
    BROKEN_REACHED[k] += 1
    return true
end
