# The reference coefficients of the tabulated tableaus, which `scripts/checksum_tableaus.jl` writes
# to `test/tableaus/coefficients.toml`, and the parse of one entry, shared by
# `test/tableaus/coefficients.jl` and `test/tableaus/coefficient_functions.jl`.

using TOML

const REFERENCE = TOML.parsefile(joinpath(@__DIR__, "..", "tableaus", "coefficients.toml"))

parse_coefficient(::Type{Float64}, x) = parse(Float64, x)
parse_coefficient(::Type{BigFloat}, x) = BigFloat(x; precision = 256)
function parse_coefficient(::Type{Rational{BigInt}}, x)
    n, d = split(x, "//")
    return parse(BigInt, n) // parse(BigInt, d)
end
