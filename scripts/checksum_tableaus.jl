using RungeKutta
using TOML

# The full-precision `a`, `b` and `c` coefficients of every single tableau of the registry in
# `test/helpers/registry.jl`: each function of `TableauList` once, and the Gauss, Radau and Lobatto
# families for the numbers of stages that the registry covers. The script has two modes.
#
#   julia --project=<env> scripts/checksum_tableaus.jl
#
# prints the coefficients in Float64 and BigFloat. Run it on two commits and diff the output:
# identical output means that the coefficients are bit-identical.
#
#   julia --project=<env> scripts/checksum_tableaus.jl test/tableaus/coefficients.toml
#
# writes the reference file of `test/tableaus/coefficients.jl`: one table per tableau, keyed by
# its label, with the sub-tables `Float64`, `BigFloat` and, for the tableaus of the rational list,
# `Rational`. Each sub-table holds `a` (row-major), `b` and `c` as strings: `repr` of a `Float64`,
# `string` of a 256-bit `BigFloat`, and `"n//d"` of a `Rational{BigInt}`.

include(joinpath(@__DIR__, "..", "test", "helpers", "registry.jl"))

precision(BigFloat) == 256 ||
    error("the reference values are written at the BigFloat precision 256")

rowmajor(a) = vec(permutedims(a))

coefficient_string(x::Float64) = repr(x)
coefficient_string(x::BigFloat) = string(x)
coefficient_string(x::Rational{BigInt}) = string(numerator(x), "//", denominator(x))

function coefficient_table(tab)
    Dict("a" => coefficient_string.(rowmajor(tab.a)),
        "b" => coefficient_string.(tab.b),
        "c" => coefficient_string.(tab.c))
end

if isempty(ARGS)
    for case in SINGLES, T in (Float64, BigFloat)

        tab = build(case, T)
        println(label(case), "{", T, "}")
        println("  a = ", repr(tab.a))
        println("  b = ", repr(tab.b))
        println("  c = ", repr(tab.c))
    end
else
    reference = Dict{String, Any}()
    for case in SINGLES
        entry = Dict{String, Any}(
            "Float64" => coefficient_table(build(case, Float64)),
            "BigFloat" => coefficient_table(build(case, BigFloat)))
        case in RATIONAL && (entry["Rational"] = coefficient_table(build(case, QQ)))
        reference[label(case)] = entry
    end
    open(ARGS[1], "w") do io
        println(io, "# The coefficients of the single tableaus of the registry, written by")
        println(io, "# scripts/checksum_tableaus.jl.")
        println(io, "# Julia ", VERSION, ", RungeKutta ", pkgversion(RungeKutta),
            ", BigFloat precision ", precision(BigFloat))
        println(io)
        TOML.print(io, reference; sorted = true)
    end
end
