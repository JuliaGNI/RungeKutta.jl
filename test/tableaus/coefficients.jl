using RungeKutta
using Test
using TOML

include("../helpers/registry.jl")

# The reference values are 256-bit `BigFloat` strings, compared at 256 bits (K30).
@test precision(BigFloat) == 256

# The coefficients of every single tableau of the registry against the reference file that
# `scripts/checksum_tableaus.jl` writes: rationals exactly, and the floating-point values within
# 8 eps(T) times the larger of 1 and the largest absolute reference value of the tableau, with
# 2^-255, the eps of 256 bits, as a fixed number for BigFloat.
const REFERENCE = TOML.parsefile(joinpath(@__DIR__, "coefficients.toml"))

rowmajor(a) = vec(permutedims(a))

parse_coefficient(::Type{Float64}, x) = parse(Float64, x)
parse_coefficient(::Type{BigFloat}, x) = BigFloat(x; precision = 256)
function parse_coefficient(::Type{QQ}, x)
    n, d = split(x, "//")
    return parse(BigInt, n) // parse(BigInt, d)
end

ulp(::Type{Float64}) = eps(Float64)
ulp(::Type{BigFloat}) = big(2.0)^-255

# the coefficients of `tab` and the reference sub-table `ref`, as `[a (row-major); b; c]`
values_of(tab) = vcat(rowmajor(tab.a), tab.b, tab.c)
function reference_of(::Type{T}, ref) where {T}
    parse_coefficient.(T, vcat(ref["a"], ref["b"], ref["c"]))
end

@testset "$(rpad("Coefficients: the keys of the reference file",80))" begin
    @test Set(keys(REFERENCE)) == Set(label.(SINGLES))
    for c in SINGLES
        @test haskey(REFERENCE[label(c)], "Rational") == (c in RATIONAL)
    end
end

@testset "$(rpad("Coefficients: every single tableau against its reference",80))" begin
    for c in SINGLES, T in row_types(c)

        tab = build(c, T)
        ref = REFERENCE[label(c)][T == QQ ? "Rational" : string(T)]
        @test length(ref["a"]) == tab.s^2
        @test length(ref["b"]) == length(ref["c"]) == tab.s
        x = values_of(tab)
        r = reference_of(T, ref)
        @test eltype(x) == T
        if T == QQ
            @test x == r
        else
            scale = max(one(T), maximum(abs, r))
            @test all(abs.(x .- r) .<= 8 * ulp(T) * scale)
        end
    end
end
