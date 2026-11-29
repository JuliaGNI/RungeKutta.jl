using RungeKutta
using Test
using TOML

import RungeKutta.Tableaus: gauss_coefficients, radau_1_coefficients, radau_2_coefficients,
                            lobatto_nullvector, lobatto_a_coefficients,
                            lobatto_b_coefficients, lobatto_c_coefficients,
                            lobatto_c̄_coefficients, lobatto_d_coefficients,
                            lobatto_e_coefficients, lobatto_f_coefficients,
                            lobatto_g_coefficients

const QQ = Rational{BigInt}

# The coefficient functions of the Gauss, Radau and Lobatto tableaus. Each returns a matrix,
# except `lobatto_nullvector`, which returns a vector.
const MATRIX_FUNCTIONS = (gauss_coefficients, radau_1_coefficients, radau_2_coefficients,
    lobatto_a_coefficients, lobatto_b_coefficients, lobatto_c_coefficients,
    lobatto_c̄_coefficients, lobatto_d_coefficients, lobatto_e_coefficients,
    lobatto_f_coefficients, lobatto_g_coefficients)
const COEFFICIENT_FUNCTIONS = (MATRIX_FUNCTIONS..., lobatto_nullvector)

result_type(f, ::Type{T}) where {T} = f === lobatto_nullvector ? Vector{T} : Matrix{T}

# The default element type of the method with the stage count alone.
default_type(f) = f === lobatto_nullvector ? Float64 : BigFloat

@testset "$(rpad("Coefficient functions: concrete inferred result types",80))" begin
    for f in COEFFICIENT_FUNCTIONS, T in (Float64, Float32, BigFloat, QQ)

        @test Base.return_types(f, (Type{T}, Int)) == [result_type(f, T)]
        for s in (2, 5)
            x = @inferred f(T, s)
            @test x isa result_type(f, T)
            @test length(x) == (f === lobatto_nullvector ? s : s^2)
        end
    end
    for f in COEFFICIENT_FUNCTIONS
        @test Base.return_types(f, (Int,)) == [result_type(f, default_type(f))]
        for s in (2, 5)
            @test @inferred(f(s)) isa result_type(f, default_type(f))
        end
    end
end

@testset "$(rpad("Coefficient functions: stage counts at the edges",80))" begin
    for T in (Float64, Float32, BigFloat, QQ)
        x = @inferred gauss_coefficients(T, 0)
        @test x isa Matrix{T}
        @test size(x) == (0, 0)
        @test gauss_coefficients(T, 1) == reshape([one(T) / 2], 1, 1)
    end
    # With one stage, each Radau and Lobatto function throws the error of its own guard; with no
    # stage, the quadrature rule or the power of a negative stage count throws a DomainError.
    for f in COEFFICIENT_FUNCTIONS
        f === gauss_coefficients && continue
        @test_throws r"^(Radau|Lobatto) (\S+ coefficients|nullvector) for one stage (is|are) not defined\.$" f(
            Float64, 1)
        @test_throws r"^DomainError with -1:\n" f(Float64, 0)
    end
end

# The tableau whose constructor takes its coefficients `a` from each matrix function. The
# constructor calls the function at 512 bits and rounds each entry once to 256 bits, and
# `coefficients.toml` holds these 256-bit values.
const REFERENCE = TOML.parsefile(joinpath(@__DIR__, "coefficients.toml"))
const TABLEAU_OF = (
    gauss_coefficients => "TableauGauss", radau_1_coefficients => "TableauRadauIA",
    radau_2_coefficients => "TableauRadauIIA", lobatto_a_coefficients => "TableauLobattoIIIA",
    lobatto_b_coefficients => "TableauLobattoIIIB", lobatto_c_coefficients => "TableauLobattoIIIC",
    lobatto_c̄_coefficients => "TableauLobattoIII", lobatto_d_coefficients => "TableauLobattoIIID",
    lobatto_e_coefficients => "TableauLobattoIIIE", lobatto_f_coefficients => "TableauLobattoIIIF",
    lobatto_g_coefficients => "TableauLobattoIIIG")

# The coefficients in `BigFloat` at the caller's precision of 256 bits against the reference
# values. Over s = 2 … 10 a coefficient function at 256 bits agrees with the same computation at
# 512 bits to 2^-220 relative to the largest entry or one, whichever is larger; 2^-200 bounds
# that with a margin, and a value rounded to `Float64` on the way is off by about 2^-53.
# `lobatto_nullvector` has no reference value: it is compared with its own computation at 512
# bits, which shows only that no step loses the caller's precision.
@testset "$(rpad("Coefficient functions: BigFloat values at the caller's precision",80))" begin
    @test precision(BigFloat) == 256
    bound(y) = big(2.0)^-200 * max(1, maximum(abs, y))
    for (f, name) in TABLEAU_OF, s in 2:6

        x = f(BigFloat, s)
        y = BigFloat.(REFERENCE["$name($s)"]["BigFloat"]["a"]; precision = 256)
        @test eltype(x) == BigFloat
        @test precision(first(x)) == 256
        @test length(y) == s^2
        @test maximum(abs, vec(permutedims(x)) .- y) <= bound(y)
    end
    for s in 2:6
        x = lobatto_nullvector(BigFloat, s)
        y = setprecision(BigFloat, 512) do
            lobatto_nullvector(BigFloat, s)
        end
        @test precision(first(x)) == 256
        @test maximum(abs, x .- y) <= bound(y)
    end
end

@testset "$(rpad("Simplifying assumptions C and D: concrete inferred result types",80))" begin
    for T in (Float64, BigFloat, QQ)
        c = T[0, 1 // 3, 1 // 2, 1]
        b = T[1 // 8, 3 // 8, 3 // 8, 1 // 8]
        a = @inferred solve_simplifying_assumption_c(c)
        @test a isa Matrix{T}
        @test size(a) == (4, 4)
        ā = @inferred solve_simplifying_assumption_d(b, c)
        @test ā isa Matrix{T}
        @test size(ā) == (4, 4)
        for T₀ in (Float64, BigFloat, QQ)
            @test Base.return_types(solve_simplifying_assumption_c, (Vector{T₀},)) ==
                  [Matrix{T₀}]
            @test Base.return_types(solve_simplifying_assumption_d,
                (Vector{T₀}, Vector{T₀})) == [Matrix{T₀}]
        end
        if T == QQ
            # C(4) and D(4) hold exactly.
            for k in 1:4
                @test a * c .^ (k - 1) == c .^ k ./ k
                @test transpose(b .* c .^ (k - 1)) * ā == transpose(b .* (1 .- c .^ k) ./ k)
            end
        end
        for x in (solve_simplifying_assumption_c(T[]),
            solve_simplifying_assumption_d(T[], T[]))
            @test x isa Matrix{T}
            @test size(x) == (0, 0)
        end
    end
    # Integer weights and nodes give floating-point coefficients.
    @test solve_simplifying_assumption_c([0, 1]) == [0.0 0.0; 0.5 0.5]
    @test solve_simplifying_assumption_d([1, 1], [0, 1]) == [0.5 0.0; 0.5 0.0]
end
