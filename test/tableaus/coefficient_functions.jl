using RungeKutta
using Test
using LinearAlgebra: normalize

include("../helpers/registry.jl")
include("../helpers/reference_coefficients.jl")

import RungeKutta.Tableaus: gauss_coefficients, radau_1_coefficients, radau_2_coefficients,
                            lobatto_nullvector, lobatto_a_coefficients,
                            lobatto_b_coefficients, lobatto_c_coefficients,
                            lobatto_c̄_coefficients, lobatto_d_coefficients,
                            lobatto_e_coefficients, lobatto_f_coefficients,
                            lobatto_g_coefficients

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

        # The query takes the type that a call `f(T, s)` with a constant `T` passes,
        # `Core.Typeof(T)`: `Type{T}` up to Julia 1.13, `Core.TypeEgal{T}` from 1.14 on. Such
        # a call infers the concrete type on Julia 1.14 too. With the signature `Type{T}`, as
        # from a caller that holds `T` in a field of type `Type{T}`, Julia 1.14 infers `Any` for
        # eight of these functions, through the node and weight functions of QuadratureRules.
        @test Base.return_types(f, (Core.Typeof(T), Int)) == [result_type(f, T)]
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
# `lobatto_nullvector` is compared with the closed forms of the null vector for s = 2 … 5, of unit
# length with a positive first entry, evaluated at 256 bits.
@testset "$(rpad("Coefficient functions: BigFloat values at the caller's precision",80))" begin
    @test precision(BigFloat) == 256
    entry_bound(y) = big(2.0)^-200 * max(1, maximum(abs, y))
    for (f, name) in TABLEAU_OF, s in 2:6

        x = f(BigFloat, s)
        y = parse_coefficient.(BigFloat, REFERENCE["$name($s)"]["BigFloat"]["a"])
        @test eltype(x) == BigFloat
        @test precision(first(x)) == 256
        @test length(y) == s^2
        @test maximum(abs, rowmajor(x) .- y) <= entry_bound(y)
    end
    r5 = sqrt(big(5))
    NULLVECTOR = Dict(2 => BigFloat[1, -1], 3 => BigFloat[1, -2, 1],
        4 => BigFloat[1, -r5, r5, -1], 5 => BigFloat[3, -7, 8, -7, 3])
    for (s, d) in NULLVECTOR
        x = lobatto_nullvector(BigFloat, s)
        y = normalize(d)
        @test x isa Vector{BigFloat}
        @test precision(first(x)) == 256
        @test maximum(abs, x .- y) <= entry_bound(y)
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
    # Integer weights and nodes give floating-point coefficients, also with no stage.
    @test solve_simplifying_assumption_c([0, 1]) == [0.0 0.0; 0.5 0.5]
    @test solve_simplifying_assumption_d([1, 1], [0, 1]) == [0.5 0.0; 0.5 0.0]
    for x in (@inferred(solve_simplifying_assumption_c(Int[])),
        @inferred(solve_simplifying_assumption_d(Int[], Int[])))
        @test x isa Matrix{Float64}
        @test size(x) == (0, 0)
    end
    # An abstract element type with no stage gives an empty matrix of that type.
    for T in (Any, Real)
        for x in (solve_simplifying_assumption_c(T[]), solve_simplifying_assumption_d(T[], T[]))
            @test x isa Matrix{T}
            @test size(x) == (0, 0)
        end
    end
    # An abstract element type with stages gives the matrix that `vcat` and `hcat` build from
    # the solves, with the element type that they promote to.
    for T in (Integer, Signed)
        x = solve_simplifying_assumption_c(T[0, 1])
        @test x isa Matrix{Float64}
        @test x == [0.0 0.0; 0.5 0.5]
    end
    x = solve_simplifying_assumption_d(Integer[1, 1], Integer[0, 1])
    @test x isa Matrix{Float64}
    @test x == [0.5 0.0; 0.5 0.0]
    # The rational node makes the solves round differently from those of the `Float64` nodes.
    x = solve_simplifying_assumption_c(Real[0, 1 // 2, 1])
    @test x isa Matrix{Float64}
    @test isapprox(x, solve_simplifying_assumption_c([0.0, 0.5, 1.0]); rtol = 8eps())
    x = solve_simplifying_assumption_c(Any[0, 1])
    @test x isa Matrix{Float64}
    @test x == [0.0 0.0; 0.5 0.5]
    for x in (solve_simplifying_assumption_c(Real[1 // 2]),
        solve_simplifying_assumption_d(Real[1], Real[1 // 2]))
        @test size(x) == (1, 1)
        @test x == fill(0.5, 1, 1)
    end
    b, c = [1 / 6, 2 / 3, 1 / 6], [0.0, 0.5, 1.0]
    x = solve_simplifying_assumption_c(Vector{Any}(c))
    @test x isa Matrix{Float64}
    @test x == solve_simplifying_assumption_c(c)
    x = solve_simplifying_assumption_d(Vector{Any}(b), Vector{Any}(c))
    @test x isa Matrix{Float64}
    @test x == solve_simplifying_assumption_d(b, c)
end

@testset "$(rpad("Lobatto null vector: an abstract element type",80))" begin
    x = lobatto_nullvector(AbstractFloat, 3)
    @test x isa Vector{AbstractFloat}
    @test x == lobatto_nullvector(BigFloat, 3)
end
