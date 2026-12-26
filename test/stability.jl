using RungeKutta
using Test

import LinearAlgebra: I
import SymPyPythonCall

include("helpers/symtype.jl")
include("helpers/allocations.jl")

const RB = Rational{BigInt}

# The tableaus that the tests build by hand, each in the element type `T` of its scenario.
θmethod(::Type{T}, θ) where {T} = Tableau{T}(:θ, 1, [0 0; (1 - θ) θ], [1 - θ, θ], [0, 1])
zerotableau(::Type{T}) where {T} = Tableau{T}(:zero, 1, [0;;], [0], [0])
poletableau(::Type{T}) where {T} = Tableau{T}(:pole, 1, [-1;;], [-1], [-1])
inconsistent(::Type{T}) where {T} = Tableau{T}(:inconsistent, 1, [0;;], [1 // 2], [0])
function rkc2(::Type{T}) where {T}
    Tableau{T}(:rkc2, 1, [0 0; 1//4 0], [1 // 2, 1 // 2], [0, 1 // 4])
end

# The coefficients of the (k, j)-Padé approximation of exp(z), padded with zeros to length n.
function pade(k, j, n)
    f = factorial ∘ big
    p = [f(k + j - i) * f(k) // (f(k + j) * f(i) * f(k - i)) for i in 0:k]
    q = [(-1)^i * f(k + j - i) * f(j) // (f(k + j) * f(i) * f(j - i)) for i in 0:j]
    return vcat(p, zeros(RB, n - k - 1)), vcat(q, zeros(RB, n - j - 1))
end

# R(z) = 1 + z bᵀ(I − zA)⁻¹𝟙, solved in the complex type of z.
function resolvent(tab, z)
    A = Matrix{typeof(z)}(tab.a)
    b = Vector{typeof(z)}(tab.b)
    return 1 + z * sum(b .* ((I - z * A) \ ones(typeof(z), tab.s)))
end

# The root of the polynomial with ascending coefficients c, by Newton's method at 512 bits.
function newton_root(c, x0)
    setprecision(BigFloat, 512) do
        p = BigFloat.(c)
        dp = [k * p[k + 1] for k in 1:(length(p) - 1)]
        x = BigFloat(x0)
        for _ in 1:200
            x -= evalpoly(x, p) / evalpoly(x, dp)
        end
        x
    end
end

# |x - y| within n ULPs, in the coarser of the precisions of x and y (a 512-bit reference keeps its
# precision under `BigFloat(y)`).
within(x, y, n) = abs(x - y) <= n * max(eps(abs(x)), eps(abs(y)))

# x has the type and the value of v; `===` compares two `BigFloat`s by identity, not by value.
isvalue(x, v) = x isa typeof(v) && x == v

const families_lo = (TableauRadauIA, TableauRadauIIA, TableauRadauIB, TableauLobattoIII,
    TableauLobattoIIIA, TableauLobattoIIIC, TableauLobattoIIIF, TableauLobattoIIIG)

@testset "$(rpad("The stability function",80))" begin
    # closed forms in exact arithmetic
    for (tab, P, Q) in (
        (TableauExplicitEuler(RB), [1, 1], [1, 0]),
        (TableauImplicitEuler(RB), [1, 0], [1, -1]),
        (TableauImplicitMidpoint(RB), [1, 1 // 2], [1, -1 // 2]),
        (TableauCrankNicolson(RB), [1, 1 // 2, 0], [1, -1 // 2, 0]),
        (TableauRK4(RB), [1, 1, 1 // 2, 1 // 6, 1 // 24], [1, 0, 0, 0, 0]))
        R = stability_function(tab)
        @test R isa StabilityFunction{RB}
        @test R.P isa Vector{RB}
        @test R.Q isa Vector{RB}
        @test length(R.P) == length(R.Q) == tab.s + 1
        @test R.P == P
        @test R.Q == Q
    end

    # the Padé coefficients of the collocation families
    for s in 1:4,
        (family, k, j) in ((TableauGauss, s, s), (TableauRadauIIA, s - 1, s),
            (TableauLobattoIIIA, s - 1, s - 1), (TableauLobattoIIIC, s - 2, s))

        family == TableauGauss || s ≥ 2 || continue
        R = stability_function(family(BigFloat, s))
        P, Q = pade(k, j, s + 1)
        @test R isa StabilityFunction{BigFloat}
        @test all(abs.(R.P .- P) .<= 1e-70)
        @test all(abs.(R.Q .- Q) .<= 1e-70)
    end
    for T in (Float64, Float32), s in 1:4

        R = stability_function(TableauGauss(T, s))
        P, Q = pade(s, s, s + 1)
        @test R isa StabilityFunction{T}
        @test all(within.(R.P, T.(P), 16))
        @test all(within.(R.Q, T.(Q), 16))
    end

    # the quotient against the resolvent, on every tabulated tableau
    tabs = Any[tab(BigFloat) for tab in TableauList]
    for s in 2:4,
        family in (TableauGauss, TableauRadauIA, TableauRadauIIA, TableauLobattoIIIA,
            TableauLobattoIIIC, TableauLobattoIIIF, TableauLobattoIIIG)

        push!(tabs, family(BigFloat, s))
    end
    for tab in tabs,
        z in (complex(BigFloat(-3) / 10, BigFloat(7) / 10), complex(BigFloat(-5) / 2))

        R = stability_function(tab)
        ref = resolvent(tab, z)
        @test abs(R(z) - ref) <= 1e-60 * abs(ref)
    end

    # R(z) at a real and a complex z in Float64, and at a rational z, each in the type of z
    R = stability_function(TableauRK4(Float64))
    for z in (-0.7, 2.3, complex(-0.3, 0.7), complex(-2.5, 1.5))
        ref = resolvent(TableauRK4(BigFloat), big(z))
        @test R(z) isa typeof(z)
        @test within(real(R(z)), Float64(real(ref)), 16)
        @test within(imag(R(z)), Float64(imag(ref)), 16)
    end
    R = stability_function(TableauImplicitMidpoint(RB))
    for z in (3 // big(5), -7 // big(2))
        @test R(z) isa RB
        @test R(z) == (1 + z / 2) / (1 - z / 2)
    end

    # symbolic coefficients
    R = stability_function(TableauGauss(symtype(), 2))
    @test R isa StabilityFunction{symtype()}
    @test all(iszero, SymPyPythonCall.simplify.(R.P .- [1, 1 // 2, 1 // 12]))
    @test all(iszero, SymPyPythonCall.simplify.(R.Q .- [1, -1 // 2, 1 // 12]))

    # a coefficient that is not finite
    for tab in (Tableau(:bad, 1, [NaN;;], [1.0], [0.0]), Tableau(
        :bad, 1, [0.0;;], [Inf], [0.0]))
        @test_throws r"^ArgumentError: the tableau has a coefficient that is not finite$" stability_function(tab)
        for f in (linear_order, isalgebraicallystable, imaginary_stability_interval ∘
                                                       PartitionedTableau)
            @test_throws r"^ArgumentError: the tableau has a coefficient that is not finite$" f(tab)
        end
        for pair in (PartitionedTableau(:x, tab, TableauExplicitEuler()),
            PartitionedTableau(:x, TableauExplicitEuler(), tab))
            @test_throws r"^ArgumentError: the tableau has a coefficient that is not finite$" imaginary_stability_interval(pair)
        end
    end
end

@testset "$(rpad("R(∞), the linear order and the Padé type",80))" begin
    # R(∞) of the closed forms
    for (tab, R∞) in ((TableauExplicitEuler(RB), 1 // 0), (TableauRK4(RB), 1 // 0),
        (TableauImplicitEuler(RB), 0), (TableauImplicitMidpoint(RB), -1),
        (TableauCrankNicolson(RB), -1), (zerotableau(RB), 1))
        r = stability_at_infinity(tab)
        @test r isa RB
        @test r == R∞
    end

    # R(∞) of the families, with round-off in the zero coefficients
    for T in (BigFloat, Float64)
        tol(x) = T == BigFloat ? 1e-70 : 16 * eps(Float64) * abs(x)
        for s in 1:4
            r = stability_at_infinity(TableauGauss(T, s))
            @test r isa T
            @test abs(r - (-1)^s) <= tol((-1)^s)
        end
        for s in 2:4
            for (family, R∞) in ((TableauRadauIB, (-1)^s), (
                TableauLobattoIIIA, (-1)^(s - 1)))
                r = stability_at_infinity(family(T, s))
                @test r isa T
                @test abs(r - R∞) <= tol(R∞)
            end
            for family in (TableauRadauIA, TableauRadauIIA, TableauLobattoIIIC)
                r = stability_at_infinity(family(T, s))
                @test r isa T
                @test iszero(r)
            end
            r = stability_at_infinity(TableauLobattoIII(T, s))
            @test r isa T
            @test r == T(Inf)
        end
    end

    # a small coefficient that is not round-off
    for θ in (1e-8, 1e8)
        r = stability_at_infinity(θmethod(Float64, θ))
        @test r isa Float64
        @test within(r, Float64(-(1 - big(θ)) / big(θ)), 16)
    end
    # in a rational type nothing counts as zero that is not 0
    θ = 1 // big(10)^30
    @test stability_at_infinity(θmethod(RB, θ)) == -(1 - θ) / θ

    # the linear order and the Padé type
    for T in (BigFloat, Float64), s in 1:4

        @test linear_order(TableauGauss(T, s)) === 2s
        @test pade_type(TableauGauss(T, s)) === (s, s)
    end
    for s in 2:4
        for (family, q, type) in ((TableauRadauIB, 2s, (s, s)), (
            TableauLobattoIIIF, 2s, (s, s)),
            (TableauRadauIA, 2s - 1, (s - 1, s)), (TableauRadauIIA, 2s - 1, (s - 1, s)),
            (TableauLobattoIIIA, 2s - 2, (s - 1, s - 1)),
            (TableauLobattoIIIC, 2s - 2, (s - 2, s)), (TableauLobattoIIIG, 2s - 2, nothing))
            tab = family(BigFloat, s)
            @test linear_order(tab) === q
            @test pade_type(tab) === type
        end
    end
    for (tab, q, type) in ((TableauExplicitEuler(RB), 1, (1, 0)),
        (TableauImplicitEuler(RB), 1, (0, 1)), (TableauKutta(RB), 3, (3, 0)),
        (TableauRK4(RB), 4, (4, 0)), (TableauRK5(RB), 5, nothing), (
        zerotableau(RB), 0, (0, 0)),
        (inconsistent(RB), 0, nothing))
        @test linear_order(tab) === q
        @test pade_type(tab) === type
    end
end

@testset "$(rpad("A- and L-stability",80))" begin
    # A-stable and L-stable tableaus
    for (T, s) in ((BigFloat, 1), (BigFloat, 2), (BigFloat, 3), (BigFloat, 4), (Float64, 1),
        (Float64, 2), (Float64, 3), (Float64, 4))
        @test isastable(TableauGauss(T, s))
        @test !islstable(TableauGauss(T, s))
    end
    for s in 2:4
        for family in (TableauRadauIA, TableauRadauIIA, TableauLobattoIIIC)
            @test isastable(family(BigFloat, s))
            @test islstable(family(BigFloat, s))
        end
        @test isastable(TableauLobattoIIIA(BigFloat, s))
        @test !islstable(TableauLobattoIIIA(BigFloat, s))
    end
    for tab in (TableauImplicitEuler(RB), θmethod(RB, 1))
        @test isastable(tab)
        @test islstable(tab)
    end
    for tab in (TableauImplicitMidpoint(RB), TableauCrankNicolson(RB), θmethod(RB, 1 // 2))
        @test isastable(tab)
        @test !islstable(tab)
    end
    @test isastable(zerotableau(RB))

    # tableaus that are not A-stable, one condition each
    for tab in (TableauExplicitEuler(RB), TableauRK4(RB), θmethod(RB, 1 // 4), poletableau(RB),
        TableauLobattoIII(BigFloat, 2), TableauLobattoIII(BigFloat, 3),
        TableauLobattoIII(BigFloat, 4))
        @test !isastable(tab)
        @test !islstable(tab)
    end
    # Q(z) = P(z) = 1 + z², E ≡ 0: only the Routh test sees the poles ±i on the axis, where its
    # first column holds a zero
    @test !isastable(Tableau{RB}(:axis, 1, [0 1; -1 0], [0, 0], [0, 0]))
    # R(z) = 1 + a z + a² z², E(y) = a² y² (1 - a² y²): E < 0 for y > 1/a = 2^2048, a root
    # beyond floatmax(Float64), which an exact decision does not convert
    a = 1 // big(2)^2048
    @test isastable(Tableau{RB}(:far, 2, [0 0; a 0], [0, a], [0, 0])) === false
    # R(z) = (1 - z/2 - z²/4) / ((1 - z)(1 - z/2)), E(y) = y² (8 + 3y²) / 16 has no positive
    # root: the Sturm counts of 8 + 3y² at 0 and at the Cauchy bound agree
    diag = Tableau{RB}(:diag, 1, [1 0; 0 1 // 2], [1 // 2, 1 // 2], [1, 1 // 2])
    @test isastable(diag) === true
    @test islstable(diag) === false

    # a symbolic tableau
    tab = TableauGauss(symtype(), 2)
    for f in (isastable, islstable, linear_order, real_stability_interval)
        @test_throws Regex("^MethodError: no method matching $(nameof(f))\\(") f(tab)
    end
end

@testset "$(rpad("The stability intervals",80))" begin
    # closed forms on the real axis
    kutta = newton_root([-12, 6, -3, 1], 2.5)
    rk4 = newton_root([-24, 12, -4, 1], 2.8)
    for T in (RB, BigFloat, Float64)
        F = float(T)
        for (tab, r) in ((TableauExplicitEuler(T), 2), (TableauKutta(T), kutta), (
            TableauRK4(T), rk4))
            x = real_stability_interval(tab)
            @test x isa F
            @test within(x, F(r), 16)
        end
    end
    for T in (BigFloat, Float64)
        x = real_stability_interval(TableauLobattoIII(T, 2))
        @test x isa T
        @test within(x, T(2), 16)
    end
    for s in 1:4
        @test isvalue(real_stability_interval(TableauGauss(BigFloat, s)), BigFloat(Inf))
    end
    for s in 2:4
        @test isvalue(real_stability_interval(TableauRadauIIA(BigFloat, s)), BigFloat(Inf))
    end

    # a touching point inside the real interval
    for T in (RB, Float64)
        x = real_stability_interval(rkc2(T))
        @test x isa float(T)
        @test within(x, float(T)(8), 16)
    end
    # R(x) = T₃(1 + x/9) touches |R| = 1 at x = -4.5 and -13.5, where the rounding of b in a
    # floating-point type splits each touching point into two close roots; the endpoint -18 has
    # the condition number 272
    cheb(T) = Tableau{T}(
        :cheb, 1, [0 0 0; 1 0 0; 0 1 0], [621 // 729, 104 // 729, 4 // 729],
        [0, 1, 1])
    for T in (RB, Float64, Float32)
        x = real_stability_interval(cheb(T))
        @test x isa float(T)
        @test within(x, float(T)(18), 1024)
    end

    # closed forms on the imaginary axis
    for T in (RB, Float64)
        F = float(T)
        for tab in (TableauExplicitEuler(T), TableauRK5(T))
            y = imaginary_stability_interval(tab)
            @test y isa F
            @test isvalue(y, zero(F))
        end
        for (tab, r) in ((TableauKutta(T), sqrt(big(3))), (TableauRK4(T), 2 * sqrt(big(2))))
            y = imaginary_stability_interval(tab)
            @test y isa F
            @test within(y, F(r), 16)
        end
    end
    # an explicit tableau with R(z) = 1 + z + βz² + γz³ + z⁴/10, whose
    # E(y) = -y²(y² - 1)²(y² - u₀)/100 touches zero at y = 1; the rounding of its coefficients
    # splits the touching point into two close roots, at which the interval must not end
    β = big"0.5262500227059282687825755391373232433684"
    γ = big"0.1809694977871384716612685727462138383356"
    u₀ = big"5.2500045411856537565151078274646486736725"
    for T in (Float64, Float32)
        b, c, d = T(β), T(γ), T(1 // 10)
        tab = Tableau{T}(:touch, 1, [0 0 0 0; 1 0 0 0; 0 1 0 0; 0 0 1 0],
            [1 - b, b - c, c - d, d], [0, 1, 1, 1])
        exact = Tableau{RB}(
            :touch, 1, RB.(Matrix(tab.a)), RB.(Vector(tab.b)), RB.(Vector(tab.c)))
        @test imaginary_stability_interval(exact) < 1.01
        y = imaginary_stability_interval(tab)
        @test y isa T
        @test within(y, T(sqrt(u₀)), 16)
    end
    @test isvalue(imaginary_stability_interval(TableauLobattoIII(BigFloat, 3)), zero(BigFloat))
    for s in 2:4, family in (TableauGauss, TableauRadauIIA, TableauLobattoIIIC)

        @test isvalue(imaginary_stability_interval(family(BigFloat, s)), BigFloat(Inf))
    end

    # the zero tableau: R ≡ 1
    @test isvalue(real_stability_interval(zerotableau(RB)), BigFloat(Inf))
    @test isvalue(imaginary_stability_interval(zerotableau(RB)), BigFloat(Inf))

    # the precision of the result
    @test real_stability_interval(TableauGauss(Float32, 2)) === Inf32
    @test imaginary_stability_interval(TableauGauss(Float32, 2)) === Inf32
    @test real_stability_interval(TableauExplicitEuler(Float32)) === 2.0f0
    @test imaginary_stability_interval(TableauExplicitEuler(Float32)) === 0.0f0
end

@testset "$(rpad("The stability interval of a partitioned tableau",80))" begin
    # a tableau paired with itself
    for (tab, r) in ((TableauExplicitEuler(RB), big(0)), (TableauRK4(RB), 2 * sqrt(big(2))),
        (TableauGauss(BigFloat, 2), BigFloat(Inf)))
        y = imaginary_stability_interval(PartitionedTableau(tab))
        y1 = imaginary_stability_interval(tab)
        @test y isa BigFloat
        if isfinite(r) && !iszero(r)
            @test within(y, r, 16)
            @test within(y, y1, 16)
        else
            @test y == r
            @test y == y1
        end
    end

    # the symplectic Euler method and the Störmer–Verlet pair
    for T in (RB, Float64)
        tab = PartitionedTableau(:SymplecticEuler, TableauExplicitEuler(T), TableauImplicitEuler(T))
        y = imaginary_stability_interval(tab)
        @test y isa float(T)
        @test within(y, float(T)(2), 16)
    end
    y = imaginary_stability_interval(TableauLobattoIIIAIIIB(BigFloat, 2))
    @test y isa BigFloat
    @test within(y, BigFloat(2), 16)

    # M(ν) = [1 ν; ν 1], with det M = 1 - ν² and the eigenvalue 1 + ν > 1 for every ν > 0: only
    # the condition det(I - M) ≥ 0 ends the interval, at 0
    tab = PartitionedTableau(:hyperbolic, TableauExplicitEuler(RB),
        Tableau{RB}(:minus, 1, [0;;], [-1], [0]))
    @test isvalue(imaginary_stability_interval(tab), zero(BigFloat))

    # two roots closer than the precision of Float64 are both found
    roots = RungeKutta._positive_roots(RB[1 + big(2) ^ -60, -2 - big(2) ^ -60, 1], Float64)
    @test length(roots) == 2
    @test all(within.(Float64.(roots), 1.0, 1))

    # Gauss(4) paired with itself in Float64: no round-off of D, N1 or N2 ends the interval
    @test imaginary_stability_interval(PartitionedTableau(TableauGauss(Float64, 4))) === Inf

    # every other name raises a MethodError for a pair
    pair = PartitionedTableau(TableauGauss(2))
    for f in (stability_function, stability_at_infinity, linear_order, pade_type, isastable,
        islstable, isalgebraicallystable, algebraic_stability_matrix, real_stability_interval,
        stability_region)
        @test_throws Regex("^MethodError: no method matching $(nameof(f))\\(") f(pair)
    end
end

@testset "$(rpad("Float32 decisions",80))" begin
    F = Float32
    # A-stability
    for s in 1:4
        @test isastable(TableauGauss(F, s))
    end
    for s in 2:4
        for family in (TableauRadauIA, TableauRadauIIA, TableauLobattoIIIA, TableauLobattoIIIC)
            @test isastable(family(F, s))
        end
        @test !isastable(TableauLobattoIII(F, s))
    end
    # the constant coefficient Q(0) = 1 never counts as zero, at a scale beyond 1/rtol
    @test isastable(θmethod(Float64, 1e15))

    # the intervals of the single tableaus
    gauss = [TableauGauss(F, s) for s in 1:4]
    radau = [TableauRadauIIA(F, s) for s in 2:4]
    lobatto = [TableauLobattoIIIC(F, s) for s in 2:4]
    for tab in vcat(gauss, radau, lobatto)
        @test imaginary_stability_interval(tab) === Inf32
    end
    for tab in vcat(gauss, radau)
        @test real_stability_interval(tab) === Inf32
    end
    for (tab, r) in ((TableauRK4(F), 2 * sqrt(big(2))), (TableauKutta(F), sqrt(big(3))))
        y = imaginary_stability_interval(tab)
        @test y isa F
        @test within(y, F(r), 16)
    end
    for (tab, c, x0) in ((TableauRK4(F), [-24, 12, -4, 1], 2.8),
        (TableauKutta(F), [-12, 6, -3, 1], 2.5))
        x = real_stability_interval(tab)
        @test x isa F
        @test within(x, F(newton_root(c, x0)), 16)
    end
    # the endpoint of TableauRK5 has the condition number 778
    x = real_stability_interval(TableauRK5(F))
    @test x isa F
    @test within(x, F(real_stability_interval(TableauRK5(RB))), 1024)

    # a tableau paired with itself
    for tab in vcat(
        [TableauExplicitEuler(F), TableauKutta(F), TableauRK4(F)], gauss, radau,
        lobatto)
        y = imaginary_stability_interval(PartitionedTableau(tab))
        y1 = imaginary_stability_interval(tab)
        @test y isa F
        if isfinite(y1) && !iszero(y1)
            @test within(y, y1, 16)
        else
            @test y === y1
        end
    end
end

# The leading coefficient s!/(2s)! of a Gauss stability function lies below 16 eps(Float16) for
# s ≥ 3; the decisions read P and Q exactly from the stored entries, with a bound per coefficient.
@testset "$(rpad("Low-precision R(∞)",80))" begin
    # the measured differences from the Float64 tableau, tracked in issue #107
    astable_differs = ((TableauLobattoIII, Float16, 8),)
    degrees_differ = ((TableauLobattoIIIC, Float16, 8), (TableauLobattoIII, Float16, 8))
    for T in (Float16, Float32)
        S = 1:8
        tol = sqrt(eps(T))
        S2 = filter(>(1), S)
        for s in S
            r = stability_at_infinity(TableauGauss(T, s))
            @test r isa T
            @test sign(r) == (-1)^s
            @test abs(r - (-1)^s) <= tol
        end
        for s in S2
            r = stability_at_infinity(TableauLobattoIIIA(T, s))
            @test r isa T
            @test sign(r) == (-1)^(s + 1)
            @test abs(r - (-1)^(s + 1)) <= tol
            for family in (TableauRadauIIA, TableauLobattoIIIC)
                @test isvalue(stability_at_infinity(family(T, s)), zero(T))
            end
            @test isvalue(stability_at_infinity(TableauLobattoIII(T, s)), T(Inf))
        end

        # the decisions of A- and L-stability and the degrees agree with the Float64 tableau,
        # apart from the measured differences
        rtol = RungeKutta._default_entry_rtol(T)
        for (family, ss) in ((TableauGauss, S), (TableauLobattoIIIA, S2),
                (TableauRadauIIA, S2), (TableauLobattoIIIC, S2), (TableauLobattoIII, S2)),
            s in ss

            tab, ref = family(T, s), family(Float64, s)
            @test islstable(tab) === islstable(ref)
            if (family, T, s) in astable_differs
                @test isastable(tab) === true && isastable(ref) === false
            else
                @test isastable(tab) === isastable(ref)
            end
            degrees = RungeKutta._stability_degrees(tab, rtol)
            ref_degrees = RungeKutta._stability_degrees(ref,
                RungeKutta._default_entry_rtol(Float64))
            if (family, T, s) in degrees_differ
                @test degrees !== ref_degrees &&
                      sign(degrees[1] - degrees[2]) == sign(ref_degrees[1] - ref_degrees[2])
            else
                @test degrees === ref_degrees
            end
        end
    end
    # where the degrees differ, from (6, 8) and (8, 6) in Float64, the sign of deg P - deg Q,
    # and so R(∞), is still right
    @test RungeKutta._stability_degrees(TableauLobattoIIIC(Float16, 8), eps(Float16)) ===
          (6, 7)
    @test RungeKutta._stability_degrees(TableauLobattoIII(Float16, 8), eps(Float16)) ===
          (7, 6)

    # the default rtol = eps(T): at 2eps(Float16) and 16eps(Float16), pade_type of Lobatto IIIC(3)
    # is nothing, and the real interval of Lobatto III(7) is 14.35 and 9.22. The reference is
    # real_stability_interval(TableauLobattoIII(Float64, 7)), which takes seconds.
    @test RungeKutta._default_entry_rtol(Float16) === eps(Float16)
    @test RungeKutta._default_entry_rtol(Float32) === eps(Float32)
    @test pade_type(TableauLobattoIIIC(Float16, 3)) === (1, 3)
    x = real_stability_interval(TableauLobattoIII(Float16, 7))
    x64 = 27.21416226800716
    @test x isa Float16
    @test abs(x - x64) <= sqrt(eps(Float16)) * x64
    # at 16eps(Float16), the imaginary interval of Lobatto III(5) and IIIC̄(5) is Inf; at the
    # default it is 0, as for the Float64 tableau
    for family in (TableauLobattoIII, TableauLobattoIIIC̄)
        @test imaginary_stability_interval(family(Float16, 5)) === zero(Float16)
        @test imaginary_stability_interval(family(Float64, 5)) === 0.0
    end

    # the residual of the rounded weights at k = 1 ends the linear order of Radau IIA(2) at 3,
    # its true order; a bound with a global scale passes k = 4 too
    @test linear_order(TableauRadauIIA(Float16, 2)) === 3

    # P and Q, their magnitudes and their bounds are exact
    tab = TableauGauss(Float16, 4)
    for p in RungeKutta._bounded_stability_function(tab, RungeKutta._default_entry_rtol(Float16))
        @test p.v isa Vector{RB}
        @test p.a isa Vector{RB}
        @test p.e isa Vector{RB}
    end
end

@testset "$(rpad("The round-off bounds of the decisions",80))" begin
    B = RungeKutta._BoundedPoly
    r = 1 // 100

    # P and Q of the θ-method, θ = 1/4, A = [0 0; 3/4 1/4], b = [3/4, 1/4]: the constant and a
    # zero coefficient carry no bound. The bound of c₁ is rtol Σᵢ |Mᵢᵢ|: for Q, M = A and the
    # bound is rtol/4; for P, M = A - 𝟙bᵀ = [-3/4 -1/4; 0 0] and the bound is 3rtol/4. The
    # coefficient c₂ is exactly 0 for both.
    rtol = 16 * eps(Float64)
    P, Q = RungeKutta._bounded_stability_function(θmethod(Float64, 0.25), rtol)
    @test P.v == [1, 0.75, 0] && Q.v == [1, -0.25, 0]
    @test P.e == [0, 3rtol / 4, 0] && Q.e == [0, rtol / 4, 0]
    # the bounds ((1 + rtol)ᵏ - 1) Σ_{|S|=k} per(|M_S|), by hand: for M = [1 -2; 3 4], |M| has
    # the principal permanents 1 and 4 for k = 1 and per(|M|) = 4 + 6 = 10 for k = 2, where
    # |det M| = 10 too; for M = [1 -2; 3 -4], det M = 2 and per(|M|) = 10. For the 3 × 3 matrix of
    # ones, the sums are 3, 3 · 2 = 6 and 3! = 6.
    e = RungeKutta._entry_bounds(RB[1 -2; 3 4], RB(r))
    @test e == [0, 5r, 10 * ((1 + r)^2 - 1)] && e isa Vector{RB}
    @test RungeKutta._entry_bounds(RB[1 -2; 3 -4], RB(r)) == [0, 5r, 10 * ((1 + r)^2 - 1)]
    @test RungeKutta._entry_bounds(ones(RB, 3, 3), RB(r)) ==
          [0, 3r, 6 * ((1 + r)^2 - 1), 6 * ((1 + r)^3 - 1)]
    # for M = [1 1; 1 1] at rtol = 1/2, entries in M (1 ± 1/2) change c₂ = det M = 0 by at most
    # (3/2)² - (1/2)² = 2, within the bound ((3/2)² - 1) per(|M|) = 5/2
    @test RungeKutta._entry_bounds(ones(RB, 2, 2), RB(1 // 2))[3] == 5 // 2
    # for a 6 × 6 matrix with entries of both signs and seven zeros, the sums of the principal
    # permanents against a sum, over every index set, of the permanent by cofactor expansion
    W = RB[iszero((i + j) % 5) ? 0 : (-1)^(i * j) * (2i + j^2) // (i + 3j)
           for i in 1:6, j in 1:6]
    per(X) = isempty(X) ? one(RB) :
             sum(X[1, j] * per(X[2:end, setdiff(axes(X, 2), j)]) for j in axes(X, 2))
    sets = [filter(i -> isodd(m >> (i - 1)), 1:6) for m in 0:63]
    σ = [sum(per(abs.(W[S, S])) for S in sets if length(S) == k) for k in 1:6]
    @test RungeKutta._entry_bounds(W, RB(r)) == [0; [((1 + r)^k - 1) * σ[k] for k in 1:6]]
    # at rtol = 0 every bound ((1 + 0)ᵏ - 1) σ_k is 0, the default of a rational tableau: only an
    # exact zero counts as zero. RK4 has P = 1 + z + z²/2 + z³/6 + z⁴/24 and Q = 1; the θ-method,
    # θ = 1/4, has P = 1 + 3z/4 and Q = 1 - z/4, with the exact zeros c₂ = 0.
    e0 = RungeKutta._entry_bounds(W, zero(RB))
    @test e0 == zeros(RB, 7) && e0 isa Vector{RB}
    # and the sums of the permanents are not computed: from 4 to 12 stages the zero bounds add
    # about 130 bytes, where the sums over the 2¹² column sets of a 12 × 12 matrix allocate 100 MiB
    allocations(f::F, a::A) where {F, A} = min_allocated(f, a)
    zero_bounds(M) = RungeKutta._entry_bounds(M, zero(RB))
    @test allocations(zero_bounds, ones(RB, 12, 12)) -
          allocations(zero_bounds, ones(RB, 4, 4)) <
          2^14
    @test allocations(collect, 1:4) > 0
    P, Q = RungeKutta._bounded_stability_function(TableauRK416(RB), 0)
    @test P.v == [1, 1, 1 // 2, 1 // 6, 1 // 24] && Q.v == [1, 0, 0, 0, 0]
    @test iszero(P.e) && iszero(Q.e) && P.e isa Vector{RB} && Q.e isa Vector{RB}
    @test RungeKutta._stability_degrees(TableauRK416(RB), 0) === (4, 0)
    @test stability_at_infinity(TableauRK416(RB)) == 1 // 0
    @test linear_order(TableauRK416(RB)) === 4
    P, Q = RungeKutta._bounded_stability_function(θmethod(RB, 1 // 4), 0)
    @test P.v == [1, 3 // 4, 0] && Q.v == [1, -1 // 4, 0]
    @test iszero(P.e) && iszero(Q.e)
    @test RungeKutta._stability_degrees(θmethod(RB, 1 // 4), 0) === (1, 1)
    @test stability_at_infinity(θmethod(RB, 1 // 4)) == -3
    @test isastable(θmethod(RB, 1 // 4)) === false &&
          islstable(θmethod(RB, 1 // 4)) === false
    # the residual bound of the linear order, rtol k |b|ᵀ |A|^(k-1) 𝟙: with b = [1/2, 1/2] and
    # A = [1 -1; 1 1/25], the residual at k = 2 is bᵀA𝟙 - 1/2 = 1/50 = 2 rtol at rtol = 1/100, and
    # its bound 2 rtol (1 + 13/25) = 3.04 rtol; at rtol/2 the bound is 1.52 rtol. The residual at
    # k = 3 is about 2/3.
    lo = Tableau{RB}(:lo, 1, RB[1 -1; 1 1//25], RB[1 // 2, 1 // 2], RB[0, 1])
    @test linear_order(lo; rtol = r) === 2
    @test linear_order(lo; rtol = r / 2) === 1
    # the products of the exact P and Q add no bound of their own: for θ = 79/160 and rtol = 1/100,
    # E(y) = (2θ - 1) y² = -y²/80 and G(u) = 2u - u²/80, and the bound of the coefficient -1/80 is
    # 2 rtol (θ² + (1 - θ)²) = 0.0100016; a product term rtol aₓ a_y would raise it to 0.0150023
    # and count the coefficient as zero
    θ = 79 // 160
    @test isastable(θmethod(RB, θ); rtol = r) === false
    @test isvalue(imaginary_stability_interval(θmethod(RB, θ); rtol = r), BigFloat(0))
    x = real_stability_interval(θmethod(RB, θ); rtol = r)
    @test x isa BigFloat
    @test within(x, BigFloat(160), 8)
    # at rtol = 1 each c₁ equals its bound and counts as zero, so R(∞) = 1; just below, neither
    # does, and R(∞) = (3/4) / (-1/4)
    @test isvalue(stability_at_infinity(θmethod(RB, 1 // 4); rtol = 1), RB(1))
    @test isvalue(stability_at_infinity(θmethod(RB, 1 // 4); rtol = 1 - r), RB(-3))
    # pade_type and islstable read the degrees at their rtol: at rtol = 1 the coefficient c₁ of
    # P = 1 + z of explicit Euler and of Q = 1 - z of implicit Euler counts as zero, so explicit
    # Euler, of linear order 1, has the degrees (0, 0), and implicit Euler has deg P = deg Q
    @test pade_type(TableauExplicitEuler(RB); rtol = 1) === nothing
    @test pade_type(TableauExplicitEuler(RB); rtol = 1 - r) === (1, 0)
    @test islstable(TableauImplicitEuler(RB); rtol = 1) === false
    @test islstable(TableauImplicitEuler(RB); rtol = 1 - r) === true

    # a product: Σ (aₓᵢ e_yⱼ + eₓᵢ a_yⱼ + rtol aₓᵢ a_yⱼ) over i + j = k, in exact arithmetic
    x = B(RB[1, 2], RB[1, 2], RB[0, 1 // 10])
    y = B(RB[3, -1], RB[3, 1], RB[1 // 10, 1 // 5])
    xy = RungeKutta._bmul(x, y, r)
    @test xy.v == [3, 5, -2] && xy.a == [3, 7, 2]
    @test xy.e == [13 // 100, 77 // 100, 13 // 25]
    # a negative factor scales the bounds by its magnitude
    @test RungeKutta._bscale(-2, x).e == [0, 1 // 5]

    # Faddeev–LeVerrier with its bounds on diag(1, 2): det(I - z M) = 1 - 3z + 2z², with the
    # bounds 3 rtol (|a| + |d|) and (5 rtol (a² + d²) + 14 rtol |a d|) / 2
    D = RungeKutta._det_coefficients_bounded(RB[1 0; 0 2], r)
    @test D.v == [1, -3, 2]
    @test D.e == [0, 9 * r, 53 * r / 2]

    # |p(iy)|² is even in y: its odd coefficients and their bounds are exactly zero. The
    # polynomials are exact, so the product adds no bound for its own arithmetic: rtol = 0
    for tab in TableauList, p in RungeKutta._bounded_stability_function(tab(Float64), rtol)

        E = RungeKutta._abs2_on_imaginary_axis(p, 0)
        @test all(iszero, E.v[2:2:end]) && all(iszero, E.e[2:2:end])
    end

    # an rtol that is negative, NaN or infinite is an error of the seven functions that read P
    # and Q exactly, and a rational rtol is exact
    for f in (stability_at_infinity, linear_order, pade_type, isastable, islstable,
            real_stability_interval, imaginary_stability_interval),
        rtol in (-eps(Float64), -1 // 100, NaN, Inf, -Inf, 1 // 0)

        @test_throws r"^ArgumentError: rtol must be finite and nonnegative" f(
            TableauGauss(Float64, 2); rtol)
    end

    # the same for the two decisions that compute in the element type of the tableau
    for rtol in (-eps(Float64), -1 // 100, NaN, Inf, -Inf, 1 // 0)
        @test_throws r"^ArgumentError: rtol must be finite and nonnegative" imaginary_stability_interval(
            PartitionedTableau(TableauGauss(Float64, 2)); rtol)
        @test_throws r"^ArgumentError: rtol must be finite and nonnegative" isalgebraicallystable(
            TableauGauss(Float64, 2); rtol)
    end
    @test stability_at_infinity(TableauGauss(Float64, 2); rtol = 0) ≈ 1 rtol=8eps(Float64)
    @test isvalue(stability_at_infinity(θmethod(RB, 1 // 4); rtol = 1 // 2), RB(-3))

    # R(∞) has the type of one(T) / one(T): Float64 for an integer tableau
    @test stability_at_infinity(Tableau{Int}(:int, 1, [2;;], [1], [1])) === 0.5
    @test stability_at_infinity(Tableau{Int}(:int, 1, [1;;], [1], [1])) === 0.0
    @test stability_at_infinity(Tableau{Int}(:int, 1, [0;;], [1], [0])) === Inf

    # roots closer than the bisection can separate are an error, not one root
    ε = 1 // big(2)^5000
    @test_throws r"^the bisection did not isolate a root of the Sturm sequence$" RungeKutta._positive_roots(
        RB[1 + ε, -2 - ε, 1], Float64)
    # an endpoint 2^-10000 that the bisection cannot reach in its step budget is an error, not
    # a wrong value
    @test_throws r"^the bisection did not locate a root to the precision of BigFloat" real_stability_interval(Tableau{
        RB}(
        :k19, 1, RB[0;;], RB[big(2) ^ 10001], RB[0]))
end

@testset "$(rpad("Algebraic stability",80))" begin
    # the matrix
    for θ in (1 // 4, 1 // 2, 1 // 1)
        M = algebraic_stability_matrix(θmethod(RB, θ))
        @test M isa Matrix{RB}
        @test M == [-(1 - θ)^2 0; 0 θ^2]
    end
    for θ in (0.25, 0.5, 1.0)
        M = algebraic_stability_matrix(θmethod(Float64, θ))
        @test M isa Matrix{Float64}
        @test all(within.(M, [-(1 - θ)^2 0; 0 θ^2], 16))
    end
    for T in (BigFloat, Float64), s in 1:4

        M = algebraic_stability_matrix(TableauGauss(T, s))
        @test M isa Matrix{T}
        @test all(abs.(M) .<= (T == BigFloat ? 1e-70 : 16 * eps(Float64)))
    end

    # the predicate
    for T in (BigFloat, Float64)
        for s in 1:4
            @test isalgebraicallystable(TableauGauss(T, s))
        end
        for s in 2:4
            for family in (TableauRadauIA, TableauRadauIIA, TableauLobattoIIIC)
                @test isalgebraicallystable(family(T, s))
            end
            @test !isalgebraicallystable(TableauLobattoIIIA(T, s))
        end
    end
    for T in (RB, Float64)
        for tab in (TableauImplicitEuler(T), θmethod(T, 1))
            @test isalgebraicallystable(tab)
        end
        for tab in (θmethod(T, 1 // 2), TableauExplicitEuler(T), TableauRK4(T), poletableau(T))
            @test !isalgebraicallystable(tab)
        end
    end
    # M = (1f20 - 1/4) [1 1; 1 1], positive semidefinite of rank one: the elimination divides
    # the pivot column by the pivot before the product, whose entries 1f40 overflow Float32
    k23 = Tableau{Float32}(:k23, 1, fill(1.0f20, 2, 2), Float32[1 / 2, 1 / 2],
        Float32[2.0f20, 2.0f20])
    @test isalgebraicallystable(k23) === true

    # the inferred return type
    for T in (Float64, Float32, BigFloat, RB)
        @test @inferred(isalgebraicallystable(TableauGauss(T, 2))) isa Bool
        @test @inferred(isalgebraicallystable(TableauRK4(T))) isa Bool
    end
end

@testset "$(rpad("The data of the stability region",80))" begin
    # a grid through a pole
    for T in (Float64, BigFloat, RB)
        F = float(T)
        x, y, absR = stability_region(TableauImplicitEuler(T); xlims = (-1.0, 3.0),
            ylims = (-2.0, 2.0), n = 5)
        @test x isa Vector{F}
        @test y isa Vector{F}
        @test absR isa Matrix{F}
        @test x == [-1, 0, 1, 2, 3]
        @test y == [-2, -1, 0, 1, 2]
        @test absR[3, 3] == F(Inf)
        @test absR[2, 3] == 1
        @test absR[1, 3] == 1 // 2
    end

    # the default window and the values
    tab = TableauRK4()
    x, y, absR = stability_region(tab)
    @test length(x) == length(y) == 201
    @test x[1] == -6
    @test x[end] == 2
    @test y[1] == -4
    @test y[end] == 4
    @test size(absR) == (201, 201)
    for i in 1:50:201, j in 1:50:201

        ref = Float64(abs(resolvent(TableauRK4(BigFloat), complex(big(x[i]), big(y[j])))))
        @test within(absR[i, j], ref, 16)
    end

    # a window that is refused
    for kw in ((; xlims = (1.0, 1.0)), (; xlims = (2.0, 1.0)), (; ylims = (NaN, 1.0)),
        (; ylims = (-Inf, 0.0)), (; n = 1))
        @test_throws r"^ArgumentError: the window must have finite, increasing limits and n ≥ 2$" stability_region(
            tab; kw...)
    end
    # the limits are checked in the precision of the grid, float(T)
    for kw in ((; xlims = (-1e300, 1e300)), (; ylims = (1.0, 1.0 + 1e-12)))
        @test_throws r"^ArgumentError: the window must have finite, increasing limits and n ≥ 2$" stability_region(
            TableauRK4(Float32); kw...)
    end
end

# A variable that a closure captures and the enclosing method reassigns is a `Core.Box`, and every
# operation on it infers `Any`. The lowered code of each method of `src/stability.jl` holds none.
@testset "$(rpad("No captured variable is boxed",80))" begin
    scanned = Symbol[]
    boxed = Tuple{Symbol, Int}[]
    sf = StabilityFunction(Float64[], Float64[])
    callables = Tuple{Symbol, Any}[(:StabilityFunction, sf)]
    for name in names(RungeKutta; all = true)
        isdefined(RungeKutta, name) || continue
        f = getfield(RungeKutta, name)
        f isa Function || continue
        push!(callables, (name, f))
    end
    for (name, f) in callables
        for m in methods(f)
            (m.module === RungeKutta && endswith(string(m.file), "stability.jl")) ||
                continue
            push!(scanned, name)
            occursin("Core.Box", string(Base.uncompressed_ir(m))) &&
                push!(boxed, (m.name, Int(m.line)))
        end
    end
    @test isempty(boxed)
    # the scan reaches the methods of the file
    @test :StabilityFunction in scanned
    @test :_has_roots_in_right_half_plane_only in scanned
    @test :isalgebraicallystable in scanned
    @test length(scanned) >= 20
end

# The testsets `claim:<id>` check the statement that the Lean claim `<id>` formalises, so a
# formalisation finds the tests of its claims in a released version of the package. Each one
# runs alone, so it uses none of the helpers of this file. The explicit RK4 has deg P > deg Q,
# so its R(∞) is the infinite `Rational` `1//0`: the case where a claim of a value fails.

@testset "claim:spark:glrk1-stability-at-infinity" begin
    @test stability_at_infinity(TableauGauss(Rational{BigInt}, 1)) == -1
    @test stability_at_infinity(TableauRK416(Rational{BigInt})) == 1 // 0
end

@testset "claim:pvi:glrk1-stability-at-infinity" begin
    @test stability_at_infinity(TableauGauss(Rational{BigInt}, 1)) == -1
    @test stability_at_infinity(TableauRK416(Rational{BigInt})) == 1 // 0
end

@testset "claim:spark:srk3-stability-at-infinity" begin
    @test isapprox(stability_at_infinity(TableauSRK3(BigFloat)), -1; rtol = 16eps(BigFloat))
    @test stability_at_infinity(TableauRK416(Rational{BigInt})) == 1 // 0
end

@testset "claim:pvi:glrk2-stability-at-infinity" begin
    @test isapprox(stability_at_infinity(TableauGauss(BigFloat, 2)), 1; rtol = 16eps(BigFloat))
    @test stability_at_infinity(TableauRK416(Rational{BigInt})) == 1 // 0
end

@testset "claim:pvi:midpoint-stage-stability" begin
    # a tableau with a row of `a` equal to `b / 2` has R(∞) = -1; Gauss 2 has no such row, and
    # its R(∞) is 1
    hasmidpoint(t) = any(i -> t.a[i, :] == t.b / 2, 1:(t.s))
    g1 = TableauGauss(Rational{BigInt}, 1)
    @test hasmidpoint(g1)
    @test stability_at_infinity(g1) == -1

    srk3 = TableauSRK3(BigFloat)
    @test hasmidpoint(srk3)
    @test isapprox(stability_at_infinity(srk3), -1; rtol = 16eps(BigFloat))

    g2 = TableauGauss(BigFloat, 2)
    @test !hasmidpoint(g2)
    @test isapprox(stability_at_infinity(g2), 1; rtol = 16eps(BigFloat))
end

@testset "claim:pvi:stability-function" begin
    # R = P / Q equals 1 + z bᵀ(I - zA)⁻¹𝟙 where det(I - zA) ≠ 0; the resolvent form is solved
    # in the type of z
    function resolventform(t, z)
        A = Matrix{typeof(z)}(t.a)
        b = Vector{typeof(z)}(t.b)
        return 1 + z * sum(b .* ((I - z * A) \ ones(typeof(z), t.s)))
    end

    g1 = TableauGauss(Rational{BigInt}, 1)
    R1 = stability_function(g1)
    @test R1.P == [1, 1 // 2]
    @test R1.Q == [1, -1 // 2]
    @test R1(1) == 3
    for z in (Rational{BigInt}(1), Rational{BigInt}(-2), Rational{BigInt}(1, 3))
        @test R1(z) == resolventform(g1, z)
    end
    # z = 2 is the pole of R, where det(I - zA) is zero
    @test evalpoly(2, R1.Q) == 0

    g2 = TableauGauss(BigFloat, 2)
    R2 = stability_function(g2)
    for z in (BigFloat(1), BigFloat(-2), BigFloat(1) / 3, Complex{BigFloat}(1 // 2, 1))
        @test isapprox(R2(z), resolventform(g2, z); rtol = 16eps(BigFloat))
    end
end

@testset "min_allocated" begin
    mutable struct _AllocProbe{N}
        calls::Int
        spike_calls::NTuple{N, Int}
    end
    function (p::_AllocProbe)(sink; extra::Bool = false)
        p.calls += 1
        if p.calls in p.spike_calls || extra
            sink[] = Vector{Float64}(undef, 16)
        end
        return nothing
    end

    sink = Ref(Float64[])
    @test min_allocated(collect, 1:16) > 0
    @test min_allocated(3, collect, 1:16) > 0

    rejected = _AllocProbe(0, (1,))
    @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
        0, rejected, sink)
    @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
        -1, rejected, sink)
    @test rejected.calls == 0

    warmup = _AllocProbe(0, (1,))
    @test min_allocated(1, warmup, sink) == 0
    @test warmup.calls == 2

    spiked = _AllocProbe(0, (1, 2, 6))
    @test min_allocated(spiked, sink) == 0
    @test spiked.calls == 6

    final_only = _AllocProbe(0, (1, 2, 3, 4, 5))
    @test min_allocated(final_only, sink) == 0
    @test final_only.calls == 6

    final_only3 = _AllocProbe(0, (1, 2, 3))
    @test min_allocated(3, final_only3, sink) == 0
    @test final_only3.calls == 4

    kwprobe = _AllocProbe(0, ())
    @test min_allocated(3, kwprobe, sink; extra = true) > 0
    @test kwprobe.calls == 4
end
