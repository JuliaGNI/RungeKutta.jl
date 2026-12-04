# Polynomials are vectors of coefficients in ascending powers: `p[k + 1]` is the coefficient of
# `z^k`. The decisions on the real line (signs, roots) are made in `Rational{BigInt}`, into which
# every coefficient of a `Float32`, `Float64`, `BigFloat` or rational tableau converts exactly.

const _Exact = Rational{BigInt}

"""
    StabilityFunction{T}

The stability function ``R(z) = P(z) / Q(z)`` of a Runge-Kutta tableau, the factor by which one
step multiplies the solution of ``\\dot{y} = λ y`` with ``z = h λ``. The fields `P` and `Q` are
`Vector{T}`s of length ``s + 1``, the coefficients of ``P(z) = \\det(I - z A + z 𝟙 b^T)`` and
``Q(z) = \\det(I - z A)`` in ascending powers of ``z``; none of them is trimmed or rounded.

`R(z)` evaluates the quotient `P(z) / Q(z)` for a real or complex `z`, as computed, also at a pole.

See [`stability_function`](@ref).
"""
struct StabilityFunction{T}
    P::Vector{T}
    Q::Vector{T}
end

(R::StabilityFunction)(z) = evalpoly(z, R.P) / evalpoly(z, R.Q)

# SymPy's `isfinite(::Sym)` is `!isinf`, which holds for a symbolic NaN, so NaN is tested on
# its own.
_isfinite(x) = isfinite(x) && !isnan(x)

function _check_finite(tab::Tableau)
    all(_isfinite, tab.a) && all(_isfinite, tab.b) ||
        throw(ArgumentError("the tableau has a coefficient that is not finite"))
    return nothing
end

# The coefficients of det(I - z M) in ascending powers of z, by the Faddeev–LeVerrier recursion.
# It uses the ring operations and the division by an integer only, so it is exact in a rational
# or a symbolic element type.
function _det_coefficients(M::AbstractMatrix{T}) where {T}
    s = size(M, 1)
    c = zeros(T, s + 1)
    c[1] = one(T)
    N = zeros(T, s, s)
    for i in 1:s
        N[i, i] = one(T)
    end
    for k in 1:s
        N = M * N
        c[k + 1] = -LinearAlgebra.tr(N) / k
        N += c[k + 1] * LinearAlgebra.I
    end
    return c
end

# A polynomial with a bound on its error: the coefficients `v`, the sums `a` of the magnitudes
# of the terms that make each one, and the bounds `e` on their errors, the round-off of a
# computation in floating point or the change of exact coefficients when the entries of a tableau
# change. A sum adds the bounds, a factor c scales them by |c|, and the coefficient k of a
# product p q has the first-order bound Σ_{i+j=k} (aₚᵢ e_qⱼ + eₚᵢ a_qⱼ + rtol aₚᵢ a_qⱼ), whose
# last term is the round-off of the product: rtol = 0 for an exact product.
struct _BoundedPoly{T}
    v::Vector{T}
    a::Vector{T}
    e::Vector{T}
end

_BoundedPoly(v::Vector{T}, a, e) where {T} = _BoundedPoly{T}(v, a, e)

_badd(x, y) = _BoundedPoly(_padd(x.v, y.v), _padd(x.a, y.a), _padd(x.e, y.e))
_bscale(c, x) = _BoundedPoly(c .* x.v, abs(c) .* x.a, abs(c) .* x.e)
_bsub(x, y) = _badd(x, _bscale(-1, y))

function _bmul(x, y, rtol)
    a = _pmul(x.a, y.a)
    return _BoundedPoly(_pmul(x.v, y.v), a,
        _padd(_padd(_pmul(x.a, y.e), _pmul(x.e, y.a)), rtol .* a))
end

# p(-z), with the bounds of p
_breflect(x) = _BoundedPoly(_reflect(x.v), x.a, x.e)

# The coefficients of det(I - z M) as by `_det_coefficients`, with a first-order bound on their
# round-off. The entries of M carry rtol |M|; each product X = M N carries
# |M| E_N + 2 rtol |M| |N|; c_k = -tr X / k carries (tr E_X + rtol Σᵢ |X_ii|) / k, which the
# diagonal of N takes on, with the round-off of that addition.
function _det_coefficients_bounded(M::AbstractMatrix{T}, rtol) where {T}
    s = size(M, 1)
    c, e = zeros(T, s + 1), zeros(T, s + 1)
    c[1] = one(T)
    absM = abs.(M)
    N, EN = Matrix{T}(LinearAlgebra.I, s, s), zeros(T, s, s)
    for k in 1:s
        X = M * N
        EX = absM * EN + 2 * rtol * absM * abs.(N)
        c[k + 1] = -LinearAlgebra.tr(X) / k
        e[k + 1] = (LinearAlgebra.tr(EX) + rtol * sum(abs, LinearAlgebra.diag(X))) / k
        N = X + c[k + 1] * LinearAlgebra.I
        EN = EX + LinearAlgebra.Diagonal(e[k + 1] .+ rtol .* abs.(LinearAlgebra.diag(N)))
    end
    return _BoundedPoly(c, abs.(c), e)
end

"""
    stability_function(tab::Tableau{T})

Return the [`StabilityFunction`](@ref) `R` of `tab`: the coefficient vectors `R.P` and `R.Q`, of
element type `T` and length ``s + 1``, of

```math
R(z) = 1 + z b^T (I - z A)^{-1} 𝟙 = \\frac{P(z)}{Q(z)} , \\qquad
P(z) = \\det(I - z A + z 𝟙 b^T) , \\qquad
Q(z) = \\det(I - z A) .
```

The coefficients come from the Faddeev–LeVerrier recursion, which uses the ring operations and
the division by an integer only. They are exact for a rational element type such as
`Rational{BigInt}` and for a symbolic one, and carry the round-off of that recursion for a
floating-point one. No coefficient is trimmed: a coefficient that is zero in exact arithmetic can
hold round-off. The functions that read degrees do not read these coefficients: they compute
``P`` and ``Q`` exactly from the stored entries, as [`stability_at_infinity`](@ref) states.

Throws an `ArgumentError` when a coefficient of `a` or `b` is not finite.
"""
function stability_function(tab::Tableau{T}) where {T}
    _check_finite(tab)
    A = Matrix{T}(tab.a)
    b = Vector{T}(tab.b)
    Q = _det_coefficients(A)
    P = _det_coefficients(A - ones(T, tab.s) * transpose(b))
    return StabilityFunction{T}(P, Q)
end

# The default relative tolerance `rtol` of the decisions that compute in the element type of the
# tableau: none for an exact element type.
_default_rtol(::Type{T}) where {T <: AbstractFloat} = 16 * eps(T)
_default_rtol(::Type{<:Real}) = 0

# The default relative change `rtol` of each stored entry of `a` and `b` for the decisions that
# read the stability function exactly from those entries: none for an exact element type.
_default_entry_rtol(::Type{T}) where {T <: AbstractFloat} = eps(T)
_default_entry_rtol(::Type{<:Real}) = 0

# The check of the keyword `rtol` of every stability decision; returns `rtol`.
function _check_rtol(rtol)
    isfinite(rtol) && rtol >= 0 ||
        throw(ArgumentError("rtol must be finite and nonnegative, got $rtol"))
    return rtol
end

# A relative change `rtol` of the stored entries, converted exactly to `Rational{BigInt}`.
_exact_rtol(rtol) = _Exact(_check_rtol(rtol))

# The stored entries of `a` and `b`, exact in `Rational{BigInt}`; the field type of `a` is abstract.
function _exact_entries(tab::Tableau)
    _check_finite(tab)
    return Matrix{_Exact}(tab.a)::Matrix{_Exact}, Vector{_Exact}(tab.b)
end

# The bounds B_k on the change of the coefficients c_k of det(I - z M) when every entry of M
# changes by at most rtol |M|: B_0 = 0 and B_k = ((1 + rtol)^k - 1) σ_k, with σ_k the sum of the
# permanents of the k × k principal submatrices of |M|. The coefficient c_k is (-1)^k times the
# sum of the k × k principal minors, each a sum of k! signed products of k entries; a product of
# k entries changes by at most ((1 + rtol)^k - 1) times its magnitude, and the magnitudes sum to
# σ_k. The σ_k are the coefficients of per(I + z |M|), which the loop computes row by row over
# the sets of columns that the rows so far take: row i takes its own column with the entry 1 of
# I, or a column j with z |M_ij|. A layer holds the sets of i - 1 columns that the first i - 1
# rows take, each with its polynomial of degree at most i - 1. The loop holds one layer and the
# next, so for rtol > 0 the memory grows as binomial(s, s ÷ 2) s and the exact operations as
# 2^s s². For rtol = 0 every bound is 0, and the function returns them without the loop.
function _entry_bounds(M::Matrix{_Exact}, rtol::_Exact)
    s = size(M, 1)
    iszero(rtol) && return zeros(_Exact, s + 1)
    W = abs.(M)
    layer = Dict(0 => [one(_Exact)])
    for i in 1:s
        next = Dict{Int, Vector{_Exact}}()
        for (mask, p) in layer
            for j in 1:s
                bit = 1 << (j - 1)
                iszero(mask & bit) || continue
                q = get!(() -> zeros(_Exact, i + 1), next, mask | bit)
                j == i && (q[1:i] .+= p)
                iszero(W[i, j]) || (q[2:end] .+= W[i, j] .* p)
            end
        end
        layer = next
    end
    σ = layer[(1 << s) - 1]
    return [k == 0 ? zero(_Exact) : ((1 + rtol)^k - 1) * σ[k + 1] for k in 0:s]
end

# The polynomial with the coefficients c after the zero count, with its bounds: a coefficient of
# degree 1 or more counts as zero when |c_k| ≤ e_k, with e_k its bound from `_entry_bounds`; the
# constant is exact and never counts as zero. The bound is e_k on each coefficient that is not
# zero after the count, other than the constant, and 0 on the constant and on a zero.
function _zero_counted(c::Vector{_Exact}, e::Vector{_Exact})
    v = [k > 1 && abs(ck) <= ek ? zero(_Exact) : ck
         for (k, (ck, ek)) in enumerate(zip(c, e))]
    t = [k == 1 || iszero(vk) ? zero(_Exact) : ek for (k, (vk, ek)) in enumerate(zip(v, e))]
    return _BoundedPoly(v, abs.(v), t)
end

# P and Q of `tab`, computed exactly from the stored entries, after the zero count and with their
# bounds for a relative change rtol of each entry of M = A - 𝟙bᵀ and of M = A, as `_BoundedPoly`s
# of `Rational{BigInt}`.
function _bounded_stability_function(tab::Tableau, rtol)
    r = _exact_rtol(rtol)
    A, b = _exact_entries(tab)
    M = A - ones(_Exact, tab.s) * transpose(b)
    P = _zero_counted(_det_coefficients(M), _entry_bounds(M, r))
    Q = _zero_counted(_det_coefficients(A), _entry_bounds(A, r))
    return P, Q
end

# The degree of a polynomial whose constant coefficient is not zero.
_degree(p) = findlast(!iszero, p) - 1

# (deg P, deg Q) of `tab` after the zero count of `_bounded_stability_function`.
function _stability_degrees(tab::Tableau, rtol)
    P, Q = _bounded_stability_function(tab, rtol)
    return _degree(P.v), _degree(Q.v)
end

"""
    stability_at_infinity(tab::Tableau{T}; rtol)

Return ``R(∞)``, the limit of the stability function ``R(z) = P(z)/Q(z)`` of `tab` as
``|z| → ∞``, of the type `F` of `one(T) / one(T)`, which is `T` for a floating-point or rational
`T`: the quotient of the leading coefficients of ``P`` and ``Q`` where their degrees are equal,
`zero(F)` where ``\\deg P < \\deg Q``, and the positive infinity of `F` where
``\\deg P > \\deg Q`` (`1//0` for a rational `T`). It does not read the field `R∞` of `tab`.

The coefficients ``c_k`` of ``P(z) = \\det(I - z M)`` with ``M = A - 𝟙 b^T`` and of
``Q(z) = \\det(I - z A)`` with ``M = A`` are computed exactly, in `Rational{BigInt}`, from the
stored entries of `a` and `b`, each converted exactly, by the Faddeev–LeVerrier recursion. Each
``c_k``, ``k ≥ 1``, has the bound

```math
B_k = \\left( (1 + \\mathrm{rtol})^k - 1 \\right) \\sum_{|S| = k} \\mathrm{per}(|M_S|)
```

on its change when every entry of ``M`` changes by at most ``\\mathrm{rtol} \\cdot |M|``,
computed exactly: the sum runs over the sets ``S`` of ``k`` indices, ``M_S`` is the principal
submatrix of ``M`` on ``S``, ``\\mathrm{per}`` the permanent and ``|\\cdot|`` taken entrywise.
The bound holds at every order in `rtol`, and holds no term for arithmetic round-off, because the
arithmetic is exact. For ``P``, it takes the entries of ``A - 𝟙 b^T`` as computed from the
stored ones, so a change of `a` and `b` that cancels in the difference can exceed it. The degrees
follow from a zero count: ``c_k``, ``k ≥ 1``, counts as zero when ``|c_k| ≤ B_k``; the constant
coefficients ``P(0) = Q(0) = 1`` never count as zero. The default `rtol` is `eps(T)` for a
floating-point `T`, and `0` for a rational one, where only an exact zero counts as zero; a given
`rtol` is converted exactly to `Rational{BigInt}`, and one that is negative, `NaN` or infinite
throws an `ArgumentError`. The quotient of the leading coefficients is returned as `F`.
"""
function stability_at_infinity(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <:
                                                                                      Real}
    F = typeof(one(T) / one(T))
    P, Q = _bounded_stability_function(tab, rtol)
    dP, dQ = _degree(P.v), _degree(Q.v)
    dP < dQ && return zero(F)
    dP > dQ && return one(F) / zero(F)
    return F(P.v[dP + 1] / Q.v[dQ + 1])
end

"""
    linear_order(tab::Tableau{T}; rtol)

Return the linear order of `tab`, as an `Int`: the largest ``q`` with
``b^T A^{k-1} 𝟙 = 1/k!`` for ``k = 1, …, q``. It is the order of the stability function ``R(z)``
as an approximation of ``\\exp(z)``, and so the order of convergence on a linear problem with
constant coefficients; the classical order, from the rooted trees, can be lower. It is at most
``\\deg P + \\deg Q ≤ 2s``, because a rational ``R`` is not ``\\exp``, so ``k`` runs to ``2s``.

The residuals are computed exactly, in `Rational{BigInt}`, from the stored entries of `a` and
`b`, each converted exactly. A residual counts as zero when
``|b^T A^{k-1} 𝟙 - 1/k!| ≤ \\mathrm{rtol} \\cdot k \\cdot |b|^T |A|^{k-1} 𝟙``, with ``|\\cdot|``
taken entrywise and both sides exact: the first-order bound on the change of
``b^T A^{k-1} 𝟙`` when every entry of ``A`` and ``b`` changes by a relative `rtol`. The default
`rtol` is `eps(T)` for a floating-point `T`, and `0` for a rational one, where the test is exact;
a given `rtol` is converted exactly to `Rational{BigInt}`, and one that is negative, `NaN` or
infinite throws an `ArgumentError`.

In `Float16` and `Float32`, the result can differ from that of the `Float64` tableau of the same
constructor: the residual of the rounded entries at a low ``k`` can be larger, relative to its
bound, than the residual at the true linear order plus one, so that no `rtol` passes the one and
stops at the other.
"""
function linear_order(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <: Real}
    r = _exact_rtol(rtol)
    A, b = _exact_entries(tab)
    v = ones(_Exact, tab.s)
    w = ones(_Exact, tab.s)
    kfactorial = one(BigInt)
    q = 0
    for k in 1:(2 * tab.s)
        kfactorial *= k
        bound = r * k * sum(abs.(b) .* w)
        abs(sum(b .* v) - 1 // kfactorial) <= bound || break
        q = k
        v = A * v
        w = abs.(A) * w
    end
    return q
end

"""
    pade_type(tab::Tableau{T}; rtol)

Return `(deg P, deg Q)` where the stability function ``R = P/Q`` of `tab` is the Padé
approximation of ``\\exp(z)`` of that type, that is where the [`linear_order`](@ref) of `tab`
equals ``\\deg P + \\deg Q``, and `nothing` otherwise. The degrees are `Int`s.

The degrees follow from the exact zero count of [`stability_at_infinity`](@ref), with the bound
``B_k`` of each coefficient for a relative change `rtol` of each stored entry of `a` and `b`, and
the linear order from the exact residual test of [`linear_order`](@ref), with the bound
``\\mathrm{rtol} \\cdot k \\cdot |b|^T |A|^{k-1} 𝟙``; both read the same `rtol`. The default
`rtol` is `eps(T)` for a floating-point `T` and `0` for a rational one.

In `Float16` and `Float32`, the result can differ from that of the `Float64` tableau of the same
constructor, because the linear order can (see [`linear_order`](@ref)).
"""
function pade_type(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <: Real}
    dP, dQ = _stability_degrees(tab, rtol)
    return linear_order(tab; rtol) == dP + dQ ? (dP, dQ) : nothing
end

# Polynomial arithmetic on ascending coefficient vectors. A zero polynomial may be empty.

function _padd(p, q)
    n = max(length(p), length(q))
    return [(k <= length(p) ? p[k] : zero(eltype(p))) +
            (k <= length(q) ? q[k] : zero(eltype(q)))
            for k in 1:n]
end

_psub(p, q) = _padd(p, -q)

function _pmul(p::AbstractVector{T}, q::AbstractVector{T}) where {T}
    (isempty(p) || isempty(q)) && return T[]
    r = zeros(T, length(p) + length(q) - 1)
    for i in eachindex(p), j in eachindex(q)

        r[i + j - 1] += p[i] * q[j]
    end
    return r
end

# p(-z)
_reflect(p) = [isodd(k) ? -p[k + 1] : p[k + 1] for k in 0:(length(p) - 1)]

# |p(iy)|² as a polynomial in y, with its bounds, for real coefficients: |p(iy)|² = r(iy) with
# r(z) = p(z) p(-z), which is even, so the coefficient of y²ʲ is (-1)ʲ r₂ⱼ and every odd one is 0.
function _abs2_on_imaginary_axis(p::_BoundedPoly, rtol)
    r = _bmul(p, _breflect(p), rtol)
    σ = [isodd(k) ? 0 : iseven(k ÷ 2) ? 1 : -1 for k in 0:(length(r.v) - 1)]
    return _BoundedPoly(σ .* r.v, abs.(σ) .* r.a, abs.(σ) .* r.e)
end

_ptrim(p) = p[1:something(findlast(!iszero, p), 0)]

_pderivative(p) = [k * p[k + 1] for k in 1:(length(p) - 1)]

function _pdivrem(a::Vector{_Exact}, b::Vector{_Exact})
    a, b = _ptrim(a), _ptrim(b)
    q = zeros(_Exact, max(length(a) - length(b) + 1, 0))
    r = copy(a)
    for k in length(q):-1:1
        f = r[k + length(b) - 1] / b[end]
        q[k] = f
        for j in eachindex(b)
            r[k + j - 1] -= f * b[j]
        end
    end
    return q, _ptrim(r)
end

_pdiv(a, b) = first(_pdivrem(a, b))

function _pgcd(a::Vector{_Exact}, b::Vector{_Exact})
    a, b = _ptrim(a), _ptrim(b)
    while !isempty(b)
        a, b = b, last(_pdivrem(a, b))
    end
    return a ./ a[end]
end

# The product of the factors of odd multiplicity of p, by the square-free factorisation of Yun:
# p changes its sign exactly at the real roots of this product.
function _odd_multiplicity_part(p::Vector{_Exact})
    dp = _pderivative(p)
    g = _pgcd(p, dp)
    b = _pdiv(p, g)
    d = _psub(_pdiv(dp, g), _pderivative(b))
    odd = _Exact[1]
    multiplicity = 1
    while length(b) > 1
        a = _pgcd(b, d)
        isodd(multiplicity) && (odd = _pmul(odd, a))
        b = _pdiv(b, a)
        d = _psub(_pdiv(d, a), _pderivative(b))
        multiplicity += 1
    end
    return odd
end

# The Sturm sequence of a polynomial with simple roots, and its number of sign variations at x.
function _sturm_sequence(p::Vector{_Exact})
    seq = [p, _pderivative(p)]
    while length(seq[end]) > 1
        push!(seq, -last(_pdivrem(seq[end - 1], seq[end])))
    end
    return seq
end

function _sign_variations(seq, x)
    signs = filter(!iszero, [sign(evalpoly(x, p)) for p in seq if !isempty(p)])
    return count(k -> signs[k] != signs[k + 1], 1:(length(signs) - 1))
end

# The roots in (0, ∞) of p, which has simple roots and p(0) ≠ 0, in increasing order. Each root is
# bracketed by bisection on the Sturm count until the bracket holds no other root and both of its
# ends round to one value of F, else it throws; the midpoint of the bracket is returned.
function _positive_roots(p::Vector{_Exact}, ::Type{F}) where {F}
    roots = _Exact[]
    length(p) == 1 && return roots
    seq = _sturm_sequence(p)
    bound = 1 + maximum(abs, p[1:(end - 1)]) / abs(p[end])
    vbound = _sign_variations(seq, bound)
    a = zero(_Exact)
    va = _sign_variations(seq, a)
    while va > vbound
        lo, hi, vhi = a, bound, vbound
        for _ in 1:(4 * precision(F) + 4096)
            F(lo) == F(hi) && vhi == va - 1 && break
            mid = (lo + hi) / 2
            vmid = _sign_variations(seq, mid)
            if vmid < va
                hi, vhi = mid, vmid
            else
                lo = mid
            end
        end
        vhi == va - 1 || error("the bisection did not isolate a root of the Sturm sequence")
        F(lo) == F(hi) ||
            error("the bisection did not locate a root to the precision of $F")
        push!(roots, (lo + hi) / 2)
        a, va = hi, vhi
    end
    return roots
end

# The coefficients of the bounded polynomial f in exact arithmetic, each one of magnitude at most
# its bound counted as zero, with the factor xʲ of the lowest nonzero one divided out, and their
# bounds; `nothing` where f is negative just right of 0.
function _positive_part(f::_BoundedPoly)
    g = _Exact[abs(c) <= t ? 0 : _Exact(c) for (c, t) in zip(f.v, f.e)]
    k = findfirst(!iszero, g)
    k === nothing && return _Exact[], _Exact[]
    g[k] < 0 && return nothing, nothing
    n = findlast(!iszero, g)
    return g[k:n], _Exact.(f.e[k:n])
end

# The supremum of the r ≥ 0 with f ≥ 0 on [0, r], as F: the first root at which f changes its sign
# to negative, that is a root of odd multiplicity. Where `touch` is true, a sign change counts only
# where f, with the factor xʲ of its lowest nonzero coefficient divided out, falls below the bound
# -Σₖ eₖ xᵏ of its error at the midpoint between that root and the next, or is negative beyond
# the last root.
# A point where f touches zero then does not end the interval when the error splits it into two
# close roots.
function _nonnegative_until(f::_BoundedPoly, ::Type{F}; touch = false) where {F}
    g, t = _positive_part(f)
    g === nothing && return zero(F)
    isempty(g) && return F(Inf)
    roots = _positive_roots(_odd_multiplicity_part(g), F)
    for (i, ρ) in enumerate(roots)
        if !touch
            return F(ρ)
        elseif i == length(roots)
            g[end] < 0 && return F(ρ)
        else
            x = (ρ + roots[i + 1]) / 2
            evalpoly(x, g) < -evalpoly(x, t) && return F(ρ)
        end
    end
    return F(Inf)
end

# Whether the bounded polynomial f is nonnegative on (0, ∞), decided exactly: with the factor xʲ
# of its lowest nonzero coefficient divided out, f is nonnegative exactly when it is zero, or when
# it is positive at 0 and the part of it of odd multiplicity has no root in (0, ∞), that is when
# the Sturm sequence of that part has as many sign variations at 0 as at the Cauchy bound of its
# roots. No root is located, and nothing is converted to a floating-point type.
function _isnonnegative(f::_BoundedPoly)
    g, _ = _positive_part(f)
    g === nothing && return false
    isempty(g) && return true
    p = _odd_multiplicity_part(g)
    length(p) == 1 && return true
    seq = _sturm_sequence(p)
    bound = 1 + maximum(abs, p[1:(end - 1)]) / abs(p[end])
    return _sign_variations(seq, zero(_Exact)) == _sign_variations(seq, bound)
end

# Whether every root of q, whose constant coefficient is not zero, has a positive real part: the
# Routh–Hurwitz test of q(-z), each entry of the first column of the Routh array of the sign of
# the leading coefficient.
function _has_roots_in_right_half_plane_only(q)
    c = reverse(_ptrim(_Exact.(_reflect(q))))
    r1, r2 = c[1:2:end], c[2:2:end]
    σ = sign(c[1])
    for _ in 1:(length(c) - 1)
        append!(r2, zeros(_Exact, length(r1) - length(r2)))
        sign(r2[1]) == σ || return false
        r1, r2 = r2, r1[2:end] .- r1[1] .* r2[2:end] ./ r2[1]
    end
    return true
end

"""
    isastable(tab::Tableau{T}; rtol) where {T <: Real}

Return whether `tab` is A-stable, that is whether ``|R(z)| ≤ 1`` for every ``z`` with
``\\mathrm{Re}\\, z ≤ 0``. It is decided from the coefficients of ``R = P/Q`` without sampling
``z``, by two conditions:

1. ``Q`` has no zero with ``\\mathrm{Re}\\, z ≤ 0`` (the Routh–Hurwitz test of ``Q(-z)``);
2. ``E(y) = |Q(iy)|^2 - |P(iy)|^2 ≥ 0`` for every real ``y`` (a sign count of the polynomial
   ``E`` on ``y > 0``, by its square-free factorisation and a Sturm sequence).

Together they are sufficient for A-stability, and equivalent to it where ``P`` and ``Q`` have no
common zero. A zero of ``Q`` with ``\\mathrm{Re}\\, z ≤ 0`` that ``P`` cancels fails the first
condition, so that such a tableau is not called A-stable.

``P`` and ``Q`` are computed exactly, in `Rational{BigInt}`, from the stored entries of `a` and
`b`, with the exact zero count of [`stability_at_infinity`](@ref): each coefficient of degree
``k ≥ 1`` that is not zero after the count carries the bound ``B_k`` on its change when every
entry of ``M`` changes by a relative `rtol`, with ``M = A - 𝟙 b^T`` for ``P`` and ``M = A`` for
``Q``, and the constant and a zero carry 0. The exact products and sums that make ``E`` carry
these bounds on, to first order, and a coefficient of ``E`` counts as zero when its magnitude is
at most its bound. Both conditions are then decided exactly. The default `rtol` is `eps(T)` for a
floating-point `T` and `0` for a rational one, where every bound is 0. Returns a `Bool`.
"""
function isastable(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <: Real}
    return _isastable(_bounded_stability_function(tab, rtol)...)
end

# The two conditions of `isastable` on the bounded P and Q.
function _isastable(P::_BoundedPoly, Q::_BoundedPoly)
    E = _bsub(_abs2_on_imaginary_axis(Q, 0), _abs2_on_imaginary_axis(P, 0))
    return _has_roots_in_right_half_plane_only(Q.v) && _isnonnegative(E)
end

"""
    islstable(tab::Tableau{T}; rtol) where {T <: Real}

Return whether `tab` is L-stable: [`isastable`](@ref) and ``R(∞) = 0``, that is
``\\deg P < \\deg Q`` by the exact zero count of [`stability_at_infinity`](@ref), with the bound
``B_k`` of each coefficient for a relative change `rtol` of each stored entry of `a` and `b`. The
keyword `rtol` is that of both; its default is `eps(T)` for a floating-point `T` and `0` for a
rational one. Returns a `Bool`.
"""
function islstable(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <: Real}
    P, Q = _bounded_stability_function(tab, rtol)
    return _isastable(P, Q) && _degree(P.v) < _degree(Q.v)
end

"""
    real_stability_interval(tab::Tableau{T}; rtol) where {T <: Real}

Return the supremum of the ``r ≥ 0`` with ``|R(x)| ≤ 1`` for every ``x ∈ [-r, 0]``, of type
`float(T)`, and `Inf` where no bound exists. A point where ``|R| = 1`` and ``|R| ≤ 1`` on both
sides does not end the interval.

It is decided from the coefficients of ``R = P/Q``: the interval ends at the first ``u > 0`` where
``Q(-u)^2 - P(-u)^2`` changes its sign to negative, found by a square-free factorisation and a
Sturm sequence in exact rational arithmetic, and each endpoint is located by bisection to
the precision of `float(T)`. ``P`` and ``Q`` are computed exactly from the stored entries of `a`
and `b`, with the exact zero count of [`stability_at_infinity`](@ref) and the bound ``B_k`` of
each coefficient for a relative change `rtol` of each stored entry; a coefficient of
``Q(-u)^2 - P(-u)^2`` counts as zero when its magnitude is at most the bound that the exact
products and sums carry on, as in [`isastable`](@ref). For a nonzero `rtol`, a root where the
polynomial changes its sign then ends the interval only where the polynomial, with the factor
``u^j`` of its lowest nonzero coefficient divided out, falls below the bound
``-\\sum_k e_k u^k`` of its change, with ``e_k`` the bound of its coefficient ``k``, at the
midpoint between that root and the next, or is negative beyond the last root, so that a
touching point that the change of the entries splits into two close roots does not end it. The
default `rtol` is `eps(T)` for a floating-point `T` and `0` for a rational one, where every bound
is 0; one that is negative, `NaN` or infinite throws an `ArgumentError`.

Throws an error where the bisection does not locate an endpoint to the precision of `float(T)`
in its step budget, such as the endpoint ``2^{-10000}`` of ``R(z) = 1 + 2^{10001} z``.
"""
function real_stability_interval(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <:
                                                                                        Real}
    P, Q = _breflect.(_bounded_stability_function(tab, rtol))
    G = _bsub(_bmul(Q, Q, 0), _bmul(P, P, 0))
    return _nonnegative_until(G, float(T); touch = !iszero(rtol))
end

"""
    imaginary_stability_interval(tab::Tableau{T}; rtol) where {T <: Real}

Return the supremum of the ``r ≥ 0`` with ``|R(iy)| ≤ 1`` for every ``y ∈ [-r, r]``, of type
`float(T)`, and `Inf` where no bound exists. A point where ``|R| = 1`` and ``|R| ≤ 1`` on both
sides does not end the interval, and an interval where ``|R(iy)| > 1`` for every small
``y ≠ 0`` is exactly `0`.

It is decided from the coefficients of ``R = P/Q``, by the sign of
``E(y) = |Q(iy)|^2 - |P(iy)|^2`` on ``y > 0`` as in [`real_stability_interval`](@ref), with the
same exact computation of ``P`` and ``Q`` from the stored entries of `a` and `b`, the same zero
count, the same bounds for a relative change `rtol` of each stored entry, the same test of a
touching point and the same default `rtol`, `eps(T)` for a floating-point `T` and `0` for a
rational one.
"""
function imaginary_stability_interval(tab::Tableau{T}; rtol = _default_entry_rtol(T)) where {T <:
                                                                                             Real}
    P, Q = _bounded_stability_function(tab, rtol)
    E = _bsub(_abs2_on_imaginary_axis(Q, 0), _abs2_on_imaginary_axis(P, 0))
    return _nonnegative_until(E, float(T); touch = !iszero(rtol))
end

# The coefficients, in ν, of the denominator D and of the numerators of det M and det(M + I),
# where M(ν) is the amplification matrix of one step on q̇ = p, ṗ = -q with the step ν, the
# tableau q acting on q̇ and the tableau p on ṗ. The stages solve (I + ν K) X = V, and
# M = I + ν W X, so that det(I + ν W X) = det(I + ν K + ν V W) / det(I + ν K). Each comes with
# its first-order bound for the tolerance rtol.
function _amplification_coefficients(q::Tableau{T}, p::Tableau{T}, rtol) where {T}
    s = q.s
    o, z = ones(T, s), zeros(T, s)
    Z = zeros(T, s, s)
    K = [Z -Matrix{T}(q.a); Matrix{T}(p.a) Z]
    V = [o z; z o]
    W = [transpose(z) transpose(Vector{T}(q.b)); -transpose(Vector{T}(p.b)) transpose(z)]
    VW = V * W
    D = _det_coefficients_bounded(-K, rtol)
    N1 = _det_coefficients_bounded(-(K + VW), rtol)
    N2 = _bscale(4, _det_coefficients_bounded(-(K + VW / 2), rtol))
    return D, N1, N2
end

"""
    imaginary_stability_interval(tab::PartitionedTableau{T}; rtol) where {T <: Real}

Return the supremum of the ``r ≥ 0`` such that the amplification matrix ``M(ν)`` of one step, in the
variables ``(ωq, p)``, on the harmonic oscillator ``\\dot{q} = p``, ``\\dot{p} = -ω^2 q``, with
``ν = h ω``, the tableau `tab.q` acting on ``\\dot{q}`` and the tableau `tab.p` on ``\\dot{p}``, has
spectral radius at most 1 for every ``ν ∈ [0, r]``; of type `float(T)`, and `Inf` where no bound
exists. For a tableau paired with itself, it equals the interval of that tableau, up to round-off
for a floating-point `T`.

The spectral radius of the real ``2 × 2`` matrix ``M`` is at most 1 exactly when
``|\\det M| ≤ 1``, ``\\det(I + M) ≥ 0`` and ``\\det(I - M) ≥ 0``. With ``\\det M = N_1/D`` and
``\\det(I + M) = N_2/D`` as quotients of polynomials in ``ν``, these are the polynomial
conditions ``D^2 - N_1^2 ≥ 0``, ``D N_2 ≥ 0`` and ``D (2D + 2N_1 - N_2) ≥ 0``, each decided as in
[`real_stability_interval`](@ref), and the interval ends at the first point where one of them
turns negative. For a floating-point `T`, the coefficients of ``D``, ``N_1`` and ``N_2`` come
from the Faddeev–LeVerrier recursion with a first-order bound on their round-off, for entries of
the tableaus that carry a relative error `rtol`, and none of them counts as zero. A coefficient
of a condition ``g`` counts as zero when its magnitude is at most its bound, which the products
and sums that make ``g`` carry on as in [`isastable`](@ref). With the factor ``ν^j`` of its
lowest nonzero coefficient divided out, a root where ``g`` changes its sign ends the interval only
where ``g`` falls below ``-\\sum_k e_k ν^k``, with ``e_k`` the bound of its coefficient ``k``,
at the midpoint between that root and the next, or is negative beyond the last root: a point
where a condition touches zero, such as ``\\det(I + M) = 0`` at ``M = -I`` for the Gauss
tableaus, then does not end the interval when round-off splits it into two close roots. The
default `rtol` is `16 * eps(T)` for a floating-point `T` and `0` for a rational one, where every
decision is exact; an `rtol` that is negative, `NaN` or infinite throws an `ArgumentError`.
"""
function imaginary_stability_interval(
        tab::PartitionedTableau{T}; rtol = _default_rtol(T)) where {T <: Real}
    _check_rtol(rtol)
    _check_finite(tab.q)
    _check_finite(tab.p)
    D, N1, N2 = _amplification_coefficients(tab.q, tab.p, rtol)
    conditions = (_bsub(_bmul(D, D, rtol), _bmul(N1, N1, rtol)), _bmul(D, N2, rtol),
        _bmul(D, _bsub(_badd(_bscale(2, D), _bscale(2, N1)), N2), rtol))
    return minimum(_nonnegative_until(g, float(T); touch = true) for g in conditions)
end

"""
    algebraic_stability_matrix(tab::Tableau{T})

Return the matrix ``M = B A + A^T B - b b^T``, ``B = \\mathrm{diag}(b)``, of `tab` as a
`Matrix{T}`, computed in the element type `T` with no tolerance. `tab` is algebraically stable
when ``b_i ≥ 0`` for every ``i`` and ``M`` is positive semidefinite
([`isalgebraicallystable`](@ref)); ``M = 0`` for a symplectic tableau.
"""
function algebraic_stability_matrix(tab::Tableau{T}) where {T}
    a, b = tab.a, tab.b
    return T[b[i] * a[i, j] + b[j] * a[j, i] - b[i] * b[j]
             for i in 1:(tab.s), j in 1:(tab.s)]
end

"""
    isalgebraicallystable(tab::Tableau{T}; rtol) where {T <: Real}

Return whether `tab` is algebraically stable: every weight ``b_i ≥ 0``, and the
[`algebraic_stability_matrix`](@ref) ``M`` is positive semidefinite. The semidefinite test is a
symmetric elimination that pivots on the largest diagonal entry; ``M`` is positive semidefinite
when each pivot is positive until the remaining block is zero.

The decision is exact for a rational `T`. For a floating-point `T`, a weight, a pivot or an entry
of the remaining block counts as zero when its magnitude is at most ``\\mathrm{rtol} \\cdot m``,
with ``m`` the largest magnitude of an entry of ``M`` and ``b``. The default `rtol` is
`16 * eps(T)` for a floating-point `T` and `0` for a rational one; an `rtol` that is negative,
`NaN` or infinite throws an `ArgumentError`. Returns a `Bool`.
"""
function isalgebraicallystable(tab::Tableau{T}; rtol = _default_rtol(T)) where {T <: Real}
    _check_rtol(rtol)
    _check_finite(tab)
    M = algebraic_stability_matrix(tab)
    tol = rtol * max(maximum(abs, M), maximum(abs, tab.b))
    all(>=(-tol), tab.b) || return false
    while !isempty(M)
        d, k = findmax(LinearAlgebra.diag(M))
        d <= tol && return all(x -> abs(x) <= tol, M)
        rest = [i for i in axes(M, 1) if i != k]
        M = M[rest, rest] - (M[rest, k] / d) * transpose(M[k, rest])
    end
    return true
end

"""
    stability_region(tab::Tableau{T}; xlims = (-6.0, 2.0), ylims = (-4.0, 4.0), n = 201)

Return the data of the stability region of `tab` on a grid of the complex plane, as a
`NamedTuple` `(x, y, absR)`: `x` and `y` are the `n` equally spaced points of the closed
intervals `xlims` and `ylims`, and `absR[i, j] = |R(x[i] + im * y[j])|`, with `absR[i, j] = Inf`
wherever ``Q(x_i + i y_j) = 0``. All three hold `float(T)`. The stability region is the set where
`absR ≤ 1`.

Throws an `ArgumentError` when a limit is not finite, when a window is not increasing, or when
`n < 2`; the limits are checked after their conversion to `float(T)`.
"""
function stability_region(tab::Tableau{T}; xlims = (-6.0, 2.0), ylims = (-4.0, 4.0),
        n = 201) where {T <: Real}
    F = float(T)
    xl, yl = F.(xlims), F.(ylims)
    finite = all(isfinite, (xl..., yl...))
    increasing = xl[1] < xl[2] && yl[1] < yl[2]
    finite && increasing && n >= 2 ||
        throw(ArgumentError("the window must have finite, increasing limits and n ≥ 2"))
    R = stability_function(tab)
    P, Q = F.(R.P), F.(R.Q)
    x = collect(range(xl[1], xl[2]; length = n))
    y = collect(range(yl[1], yl[2]; length = n))
    absR = [_abs_quotient(P, Q, complex(xi, yj)) for xi in x, yj in y]
    return (; x, y, absR)
end

function _abs_quotient(P, Q, z)
    q = evalpoly(z, Q)
    return iszero(q) ? oftype(abs(q), Inf) : abs(evalpoly(z, P) / q)
end
