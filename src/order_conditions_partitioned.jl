# The order conditions and the classical order of a partitioned tableau, from the bicoloured
# rooted trees of `rooted_trees.jl`.

@doc raw"""
    order_conditions(tab::PartitionedTableau{T}, p)

Return the order conditions of the partitioned tableau `tab` for the bicoloured rooted trees of
order 1 to `p`: a vector with one entry `(tree = t, residual = r)` per bicoloured tree ``t``, by
increasing order of the trees; within one order, the order of the entries is not specified.

A node of colour `false` belongs to the `q` equation, with the tableau `tab.q` (``A_q = a``,
``b_q = b``), and a node of colour `true` to the `p` equation, with `tab.p` (``A_p = ā``,
``b_p = b̄``). The residual is

```math
r = b_{\mathrm{root}}^T ψ(t) - \frac{1}{γ(t)} ,
```

with ``b_{\mathrm{root}}`` the weights of the colour of the root and ``γ(t)`` the density of the
uncoloured tree. The tree with one node has ``ψ = 𝟙``, and a tree with the subtrees
``t_1, …, t_m`` has ``ψ(t) = (A_{t_1} ψ(t_1)) ⋯ (A_{t_m} ψ(t_m))``, entrywise, where ``A_{t_i}``
is the matrix of the colour of the root of ``t_i``: an edge takes the matrix of its child. So the
conditions use the row sums ``A_q 𝟙`` and ``A_p 𝟙``, not the stored nodes `tab.q.c` and
`tab.p.c`. The pair has order at least ``p`` on an autonomous partitioned problem where every
residual of the trees of order ``p`` or less is zero. On a non-autonomous problem its order can
be lower, where the stored nodes of a tableau are not its row sums (see [`isconsistent`](@ref))
or where `tab.q.c` and `tab.p.c` differ.

No tolerance is applied, and no residual is simplified. A residual has the element type `T` of
the tableau, such as `Float64`, `BigFloat` or a symbolic type, and `Rational{BigInt}` for an
integer or rational `T`. `p = 0` gives an empty vector.

Throws an `ArgumentError` when `p` is negative or when a coefficient of `a` or `b` of `tab.q` or
`tab.p` is not finite.
"""
function order_conditions(tab::PartitionedTableau{T}, p::Integer) where {T}
    p >= 0 || throw(ArgumentError("the order p must be nonnegative"))
    _check_finite(tab.q)
    _check_finite(tab.p)
    Aq, Ap = Matrix{T}(tab.q.a), Matrix{T}(tab.p.a)
    bq, bp = Vector{T}(tab.q.b), Vector{T}(tab.p.b)
    trees = _bicolored_trees_to(p)
    Aψ = Vector{Vector{T}}(undef, length(trees))
    return map(enumerate(trees)) do (i, t)
        ψ = _bicolored_stage_vector(t, Aψ, T, tab.s)
        root = first(t.colors)
        Aψ[i] = (root ? Ap : Aq) * ψ
        (tree = t, residual = _tree_residual(root ? bp : bq, ψ, t))
    end
end

@doc raw"""
    computed_order(tab::PartitionedTableau{T}; pmax = 10, rtol)

Return the classical order of the partitioned tableau `tab`, computed from the order conditions
of the bicoloured trees (see [`order_conditions`](@ref)), as a named tuple
`(order, route, exact, q, p)`. The fields `q` and `p` are the results of
[`computed_order`](@ref) for the tableaus `tab.q` and `tab.p`, with the same `pmax` and `rtol`.
The fields `order`, an `Int`, `route` and `exact` of the pair follow these rules:

1. For each order ``n`` from 1 to `pmax`, the order conditions of the bicoloured trees of order
   ``n`` are tested. Where one fails, the result is `(n - 1, :trees, true)`.
2. Where all hold and the two tableaus have the same `a` and `b`, the pair is one Runge-Kutta
   method, and its `order`, `route` and `exact` are those of `q`.
3. Otherwise the result is `(pmax, :trees, exact)`, where `exact` is `true` when `q` or `p` is
   exact with the order `pmax`. The trees of one colour are the trees of one tableau, so the
   order of the pair is at most the order of each tableau. Where `exact` is `false`, the order is
   a lower bound: a larger `pmax` can give a larger order.

The order condition of a tree ``t`` holds when

```math
|b_{\mathrm{root}}^T ψ(t) - 1/γ(t)| ≤ \mathrm{rtol} \cdot |t| \cdot |b_{\mathrm{root}}|^T |ψ|(t) ,
```

where ``|ψ|(t)`` is ``ψ(t)`` built from ``|A_q|`` and ``|A_p|``, and both sides take
``b_{\mathrm{root}}`` from the colour of the root. The default `rtol` is `16 * eps(T)` for a
floating-point `T` and `0` for a rational one, where every test is exact.

The order is the order on an autonomous partitioned problem; on a non-autonomous problem it can be
lower, as [`order_conditions`](@ref) explains. It does not read the stated order `order(tab)`.

Throws an `ArgumentError` when `pmax < 1`, when `rtol` is negative, `NaN` or infinite, or
when a coefficient of `a` or `b` of `tab.q` or `tab.p` is not finite.
"""
function computed_order(tab::PartitionedTableau{T}; pmax::Integer = 10,
        rtol = _default_rtol(T)) where {T <: Real}
    pmax >= 1 || throw(ArgumentError("pmax must be at least 1"))
    _check_rtol(rtol)
    _check_finite(tab.q)
    _check_finite(tab.p)
    q = computed_order(tab.q; pmax = pmax, rtol = rtol)
    p = computed_order(tab.p; pmax = pmax, rtol = rtol)

    s = tab.s
    Aq, Ap = Matrix{T}(tab.q.a), Matrix{T}(tab.p.a)
    absAq, absAp = abs.(Aq), abs.(Ap)
    bq, bp = Vector{T}(tab.q.b), Vector{T}(tab.p.b)
    absbq, absbp = abs.(bq), abs.(bp)
    trees = BicoloredTree[]
    starts = [1]
    Aψ = Vector{T}[]
    absAψ = Vector{T}[]
    for n in 1:pmax
        _push_bicolored_order!(trees, starts)
        for i in starts[n]:(starts[n + 1] - 1)
            t = trees[i]
            ψ = _bicolored_stage_vector(t, Aψ, T, s)
            aψ = _bicolored_stage_vector(t, absAψ, T, s)
            root = first(t.colors)
            push!(Aψ, (root ? Ap : Aq) * ψ)
            push!(absAψ, (root ? absAp : absAq) * aψ)
            abs(_tree_residual(root ? bp : bq, ψ, t)) <=
            rtol * n * sum((root ? absbp : absbq) .* aψ) ||
                return (order = n - 1, route = :trees, exact = true, q = q, p = p)
        end
    end

    if tab.q.a == tab.p.a && tab.q.b == tab.p.b
        return (order = q.order, route = q.route, exact = q.exact, q = q, p = p)
    end
    exact = (q.exact && q.order == pmax) || (p.exact && p.order == pmax)
    return (order = Int(pmax), route = :trees, exact = exact, q = q, p = p)
end
