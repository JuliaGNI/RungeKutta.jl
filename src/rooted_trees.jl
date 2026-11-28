# Rooted trees for the order conditions of a Runge-Kutta tableau (Butcher's theory).
#
# The trees of all orders up to the largest one requested so far are kept in one enumeration, by
# increasing order. A tree with the subtrees t₁, …, tₘ stores their positions in that enumeration,
# in non-increasing order, so that each tree is enumerated exactly once.

"""
    RootedTree

A rooted tree, with its level sequence (the depths of its nodes in preorder, the root at depth 1),
the positions of its subtrees in the enumeration of all trees by increasing order, its density
``γ(t)`` and its symmetry ``σ(t)``.
"""
struct RootedTree
    levels::Vector{Int}
    children::Vector{Int}
    γ::Int
    σ::Int
end

Base.copy(t::RootedTree) = RootedTree(copy(t.levels), copy(t.children), t.γ, t.σ)

"The order ``|t|`` of the tree `t`, its number of nodes."
tree_order(t::RootedTree) = length(t.levels)

"The level sequence of the tree `t`: the depths of its nodes in preorder, the root at depth 1."
levels(t::RootedTree) = copy(t.levels)

"""
The density ``γ(t)`` of the tree `t`: ``|t|`` times the densities of its subtrees, so that the
order condition of `t` reads ``b^T ψ(t) = 1/γ(t)``.
"""
density(t::RootedTree) = t.γ

"""
The symmetry ``σ(t)`` of the tree `t`: the order of its automorphism group, the product of the
symmetries of its subtrees and of ``m!`` for each subtree that occurs ``m`` times.
"""
symmetry(t::RootedTree) = t.σ

# The trees of order 1, 2, … in one enumeration; _TREE_STARTS[n] is the position of the first tree
# of order n, and _TREE_STARTS[end] the position after the last tree.
const _TREES = RootedTree[]
const _TREE_STARTS = [1]
const _TREE_LOCK = ReentrantLock()

# The tree of order n with the subtrees at the positions `children`, in non-increasing order.
function _make_tree(n, children)
    levels = [1]
    γ = n
    σ = 1
    multiplicity = 0
    for (i, k) in enumerate(children)
        t = _TREES[k]
        append!(levels, t.levels .+ 1)
        γ *= t.γ
        σ *= t.σ
        multiplicity = (i > 1 && children[i - 1] == k) ? multiplicity + 1 : 1
        σ *= multiplicity
    end
    return RootedTree(levels, copy(children), γ, σ)
end

# Push each tree of order n whose subtrees take the positions `children` and then subtrees of
# total order `rest`, each at a position no larger than `largest`.
function _push_trees!(trees, n, rest, largest, children)
    if rest == 0
        push!(trees, _make_tree(n, children))
        return trees
    end
    for k in min(largest, _TREE_STARTS[rest + 1] - 1):-1:1
        push!(children, k)
        _push_trees!(trees, n, rest - tree_order(_TREES[k]), k, children)
        pop!(children)
    end
    return trees
end

# The trees of order 1 … p, by increasing order, in a new vector. The enumeration grows under a
# lock, and the trees are shared with the cache; a caller that hands a tree on copies it.
function _trees_to(p::Integer)
    lock(_TREE_LOCK) do
        while length(_TREE_STARTS) <= p
            n = length(_TREE_STARTS)
            append!(_TREES, _push_trees!(RootedTree[], n, n - 1, length(_TREES), Int[]))
            push!(_TREE_STARTS, length(_TREES) + 1)
        end
        return _TREES[1:(_TREE_STARTS[p + 1] - 1)]
    end
end

"""
    rooted_trees(n)

The rooted trees of order `n`, as new copies of the enumeration.
"""
rooted_trees(n::Integer) = [copy(t) for t in _trees_to(n) if tree_order(t) == n]

# The stage vectors ψ(t) of the elementary weights bᵀψ(t) of `trees`, and the same vectors |ψ|(t)
# of |A|. `trees` is a leading part of the enumeration, as `_trees_to` returns it, because
# `children` holds positions in the enumeration. With the subtrees t₁, …, tₘ of t,
# ψ(t) = (A ψ(t₁)) ⋯ (A ψ(tₘ)), entrywise, and ψ of the tree with one node is 𝟙. So a leaf below
# the root contributes A𝟙, never the stored nodes c.
function _stage_vectors(tab::Tableau{T}, trees) where {T}
    A = Matrix{T}(tab.a)
    absA = abs.(A)
    ψ = Vector{Vector{T}}(undef, length(trees))
    aψ = Vector{Vector{T}}(undef, length(trees))
    Aψ = Vector{Vector{T}}(undef, length(trees))
    absAψ = Vector{Vector{T}}(undef, length(trees))
    for (i, t) in enumerate(trees)
        v = ones(T, tab.s)
        w = ones(T, tab.s)
        for k in t.children
            v = v .* Aψ[k]
            w = w .* absAψ[k]
        end
        ψ[i], aψ[i] = v, w
        Aψ[i], absAψ[i] = A * v, absA * w
    end
    return ψ, aψ
end

"""
    stage_vectors(tab, p)

The stage vectors ``ψ(t)`` and ``|ψ|(t)`` of `tab` for the trees of order 1 … `p`, in the order of
their enumeration: the elementary weight of a tree ``t`` is ``b^T ψ(t)``, and ``|ψ|(t)`` is
``ψ(t)`` of ``|A|``.
"""
stage_vectors(tab::Tableau, p::Integer) = _stage_vectors(tab, _trees_to(p))

# Bicoloured rooted trees for the order conditions of a partitioned tableau. They are enumerated
# as the rooted trees are, with a root colour before the subtrees, but each call builds its own
# enumeration and no enumeration is kept between calls.

"""
    BicoloredTree

A bicoloured rooted tree, with its level sequence (the depths of its nodes in preorder, the root
at depth 1), the colour of each node in the same order (`false` for the `q` equation, `true` for
the `p` equation of a [`PartitionedTableau`](@ref)), the positions of its subtrees in an
enumeration of the bicoloured trees by increasing order, its density ``γ(t)`` and its symmetry
``σ(t)``.
"""
struct BicoloredTree
    levels::Vector{Int}
    colors::Vector{Bool}
    children::Vector{Int}
    γ::Int
    σ::Int
end

"The order ``|t|`` of the bicoloured tree `t`, its number of nodes."
tree_order(t::BicoloredTree) = length(t.levels)

"The level sequence of the bicoloured tree `t`: the depths of its nodes in preorder."
levels(t::BicoloredTree) = copy(t.levels)

"""
The colours of the nodes of the bicoloured tree `t`, in the preorder of [`levels`](@ref): `false`
for a node of the `q` equation, `true` for a node of the `p` equation.
"""
colors(t::BicoloredTree) = copy(t.colors)

"The density ``γ(t)`` of the bicoloured tree `t`, the density of its uncoloured tree."
density(t::BicoloredTree) = t.γ

"""
The symmetry ``σ(t)`` of the bicoloured tree `t`: the order of its group of automorphisms that
keep the colours, the product of the symmetries of its subtrees and of ``m!`` for each coloured
subtree that occurs ``m`` times.
"""
symmetry(t::BicoloredTree) = t.σ

# The tree of order n with the root colour `color` and the subtrees at the positions `children` of
# `trees`, in non-increasing order.
function _make_bicolored_tree(trees, n, color, children)
    levels = [1]
    colors = [color]
    γ = n
    σ = 1
    multiplicity = 0
    for (i, k) in enumerate(children)
        t = trees[k]
        append!(levels, t.levels .+ 1)
        append!(colors, t.colors)
        γ *= t.γ
        σ *= t.σ
        multiplicity = (i > 1 && children[i - 1] == k) ? multiplicity + 1 : 1
        σ *= multiplicity
    end
    return BicoloredTree(levels, colors, copy(children), γ, σ)
end

# Push to `new` each tree of order n with the root colour `color` whose subtrees take the positions
# `children` of `trees` and then subtrees of total order `rest`, each at a position no larger than
# `largest`. starts[k] is the position of the first tree of order k in `trees`.
function _push_bicolored_trees!(new, trees, starts, n, color, rest, largest, children)
    if rest == 0
        push!(new, _make_bicolored_tree(trees, n, color, children))
        return new
    end
    for k in min(largest, starts[rest + 1] - 1):-1:1
        push!(children, k)
        _push_bicolored_trees!(
            new, trees, starts, n, color, rest - tree_order(trees[k]), k, children)
        pop!(children)
    end
    return new
end

# Append the bicoloured trees of the next order n = length(starts) to `trees`, those with the root
# colour `false` first, and the position after the last one to `starts`.
function _push_bicolored_order!(trees, starts)
    n = length(starts)
    new = BicoloredTree[]
    for color in (false, true)
        _push_bicolored_trees!(new, trees, starts, n, color, n - 1, length(trees), Int[])
    end
    append!(trees, new)
    push!(starts, length(trees) + 1)
    return trees
end

# The bicoloured trees of order 1 … p, by increasing order, in a new enumeration.
function _bicolored_trees_to(p::Integer)
    trees = BicoloredTree[]
    starts = [1]
    while length(starts) <= p
        _push_bicolored_order!(trees, starts)
    end
    return trees
end

"""
    bicolored_trees(n)

The bicoloured rooted trees of order `n`, with both root colours, in a new enumeration.
"""
bicolored_trees(n::Integer) = [t for t in _bicolored_trees_to(n) if tree_order(t) == n]

# The stage vector ψ(t) of the bicoloured tree t, from the products Aψ[k] = A_{colour(k)} ψ(k) of
# the trees before it in the enumeration. With the subtrees t₁, …, tₘ of t,
# ψ(t) = (A_{colour(t₁)} ψ(t₁)) ⋯ (A_{colour(tₘ)} ψ(tₘ)), entrywise: an edge takes the matrix of
# the colour of its child. ψ of a tree with one node is 𝟙, so a leaf below the root contributes
# A_q𝟙 or A_p𝟙, never the stored nodes c.
function _bicolored_stage_vector(t::BicoloredTree, Aψ, ::Type{T}, s) where {T}
    v = ones(T, s)
    for k in t.children
        v = v .* Aψ[k]
    end
    return v
end
