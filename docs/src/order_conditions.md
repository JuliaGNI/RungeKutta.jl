```@meta
CurrentModule = RungeKutta
DocTestSetup = :(using RungeKutta)
```

# Order Conditions

A Runge-Kutta tableau $(a_{ij}, b_i, c_i)$ with $s$ stages advances the solution of
$\dot{y} = f(y)$ by
```math
Y_i = y_0 + h \sum_{j=1}^{s} a_{ij} f(Y_j) , \qquad
y_1 = y_0 + h \sum_{i=1}^{s} b_i f(Y_i) .
```
Its classical order is the largest $p$ such that the local error $y_1 - y(h)$ is of size
$O(h^{p+1})$ for every smooth $f$. This page derives the classical order from the coefficients,
as [`order_conditions`](@ref) and [`computed_order`](@ref) compute it, and describes the stage
order, the error constant and the partitioned case. The stability function and the linear order
are on the page [Stability](stability.md); the functions are listed on the page
[Diagnostics](diagnostics.md). A general reference for the theory is the book of
Butcher [Butcher:2016](@cite).

The examples check properties of rational tableaus in exact arithmetic, `Rational{BigInt}`, the
Lobatto IIIB tableau with two stages among them, and of the other Gauß, Radau and Lobatto
tableaus in `BigFloat`:

```jldoctest oc
julia> QQ = Rational{BigInt}
Rational{BigInt}
```


## Rooted trees and elementary weights

The Taylor expansions of the exact and of the numerical solution are sums over rooted trees
[Butcher:1963](@cite). A rooted tree $t$ is either the tree $•$ with a single node, or a root
joined to the subtrees $t_1, …, t_m$, written $t = [t_1, …, t_m]$. The number of nodes is
$|t|$. For each tree, the density $γ(t)$, the symmetry $σ(t)$ and the stage vector $ψ(t)$ are
defined by recursion over the subtrees:
```math
\begin{aligned}
γ(•) &= 1 , & γ(t) &= |t| \, γ(t_1) \cdots γ(t_m) , \\
ψ(•) &= 𝟙 , & ψ(t) &= (A ψ(t_1)) \cdots (A ψ(t_m)) ,
\end{aligned}
```
where the product of vectors is taken entrywise and $𝟙$ is the vector of ones. The symmetry
$σ(t)$ is the number of permutations of the nodes of $t$ that map the tree onto itself. The
elementary weight of $t$ is $b^T ψ(t)$. A tableau has classical order $p$ or more exactly where
```math
b^T ψ(t) = \frac{1}{γ(t)} \qquad \text{for every tree } t \text{ with } |t| ≤ p .
```
The stage vector is built from $A$ alone, so the nodes enter the conditions as the row sums
$c = A 𝟙$. With this $c$, the eight trees with at most four nodes give these conditions; the level
sequence lists the depth of each node, from the root, in the order of a depth-first walk:
```math
\begin{array}{ccccl}
|t| & \text{level sequence} & γ(t) & σ(t) & \text{condition} \\
\hline
1 & (1) & 1 & 1 & \sum_i b_i = 1 \\
2 & (1, 2) & 2 & 1 & \sum_i b_i c_i = 1/2 \\
3 & (1, 2, 2) & 3 & 2 & \sum_i b_i c_i^2 = 1/3 \\
3 & (1, 2, 3) & 6 & 1 & \sum_{i,j} b_i a_{ij} c_j = 1/6 \\
4 & (1, 2, 2, 2) & 4 & 6 & \sum_i b_i c_i^3 = 1/4 \\
4 & (1, 2, 3, 2) & 8 & 1 & \sum_{i,j} b_i c_i a_{ij} c_j = 1/8 \\
4 & (1, 2, 3, 3) & 12 & 2 & \sum_{i,j} b_i a_{ij} c_j^2 = 1/12 \\
4 & (1, 2, 3, 4) & 24 & 1 & \sum_{i,j,k} b_i a_{ij} a_{jk} c_k = 1/24
\end{array}
```
[`order_conditions`](@ref)`(tab, p)` returns one entry `(tree = t, residual = r)` per tree with
at most `p` nodes, with the residual $r = b^T ψ(t) - 1/γ(t)$ and no tolerance. The number of
trees with $n = 1, …, 10$ nodes is 1, 1, 2, 4, 9, 20, 48, 115, 286, 719:

```jldoctest oc
julia> diff([0; [length(order_conditions(TableauExplicitEuler(QQ), p)) for p in 1:10]])
10-element Vector{Int64}:
   1
   1
   2
   4
   9
  20
  48
 115
 286
 719
```

The classical Runge-Kutta tableau `TableauRK4` satisfies the 8 conditions of the trees with at
most four nodes, and each of the 9 conditions of the trees with five nodes fails, so its
classical order is 4. The sequence of the trees with one number of nodes is not specified, so
the examples count the residuals or sort them:

```jldoctest oc
julia> [length(order_conditions(TableauRK4(QQ), p)) for p in 1:6]
6-element Vector{Int64}:
  1
  2
  4
  8
 17
 37

julia> all(iszero(r.residual) for r in order_conditions(TableauRK4(QQ), 4))
true

julia> count(!iszero, [r.residual for r in order_conditions(TableauRK4(QQ), 5)])
9

julia> sort([r.residual for r in order_conditions(TableauHeun2(QQ), 3)])
4-element Vector{Rational{BigInt}}:
 -1//6
   0
   0
  1//6
```

The tableau of Heun's method with two stages satisfies the conditions of the two trees with at
most two nodes, and fails both conditions of the trees with three nodes.


## The nodes and the row sums

A tableau stores its nodes $c$, and the method evaluates a non-autonomous right-hand side
$f(t, y)$ at the times $t_0 + c_i h$. The order conditions above use the row sums $A 𝟙$ instead.
[`isconsistent`](@ref) tells whether the two agree. Where they differ, the classical order that
[`computed_order`](@ref) returns is the order on an autonomous problem $\dot{y} = f(y)$, and the
order on $\dot{y} = f(t, y)$ can be lower. The Lobatto IIIB tableau with two stages stores
$c = (0, 1)$, and its row sums are $(1/2, 1/2)$. Its classical order on an autonomous problem is 2,
and its stage order is 0:

```jldoctest oc
julia> tab = TableauLobattoIIIB(QQ, 2);

julia> tab.c, collect(tab.a * ones(QQ, 2))
(Rational{BigInt}[0, 1], Rational{BigInt}[1//2, 1//2])

julia> isconsistent(tab), computed_order(tab).order, stage_order(tab)
(false, 2, 0)

julia> isconsistent(TableauRK4(QQ))
true
```


## Simplifying assumptions and Butcher's theorem

The number of trees grows fast with the number of nodes. The simplifying assumptions, described
on the page [Runge-Kutta Methods](@ref "Simplifying Assumptions"), reduce the order conditions to
a few conditions on the coefficients:
```math
\begin{aligned}
B(σ) : & \quad \sum_{i=1}^{s} b_i c_i^{k-1} = \frac{1}{k} , & k &= 1, …, σ , \\
C(η) : & \quad \sum_{j=1}^{s} a_{ij} c_j^{k-1} = \frac{c_i^k}{k} , & i &= 1, …, s , \; k = 1, …, η , \\
D(ζ) : & \quad \sum_{i=1}^{s} b_i c_i^{k-1} a_{ij} = \frac{b_j}{k} (1 - c_j^k) , & j &= 1, …, s , \; k = 1, …, ζ .
\end{aligned}
```
By Butcher's theorem [Butcher:1964](@cite), a tableau that satisfies $B(σ)$, $C(η)$ and $D(ζ)$
with $σ ≤ η + ζ + 1$ and $σ ≤ 2η + 2$ has classical order $σ$ or more.

[`computed_order`](@ref) combines the two, and its result names the route it took:

* Where a condition fails, with $n ≤$ `pmax` the smallest number of nodes of a failing tree, the
  classical order is $n - 1$, with `route = :trees` and `exact = true`.
* Where every condition up to `pmax` holds, $B(q_B)$, $C(η)$ and $D(ζ)$ are counted on the nodes
  $c = A 𝟙$, and Butcher's theorem gives the classical order
  $p_{BCD} = \min(q_B, η + ζ + 1, 2η + 2)$ or more. The result is $p_{BCD}$ with
  `route = :simplifying_assumptions` where $p_{BCD}$ exceeds `pmax`, and `pmax` with
  `route = :trees` otherwise.
* The result is exact where it reaches $q_B$: $B(q_B + 1)$ fails, so the condition of the tree
  with $q_B + 1$ nodes all joined to the root fails too. Otherwise `exact = false`: the order is a
  lower bound, and a larger `pmax` can give a larger order.

The default is `pmax = 10`:

```jldoctest oc
julia> computed_order(TableauRK4(QQ))
(order = 4, route = :trees, exact = true)

julia> computed_order(TableauRK4(QQ); pmax = 3)
(order = 3, route = :trees, exact = false)

julia> computed_order(TableauGauss(BigFloat, 3); pmax = 4)
(order = 6, route = :simplifying_assumptions, exact = true)
```

In `BigFloat`, a condition holds when its residual is below a bound that grows with the round-off
of the coefficients; in `Rational{BigInt}` every condition is tested exactly.


## Stage order and order reduction

The stage order of a tableau is the largest $q ≤ s$ such that $C(1), …, C(q)$ hold, on the stored
nodes $c$ ([`stage_order`](@ref)). With $C(q)$, each internal stage $Y_i$ approximates
$y(t_0 + c_i h)$ with a local error of size $O(h^{q+1})$. The stage order is 0 where the stored
nodes are not the row sums. The Gauß, Radau IIA, Radau IA, Lobatto IIIC and Lobatto IIIB
tableaus with three stages have the stage orders 3, 3, 2, 2 and 1, and the classical orders 6,
5, 5, 4 and 4:

```jldoctest oc
julia> [stage_order(f(BigFloat, 3)) for f in (TableauGauss, TableauRadauIIA, TableauRadauIA, TableauLobattoIIIC, TableauLobattoIIIB)]
5-element Vector{Int64}:
 3
 3
 2
 2
 1

julia> [computed_order(f(BigFloat, 3)).order for f in (TableauGauss, TableauRadauIIA, TableauRadauIA, TableauLobattoIIIC, TableauLobattoIIIB)]
5-element Vector{Int64}:
 6
 5
 5
 4
 4
```

On stiff problems, the observed order of convergence can fall below the classical order, towards
the stage order. An example is the problem $\dot{y} = λ (y - φ(t)) + φ'(t)$ of Prothero and
Robinson [ProtheroRobinson:1974](@cite) with a large negative $λ$; see also
[HairerWanner:1996](@cite). This order reduction is a property of a method on a class of
problems, not of the order conditions above, and [`computed_order`](@ref) does not detect it.


## The error constant

For a tableau of classical order $p$, the leading term of the local error is
$h^{p+1} \sum_{|t| = p+1} e(t) F(t)(y_0)$, with $F(t)$ the elementary differential of the tree
$t$ and the coefficients
```math
e(t) = \frac{1}{σ(t)} \left( b^T ψ(t) - \frac{1}{γ(t)} \right) .
```
[`error_constant`](@ref) returns the 2-norm of the $e(t)$ over the trees with $p + 1$ nodes, with
$p$ from [`computed_order`](@ref). It is a property of the tableau alone; the error of a step also
depends on the elementary differentials of the problem. The explicit midpoint tableau has
classical order 2. Its residuals of the trees with three nodes are $-1/12$ for the tree
$(1, 2, 2)$, with $σ = 2$, and $-1/6$ for the tree $(1, 2, 3)$, with $σ = 1$, so its error
constant is $\sqrt{(1/24)^2 + (1/6)^2} = \sqrt{17}/24$:

```jldoctest oc
julia> computed_order(TableauExplicitMidpoint(QQ)).order
2

julia> sort([r.residual for r in order_conditions(TableauExplicitMidpoint(QQ), 3)])
4-element Vector{Rational{BigInt}}:
 -1//6
 -1//12
   0
   0

julia> error_constant(TableauExplicitMidpoint(QQ)) ≈ sqrt(big(17)) / 24
true
```

The result has the type `float(T)`, `BigFloat` for a rational tableau:

```@example oc
using RungeKutta
QQ = Rational{BigInt}
error_constant(TableauRK4(QQ))
```


## Partitioned tableaus

A [`PartitionedTableau`](@ref) applies the tableau `q`, with the coefficients $a$ and $b$, to the
equation $\dot{q} = v(q, p)$, and the tableau `p`, with $ā$ and $b̄$, to $\dot{p} = f(q, p)$. Its
order conditions are sums over bicoloured rooted trees [Hairer:1981](@cite): each node has the
colour `false`, of the `q` equation, or `true`, of the `p` equation. The stage vector of a
bicoloured tree takes, for each edge, the matrix of the colour of its child,
```math
ψ(t) = (A_{t_1} ψ(t_1)) \cdots (A_{t_m} ψ(t_m)) ,
```
and the condition of $t$ is $b_{\mathrm{root}}^T ψ(t) = 1/γ(t)$, with the weights of the colour of
the root and the density of the tree without its colours. There are 2, 4, 14 and 52 bicoloured
trees with 1, 2, 3 and 4 nodes, 72 in all.

The classical order of the pair is the largest $p$ such that every condition of a bicoloured tree
with at most $p$ nodes holds. [`computed_order`](@ref) of a `PartitionedTableau` returns it with
the fields `order`, `route` and `exact`, and the result of [`computed_order`](@ref) for each of
the two tableaus as the fields `q` and `p`, by three rules:

1. Where a condition fails, with $n ≤$ `pmax` the smallest number of nodes of a failing tree, the
   classical order is $n - 1$, and exact.
2. Where every condition up to `pmax` holds and the two tableaus have the same $a$ and $b$, the
   pair is one Runge-Kutta method, and the result is that of `q`.
3. Otherwise the classical order is `pmax`, exact where `q` or `p` is exact with that order, and a
   lower bound otherwise.

The trees of one colour are the trees of one tableau, so the classical order of the pair is at
most the classical order of each of its tableaus, and it can be lower than both. The Lobatto
IIIA–IIIB pair with three stages has classical order 4, as each of its tableaus. The pair of the
explicit midpoint tableau and Heun's tableau, each of classical order 2, has classical order 1:

```jldoctest oc
julia> r = computed_order(TableauLobattoIIIAIIIB(BigFloat, 3)); (r.order, r.q.order, r.p.order)
(4, 4, 4)

julia> mh = PartitionedTableau(:mh, TableauExplicitMidpoint(QQ), TableauHeun2(QQ));

julia> r = computed_order(mh); (r.order, r.q.order, r.p.order)
(1, 2, 2)

julia> diff([0; [length(order_conditions(mh, p)) for p in 1:4]])
4-element Vector{Int64}:
  2
  4
 14
 52

julia> length(order_conditions(mh, 4)) == 72
true
```
