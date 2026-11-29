```@meta
CurrentModule = RungeKutta
DocTestSetup = :(using RungeKutta)
```

# Stability

The linear stability of a Runge-Kutta tableau is its behaviour on the test equation
$\dot{y} = λ y$, and its nonlinear stability its behaviour on dissipative problems. This page
describes the stability function and the properties derived from it, as the functions of the
page [Diagnostics](diagnostics.md) compute them. The classical order and the stage order are on
the page [Order Conditions](order_conditions.md).

As there, the examples check properties of rational tableaus in `Rational{BigInt}`, the Lobatto
IIIA tableau with two stages among them, and of the other Gauß, Radau and Lobatto tableaus in
`BigFloat`:

```jldoctest stab
julia> QQ = Rational{BigInt}
Rational{BigInt}
```


## The stability function

One step of size $h$ of a tableau $(a_{ij}, b_i, c_i)$ on $\dot{y} = λ y$ multiplies the solution
by the stability function $R(z)$, with $z = h λ$:
```math
R(z) = 1 + z b^T (I - z A)^{-1} 𝟙 = \frac{P(z)}{Q(z)} , \qquad
P(z) = \det(I - z A + z 𝟙 b^T) , \qquad
Q(z) = \det(I - z A) .
```
$P$ and $Q$ are polynomials of degree at most $s$, and $Q = 1$ for an explicit tableau.
[`stability_function`](@ref) returns a [`StabilityFunction`](@ref) with the coefficients of $P$
and $Q$ in ascending powers of $z$, exact for a rational element type. For the classical
Runge-Kutta tableau, $R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24$:

```jldoctest stab
julia> R = stability_function(TableauRK4(QQ));

julia> R.P
5-element Vector{Rational{BigInt}}:
  1
  1
 1//2
 1//6
 1//24

julia> R.Q
5-element Vector{Rational{BigInt}}:
 1
 0
 0
 0
 0

julia> R(QQ(1))
65//24
```


## The linear order

The linear order is the order of $R(z)$ as an approximation of $\exp(z)$: the largest $q$ with
```math
b^T A^{k-1} 𝟙 = \frac{1}{k!} , \qquad k = 1, …, q ,
```
as [`linear_order`](@ref) computes it. These are the order conditions of the tall trees, the
trees in which each node has at most one child. On a linear problem $\dot{y} = L y$ with a
constant matrix $L$, the elementary differential of every other tree vanishes, so the linear
order is the order of convergence on such a problem. It is at least the classical order, and it
can exceed it.

Two families of the package show the difference. The stability function of the Lobatto IIIF
tableau with $s$ stages is the $(s, s)$-Padé approximation of $\exp(z)$
[Fangzong:2016](@cite), so its linear order is $2s$. Its weights are the Lobatto weights, which
satisfy $B(2s - 2)$ and not $B(2s - 1)$. So the condition of the tree with $2s - 1$ nodes all
joined to the root fails, and its classical order is $2s - 2$. The Radau IB tableau with $s$
stages has linear order $2s$; its weights satisfy $B(2s - 1)$ and not $B(2s)$, and its classical
order is $2s - 1$. In each row below, the numbers are $s$, the classical order and the linear
order, and for Lobatto IIIF the Padé type:

```jldoctest stab
julia> [(t = TableauLobattoIIIF(BigFloat, s); (s, computed_order(t).order, linear_order(t), pade_type(t))) for s in 2:4]
3-element Vector{Tuple{Int64, Int64, Int64, Tuple{Int64, Int64}}}:
 (2, 2, 4, (2, 2))
 (3, 4, 6, (3, 3))
 (4, 6, 8, (4, 4))

julia> [(s, computed_order(TableauRadauIB(BigFloat, s)).order, linear_order(TableauRadauIB(BigFloat, s))) for s in 2:3]
2-element Vector{Tuple{Int64, Int64, Int64}}:
 (2, 3, 4)
 (3, 5, 6)

julia> tab = TableauLobattoIIIF(BigFloat, 3);

julia> satisfies_simplifying_assumption_b(tab, 4), satisfies_simplifying_assumption_b(tab, 5)
(true, false)

julia> tab = TableauRadauIB(BigFloat, 3);

julia> satisfies_simplifying_assumption_b(tab, 5), satisfies_simplifying_assumption_b(tab, 6)
(true, false)
```

The linear order of the classical Runge-Kutta tableau equals its classical order, 4:

```jldoctest stab
julia> linear_order(TableauRK4(QQ)), computed_order(TableauRK4(QQ)).order
(4, 4)
```


## The Padé type

A rational function $P/Q$ with $\deg P = k$ and $\deg Q = j$ approximates $\exp(z)$ with an order
of at most $k + j$, in the sense of the linear order above, and the Padé approximation of type
$(k, j)$ is the one that reaches it. [`pade_type`](@ref) returns $(\deg P, \deg Q)$ where the
linear order of a tableau equals $\deg P + \deg Q$, and `nothing` otherwise. The Gauß tableau
with three stages has the Padé type $(3, 3)$, the Radau IIA tableau with three stages $(2, 3)$,
the classical Runge-Kutta tableau $(4, 0)$, and the implicit Euler tableau $(0, 1)$:

```jldoctest stab
julia> pade_type(TableauGauss(BigFloat, 3)), pade_type(TableauRadauIIA(BigFloat, 3))
((3, 3), (2, 3))

julia> pade_type(TableauRK4(QQ)), pade_type(TableauImplicitEuler(QQ))
((4, 0), (0, 1))
```


## A- and L-stability

A tableau is A-stable where $|R(z)| ≤ 1$ for every $z$ with $\mathrm{Re}\, z ≤ 0$
[Dahlquist:1963](@cite), so that the numerical solution of $\dot{y} = λ y$ does not grow for any
step size where the exact solution does not grow. [`isastable`](@ref) decides it from the
coefficients of $P$ and $Q$, with no sampling of $z$, by two conditions: $Q$ has no zero with
$\mathrm{Re}\, z ≤ 0$, and $E(y) = |Q(iy)|^2 - |P(iy)|^2 ≥ 0$ for every real $y$. Together they
are sufficient for A-stability, and equivalent to it where $P$ and $Q$ have no common zero.

A tableau is L-stable where it is A-stable and $R(∞) = 0$ [HairerWanner:1996](@cite), so that
$R(z) → 0$ as $z → -∞$. [`islstable`](@ref) decides it by [`isastable`](@ref) and the degrees
of $P$ and $Q$. For the Gauß, Radau IIA, Lobatto IIIC and Lobatto IIIA tableaus with three
stages, and for the classical Runge-Kutta tableau:

```jldoctest stab
julia> [(isastable(t), islstable(t)) for t in (TableauGauss(BigFloat, 3), TableauRadauIIA(BigFloat, 3), TableauLobattoIIIC(BigFloat, 3), TableauLobattoIIIA(BigFloat, 3))]
4-element Vector{Tuple{Bool, Bool}}:
 (1, 0)
 (1, 1)
 (1, 1)
 (1, 0)

julia> isastable(TableauRK4(QQ)), islstable(TableauRK4(QQ))
(false, false)
```

The Gauß and Lobatto IIIA tableaus are A-stable and not L-stable; the Radau IIA and Lobatto IIIC
tableaus are both; the classical Runge-Kutta tableau, an explicit one, is neither.


## The value at infinity

[`stability_at_infinity`](@ref) returns the limit $R(∞)$ of $R(z) = P(z)/Q(z)$ as $|z| → ∞$: the
quotient of the leading coefficients of $P$ and $Q$ where their degrees are equal, 0 where
$\deg P < \deg Q$, and infinity where $\deg P > \deg Q$. For a tableau with an invertible $A$,
$R(∞) = 1 - b^T A^{-1} 𝟙$ [HairerWanner:1996](@cite). The function computes $R(∞)$ from the
coefficients of $P$ and $Q$ and does not read the field `R∞` of the tableau. For the implicit
Euler, the implicit midpoint and the classical Runge-Kutta tableaus, $R(∞)$ is 0, $-1$ and
infinite:

```jldoctest stab
julia> stability_at_infinity(TableauImplicitEuler(QQ)), stability_at_infinity(TableauImplicitMidpoint(QQ)), stability_at_infinity(TableauRK4(QQ))
(0//1, -1//1, 1//0)

julia> tab = TableauImplicitMidpoint(QQ);

julia> 1 - tab.b' * (tab.a \ ones(QQ, 1))
-1//1
```

In `BigFloat`, the value carries the round-off of the coefficients. For the Gauß tableau with
three stages it is close to $-1$, and for the Radau IIA tableau with three stages 0:

```@example stab
using RungeKutta
stability_at_infinity(TableauGauss(BigFloat, 3)), stability_at_infinity(TableauRadauIIA(BigFloat, 3))
```


## The stability intervals

The real stability interval is the supremum of the $r ≥ 0$ with $|R(x)| ≤ 1$ for every
$x ∈ [-r, 0]$ ([`real_stability_interval`](@ref)), and the imaginary stability interval the
supremum of the $r ≥ 0$ with $|R(iy)| ≤ 1$ for every $y ∈ [-r, r]$
([`imaginary_stability_interval`](@ref)). Both are decided from the coefficients of $P$ and $Q$,
and each endpoint is located by bisection to the precision of `float(T)`. The explicit Euler
tableau, $R(z) = 1 + z$, has the real interval 2 and the imaginary interval 0. The classical
Runge-Kutta tableau has the imaginary interval $2\sqrt{2}$:

```jldoctest stab
julia> real_stability_interval(TableauExplicitEuler(QQ)) == 2
true

julia> imaginary_stability_interval(TableauExplicitEuler(QQ)) == 0
true

julia> imaginary_stability_interval(TableauRK4(QQ)) ≈ 2 * sqrt(big(2))
true
```

Its real interval is about 2.785:

```@example stab
QQ = Rational{BigInt}
real_stability_interval(TableauRK4(QQ))
```


## The stability region

The stability region is the set of $z$ in the complex plane with $|R(z)| ≤ 1$.
[`stability_region`](@ref) returns the values of $|R|$ on a grid, and
[`stabilityplot`](@ref) and [`stabilityplot!`](@ref) plot the region from these values, when
Makie is loaded:

```@example stab
reg = stability_region(TableauRK4(QQ); n = 101)
size(reg.absR)
```

The regions of the explicit Euler, the classical Runge-Kutta, the Gauß tableau with two stages,
the Radau IIA tableau with three stages, and the Lobatto IIIF and Lobatto IIIC tableaus with three
stages, on the default window $[-6, 2] × [-4, 4]$:

```@example stab
using CairoMakie
tableaus = ["explicit Euler" => TableauExplicitEuler(), "RK4" => TableauRK4(),
            "Gauß, s = 2" => TableauGauss(2), "Radau IIA, s = 3" => TableauRadauIIA(3),
            "Lobatto IIIF, s = 3" => TableauLobattoIIIF(3), "Lobatto IIIC, s = 3" => TableauLobattoIIIC(3)]
fig = Figure(size = (900, 600))
for (k, (title, tab)) in enumerate(tableaus)
    ax = Axis(fig[fldmod1(k, 3)...]; title = title,
              aspect = DataAspect(), xlabel = "Re z", ylabel = "Im z")
    stabilityplot!(ax, tab)
end
save("theory-stability-regions.png", fig)
nothing # hide
```

![The stability regions of six tableaus of the package](theory-stability-regions.png)


## Algebraic stability

A tableau is algebraically stable where its weights are nonnegative, $b_i ≥ 0$, and the matrix
```math
M = B A + A^T B - b b^T , \qquad B = \mathrm{diag}(b) ,
```
is positive semidefinite [BurrageButcher:1979](@cite), [Crouzeix:1979](@cite). For an algebraically stable
tableau, the distance between two numerical solutions does not grow from one step to the next on
a problem with $\langle f(y) - f(z), y - z \rangle ≤ 0$ for all $y$ and $z$. [`algebraic_stability_matrix`](@ref) returns $M$,
computed in the element type of the tableau with no tolerance, and
[`isalgebraicallystable`](@ref) decides the property. $M = 0$ for a symplectic tableau, such as
the implicit midpoint tableau. The Lobatto IIIA tableau with two stages, the trapezoidal rule, has
an indefinite $M$:

```jldoctest stab
julia> algebraic_stability_matrix(TableauLobattoIIIA(QQ, 2))
2×2 Matrix{Rational{BigInt}}:
 -1//4   0
   0    1//4

julia> iszero(algebraic_stability_matrix(TableauImplicitMidpoint(QQ)))
true

julia> [isalgebraicallystable(t) for t in (TableauGauss(BigFloat, 3), TableauRadauIIA(BigFloat, 3), TableauLobattoIIIC(BigFloat, 3), TableauLobattoIIIA(BigFloat, 3))]
4-element Vector{Bool}:
 1
 1
 1
 0

julia> isalgebraicallystable(TableauRK4(QQ))
false
```


## Partitioned tableaus

The stability of a [`PartitionedTableau`](@ref) is measured on the harmonic oscillator
instead of the test equation. On the harmonic oscillator
$\dot{q} = p$, $\dot{p} = -ω^2 q$, with the tableau `q` acting on $\dot{q}$ and the tableau `p`
on $\dot{p}$, one step of size $h$ multiplies $(ω q, p)$ by a $2 × 2$ amplification matrix
$M(ν)$, $ν = h ω$. [`imaginary_stability_interval`](@ref) of a `PartitionedTableau` returns the
supremum of the $r ≥ 0$ such that the spectral radius of $M(ν)$ is at most 1 for every
$ν ∈ [0, r]$. For a tableau paired with itself, it is the imaginary stability interval of that
tableau, up to round-off in a floating-point type. The interval
of the Gauß pair with three stages has no bound:

```jldoctest stab
julia> isinf(imaginary_stability_interval(PartitionedTableauGauss(BigFloat, 3)))
true

julia> rk4 = TableauRK4(QQ);

julia> imaginary_stability_interval(PartitionedTableau(:rk4, rk4, rk4)) ≈ imaginary_stability_interval(rk4)
true
```

The intervals of the Lobatto IIIA–IIIB pairs with two, three and four stages:

```@example stab
[imaginary_stability_interval(TableauLobattoIIIAIIIB(BigFloat, s)) for s in 2:4]
```
