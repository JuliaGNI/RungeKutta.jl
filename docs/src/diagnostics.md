```@meta
CurrentModule = RungeKutta
DocTestSetup = :(using RungeKutta)
```

# Diagnostics

The diagnostic functions compute properties of a tableau from its coefficients alone: the order
conditions and the classical order, the stability function and the stability properties derived
from it, and the symmetry and symplecticity of the tableau. None of them reads the stated order
`order(tab)`. The theory behind each group is on the pages [Order Conditions](order_conditions.md)
and [Stability](stability.md), with examples on the tableaus of the package.

The functions are generic in the element type of the tableau. In `Rational{BigInt}` the residuals
are exact and the predicates decide exactly; in a floating-point type the predicates take a
tolerance, with the default `16 * eps(T)`. The functions that read the stability function, from
[`stability_at_infinity`](@ref) to the two stability intervals of a `Tableau`, compute it exactly
from the stored coefficients, and take the relative change of each coefficient as their
tolerance, with the default `2 * eps(T)`. One example, the Gauß tableau with three stages in
`BigFloat`:

```jldoctest
julia> tab = TableauGauss(BigFloat, 3);

julia> (classical = computed_order(tab).order, linear = linear_order(tab), stage = stage_order(tab),
        A = isastable(tab), L = islstable(tab), algebraic = isalgebraicallystable(tab))
(classical = 6, linear = 6, stage = 3, A = true, L = false, algebraic = true)
```


## Order

The theory of these functions is on the page [Order Conditions](order_conditions.md).

* [`order_conditions`](@ref): the residual $b^T ψ(t) - 1/γ(t)$ of each rooted tree $t$ up to a
  given number of nodes, with no tolerance.
* [`computed_order`](@ref): the classical order from the rooted trees, and above `pmax` from the
  simplifying assumptions, with the route it took and whether it is exact or a lower bound; for a
  `PartitionedTableau` also the classical order of each of its two tableaus.
* [`stage_order`](@ref): the stage order, the largest $q ≤ s$ with $C(1), …, C(q)$.
* [`error_constant`](@ref): the 2-norm of the coefficients of the leading term of the local error.
* [`isconsistent`](@ref): whether the stored nodes are $c = A 𝟙$.
* [`solve_simplifying_assumption_b`](@ref), [`solve_simplifying_assumption_c`](@ref) and
  [`solve_simplifying_assumption_d`](@ref): the weights $b$ from the nodes by the simplifying
  assumption $B(s)$, and the coefficients $a$ by $C(s)$ or by $D(s)$.
* `check_order_conditions_b`, `check_order_conditions_c` and `check_order_conditions_d`: the test
  of the condition with index $k$ of $B$, $C$ or $D$, one `Bool` for $B$ and one `Bool` per stage
  for $C$ and $D$.
* `satisfies_simplifying_assumption_b`, `satisfies_simplifying_assumption_c` and
  `satisfies_simplifying_assumption_d`: whether $B(σ)$, $C(η)$ or $D(ζ)$ holds.

```jldoctest
julia> computed_order(TableauRK4(Rational{BigInt}))
(order = 4, route = :trees, exact = true)
```


## Stability

The theory of these functions is on the page [Stability](stability.md).

* [`StabilityFunction`](@ref): the coefficients of $R(z) = P(z)/Q(z)$, callable as `R(z)`.
* [`stability_function`](@ref): the `StabilityFunction` of a tableau.
* [`stability_at_infinity`](@ref): the limit $R(∞)$ of the stability function.
* [`linear_order`](@ref): the linear order, the order of $R(z)$ as an approximation of
  $\exp(z)$.
* [`pade_type`](@ref): the type $(\deg P, \deg Q)$ where $R$ is a Padé approximation of
  $\exp(z)$, and `nothing` otherwise.
* [`isastable`](@ref) and [`islstable`](@ref): A- and L-stability, decided from the coefficients
  of $P$ and $Q$.
* [`real_stability_interval`](@ref) and [`imaginary_stability_interval`](@ref): the stability
  intervals on the negative real axis and on the imaginary axis; the second also the interval of
  a `PartitionedTableau` on the harmonic oscillator.
* [`algebraic_stability_matrix`](@ref) and [`isalgebraicallystable`](@ref): the matrix
  $M = BA + A^T B - b b^T$ and algebraic stability.
* [`stability_region`](@ref): the values of $|R(z)|$ on a grid of the complex plane.

```jldoctest
julia> stability_function(TableauImplicitEuler(Rational{BigInt}))
StabilityFunction{Rational{BigInt}}(Rational{BigInt}[1, 0], Rational{BigInt}[1, -1])
```


## Plots

* [`stabilityplot`](@ref) and [`stabilityplot!`](@ref): the stability region of a tableau, from
  the data of `stability_region`. They have methods when Makie is loaded, for example through
  CairoMakie.

```@example diagnostics
using RungeKutta, CairoMakie
fig = stabilityplot(TableauRadauIIA(3); axis = (; aspect = DataAspect(), xlabel = "Re z", ylabel = "Im z"))
save("theory-diagnostics-radauiia3.png", fig)
nothing # hide
```

![The stability region of the Radau IIA tableau with three stages](theory-diagnostics-radauiia3.png)


## Symmetry and symplecticity

* `issymmetric` and `check_symmetry`: whether a tableau is symmetric, and the test of each
  symmetry condition $a_{s+1-i,s+1-j} + a_{ij} = b_j$ as a matrix of `Bool`s.
* `issymplectic` and `check_symplecticity`: whether a tableau is symplectic, and the test of each
  symplecticity condition $b_i a_{ij} + b_j a_{ji} = b_i b_j$ as a matrix of `Bool`s.
* `symplecticity_error`: the residuals $b_i a_{ij} + b_j a_{ji} - b_i b_j$ of the symplecticity
  conditions.
* `symplectic_conjugate_coefficients`: the coefficients of the symplectic conjugate of a tableau.

```jldoctest
julia> tab = TableauImplicitMidpoint(Rational{BigInt});

julia> issymmetric(tab), issymplectic(tab)
(true, true)
```
