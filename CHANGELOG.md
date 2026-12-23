# Changelog

All notable changes to RungeKutta.jl are documented here. Versions follow
[semantic versioning](https://semver.org) as it applies to Julia's `0.x` series, where a
change to the minor version may break compatibility.

## [Unreleased]

### Changed

- **Test allocation checks take the minimum of five warm readings through `min_allocated`.**
  `test/helpers/allocations.jl` defines `min_allocated([n = 5,] f, args...; kw...)`, and
  `test/stability.jl` routes both allocation assertions through it alongside unit tests for the
  helper. Tests only: no source file changes.
- `test/quality/explicit_imports.jl` checks the `RungeKuttaMakieExt` extension in addition to
  `RungeKutta`, with owner-annotated ignore lists for `ComputePipeline.add_input!` (reached
  through `Makie`) and `Makie.update_boundingbox!`, and narrows the `@big` ignore on `RungeKutta`
  to `no_stale_explicit_imports`.

## v0.7.4

This release changes no source file. It adds testsets named after Lean claims, so that a
formalisation that reads released versions finds them.

### Added

- The simplifying assumptions of the Gauss tableaus are the testsets
  `claim:spark:glrk1-simplifying-assumptions` (B(2), C(1) and D(1) for one stage, exactly) and
  `claim:spark:glrk2-simplifying-assumptions` (B(4), C(2) and D(2) for two stages, in
  `BigFloat`), each with the next index failing and with the explicit RK4 of the 1/6 rule,
  `TableauRK416`, as the tableau for which the statement fails.
- The value of the stability function at infinity is the testsets
  `claim:spark:glrk1-stability-at-infinity` and `claim:pvi:glrk1-stability-at-infinity` (−1 for
  one Gauss stage, exactly), `claim:spark:srk3-stability-at-infinity` (−1 for the three-stage
  symmetric method `TableauSRK3`) and `claim:pvi:glrk2-stability-at-infinity` (1 for two Gauss
  stages), each with RK4, whose `R(∞)` is infinite, as the failing case.
- `claim:pvi:midpoint-stage-stability` checks that a tableau with a row of `a` equal to `b / 2`
  has `R(∞) = −1`, on Gauss 1 and SRK3, and that Gauss 2 has no such row and `R(∞) = 1`.
- `claim:pvi:stability-function` checks that `stability_function` equals
  `1 + z bᵀ(I − zA)⁻¹𝟙`: exactly for one Gauss stage, with `P = [1, 1/2]`, `Q = [1, −1/2]`,
  `R(1) = 3` and the pole at `z = 2`, and within 16 machine epsilons for two Gauss stages, also
  at a complex `z`.

## v0.7.3

This release changes no source file. It carries a renamed testset, so that a formalisation that
reads released versions finds it.

### Added

- The exact test of the symplecticity condition of partitioned Runge–Kutta methods, on the
  two-stage Lobatto IIIA–IIIB pair, is the testset `claim:spark:vprk-symplecticity-condition`.
  A testset named `claim:<id>` checks the statement that the Lean claim `<id>` formalises, so a
  formalisation can find the tests of its claims in a released version of the package. The
  tests do not change.

## v0.7.2

### Fixed

- `SymplecticTableau`, `SymplecticConjugateTableau` and `SymplecticPartitionedTableau` infer a
  concrete tableau type, such as `Tableau{Float64, 3, Missing, 9}` and
  `PartitionedTableau{Float64, 3, Missing, Int64, Missing, 9}` for `TableauGauss(3)`, where they
  inferred `Tableau{Float64, _A, Missing} where _A`. The stage count sets the type parameters of
  `Tableau`, and constant propagation did not carry it into the constructor, which is too large
  to inline; the constructor now asks for aggressive constant propagation. `PartitionedTableau`
  takes the stage count from the static size of `q.a`, not from the field `q.s`, so
  `PartitionedTableau(q)` and `PartitionedTableau(q, p)` infer a concrete type too. The
  coefficients do not change.
- `imaginary_stability_interval` of a `PartitionedTableau` and `isalgebraicallystable` throw an
  `ArgumentError` for an `rtol` that is negative, `NaN` or infinite, as the seven decisions of a
  `Tableau` do. Before, an infinite or `NaN` `rtol` gave `ArgumentError: invalid rational` in the
  interval of a pair and a negative one returned an interval, and `isalgebraicallystable`
  returned a `Bool` for any `rtol`.
  `computed_order` still takes any `rtol` (K31).
- The docstring of `SymplecticPartitionedTableau` reads "its symplectic adjoint".

## v0.7.1

### Fixed

- `stability_at_infinity` returned a wrong R(∞) in 0.7.0 for `TableauGauss` in `Float16` with
  3, 5 and 8 stages (`1.001`, `1.0` and `-0.999`, for −1, −1 and +1) and in `Float32` with 6 and
  7 stages (`-1.0000007` for +1 and `1.0000001` for −1), for `TableauLobattoIIIA` in `Float16`
  with 4 and 6 stages and in `Float32` with 7 and 8 stages, and for `TableauRadauIIA(Float32, 8)`
  (`0.24999988` for 0). It set a coefficient of `P` or `Q` to zero when its magnitude was at most
  `rtol · m`, with `m` the largest magnitude of a coefficient; the leading coefficients of these
  stability functions are smaller, so both dropped and R(∞) was the quotient of the next pair.
  The same tolerance gave `linear_order(TableauRadauIIA(Float16, 2))` as 4, where the linear
  order is 3, and `imaginary_stability_interval` of `TableauLobattoIII(Float16, 5)` and
  `TableauLobattoIIIC̄(Float16, 5)` as `Inf`, where it is 0.
- `stability_at_infinity`, `linear_order`, `pade_type`, `isastable`, `islstable`,
  `real_stability_interval` and `imaginary_stability_interval` of a `Tableau` compute `P`, `Q`
  and the residuals of the linear order exactly, in `Rational{BigInt}`, from the stored entries
  of `a` and `b`. A coefficient `c_k`, `k ≥ 1`, of `P` or `Q` counts as zero only within its own
  bound `((1 + rtol)^k - 1) Σ per(|M_S|)`, summed over the `k × k` principal submatrices of the
  entrywise magnitude of `M = A - 𝟙bᵀ` or `M = A`: the largest change of `c_k` when each entry of
  `M` changes by at most `rtol` times its magnitude. A residual of the linear order counts as zero
  within `rtol · k · |b|ᵀ |A|^(k-1) 𝟙`. The default `rtol` of these seven functions is `eps(T)`,
  where it was `16 * eps(T)`, and stays `0` for a rational `T`; an `rtol` that is negative, `NaN`
  or infinite throws an `ArgumentError`. `isalgebraicallystable`, `imaginary_stability_interval`
  of a `PartitionedTableau` and the order diagnostics keep `16 * eps(T)`. In `Float16` and
  `Float32`, R(∞) of Gauss, Lobatto IIIA, Radau IIA, Lobatto IIIC and Lobatto III up to 8 stages
  is right. No test result of a tabulated tableau in `Float64`, `BigFloat` or a rational type
  changes; values can move at round-off level, such as R(∞) in `Float64` by a few ulp and the
  real stability interval of `TableauRK5(Float64)` to the exact value. `rtol` bounds a relative
  change of each stored entry, so no `rtol` below `√2 - 1` covers an absolute shift of a zero
  entry of `A - 𝟙bᵀ`: for `TableauRadauIIA(BigFloat, 2)` with `a[2, :] .+= [δ, -δ]`,
  `δ = 1e-70`, at `rtol = 1e-60`, 0.7.0 gave R(∞) = 0 and L-stability, and the route gives
  R(∞) ≈ `4.0e-70` and no L-stability (K46). R(∞) of an integer tableau is a `Float64` in
  every case; 0.7.0 returned a zero as an `Int`. A call is slower: R(∞) of
  `TableauLobattoIIIC(Float64, 6)` takes 1.5 ms, where 0.7.0 takes 1.4 µs (warm, Julia 1.13.4).
  For `rtol > 0`, the time grows exponentially with the number of stages: R(∞) of
  `TableauGauss(Float64, s)` takes 31 ms with 10 stages and 6.7 s, with 6.4 GiB allocated, with
  16 (K48). At `rtol = 0`, the default of a rational `T`, it does not.
- `TableauLobattoIIIĀ`, `TableauLobattoIIIB̄`, `TableauLobattoIIIC̄` and `TableauLobattoIIIĒ`
  store an exact zero where their true coefficient is zero. In 0.7.0, IIIĀ held nonzero values in
  its last column and IIIB̄ in its first row for 3 or more stages, in `Float64`, `BigFloat` and
  `Rational{BigInt}`, of magnitude up to about `6e-155` with 3 stages, `3e-150` with 10 and
  `3e-146` with 16, and so did IIIC̄ in its last column and, for an odd number of stages from 5
  on, in `a[s, 1]`, and IIIĒ in `a[1, s]`. The coefficient functions of
  Lobatto IIIA, IIIB and IIIC solved their rows to working precision only; they now store the
  last row `b` of IIIA and IIIC, the first column `b₁` of IIIB and the entry
  `a[1, s] = (-1)^(s+1) b_s` of IIIC from the weights, and the symplectic conjugates of these
  tableaus get the exact zeros. With the exact route, the stored values made R(∞) of IIIĀ and
  IIIB̄ with 3 to 6 stages 0, and the Padé type of IIIC̄ `nothing`.
- In `Float16` and `Float32`, `linear_order` and `pade_type` can differ from the `Float64`
  tableau of the same constructor (K44). In `Float16` with 8 stages, `isastable` of Lobatto III
  and the degrees of `P` and `Q` of Lobatto III and IIIC differ from the `Float64` tableau
  (K45).

## v0.7.0

### Breaking

- **The field `R∞` has one meaning.** For a `Tableau` it is `R(∞)` of the stability function,
  `Inf` where `R` is unbounded, as `stability_at_infinity` computes it; for a
  `PartitionedTableau` it is the scalar `r` with `M(∞) = r I`, where `M(ν)` is the amplification
  matrix of the pair on the harmonic oscillator, `Inf` where `M(ν)` is unbounded. `missing` means
  that no value is stored. No constructor computes the value; each tabulated one is a closed form
  in the number of stages `s`. Code that reads `R∞` as a parameter of a method, such as the
  projections of GeometricIntegrators.jl, gets the new values. The stored values that change:
  - `TableauLobattoIII` and `TableauLobattoIIIC̄`: `Inf`, where they stored `(-1)^(s+1)`;
  - `TableauLobattoIIIC`: `0`, where it stored `(-1)^(s+1)`;
  - `TableauRadauIB` and `TableauRadauIIB`: `(-1)^s`, where they stored `0`;
  - the pairs `TableauLobattoIIIAIIIB`, `TableauLobattoIIIBIIIA`, `TableauLobattoIIIAIIIĀ`,
    `TableauLobattoIIIBIIIB̄`, `TableauLobattoIIICIIIC̄` and `TableauLobattoIIIC̄IIIC`: `Inf`, where
    they stored `(-1)^(s+1)`;
  - the explicit tableaus of `TableauList` other than `TableauExplicitEuler`, which already
    stored `Inf`: `Inf`, where they stored `missing`;
  - `TableauCrankNicolson`, `TableauCrouzeix`, `TableauKraaijevangerSpijker` and
    `TableauQinZhang`: `-1`, `1 - √3` in the element type of the tableau (a `BigFloat` where the
    element type is not `Real`), `1//2` and `1`, where they stored `missing`.
- **Two constructor rules for `R∞` change.** `PartitionedTableau{T}(name, o, q, p)` without the
  keyword `R∞` stores `missing`; it stored the common value where `q.R∞ == p.R∞`, a value that
  `M(∞)` of the pair need not have. `PartitionedTableau(name, q)` and `PartitionedTableau(q)` still
  store `q.R∞`. `SymplecticTableau`, `SymplecticConjugateTableau` and
  `SymplecticPartitionedTableau` store `missing` without the keyword `R∞`, where they copied
  `tab.R∞`. A test now builds a pair of two tableaus with different `R∞`, `TableauGauss(1)` and
  `TableauImplicitEuler()`, and checks that it stores `missing`. This removes K3.

### Added

- The stability function and the linear and nonlinear stability of a tableau, in the new file
  `src/stability.jl`. `stability_function(tab)` returns a `StabilityFunction`, the coefficients of
  `R(z) = P(z)/Q(z)` in the element type of the tableau, exact for `Rational{BigInt}` and SymPy,
  and callable as `R(z)`.
  From it, `stability_at_infinity`, `linear_order` and `pade_type` give `R(∞)`, the linear order
  (the order of `R` as an approximation of `exp`, which can differ from the classical order) and
  the Padé type; `isastable` and `islstable` decide A- and L-stability from the coefficients,
  without sampling; `real_stability_interval` and `imaginary_stability_interval` give the
  stability intervals on the two axes, and the second also the interval of a `PartitionedTableau`
  on the harmonic oscillator; `algebraic_stability_matrix` and `isalgebraicallystable` give
  algebraic stability; and `stability_region` returns the values of `|R|` on a grid, for a plot.
  Each predicate takes a keyword `rtol`, whose default is zero for a rational element type, so
  that the decisions are exact there. `stability_at_infinity` computes `R(∞)` and does not read the
  tableau's stored `R∞`. The stability intervals throw an error where the bisection does not
  locate an endpoint to the precision of `float(T)`, rather than return an inexact endpoint.
- The order conditions and the classical order of a tableau, from the rooted trees of Butcher's
  theory, in the new file `src/rooted_trees.jl` and in `src/order_conditions.jl`.
  `order_conditions(tab, p)` returns the residual `bᵀψ(t) - 1/γ(t)` of each tree of order 1 to
  `p`, with no tolerance, in the element type of the tableau (`Rational{BigInt}` for an integer or
  rational one), exact for `Rational{BigInt}` and SymPy. `computed_order(tab; pmax = 10)` tests
  these conditions up to order `pmax`, and above it takes the order that the simplifying
  assumptions B, C and D give; its result names the route and whether the order is exact or
  a lower bound. `stage_order(tab)` gives the largest
  `q ≤ s` with C(1) to C(q), `error_constant(tab)` the 2-norm of the coefficients of the leading
  term of the local error, and `isconsistent(tab)` tells whether the stored nodes are `c = A𝟙`.
  The trees use `A𝟙`, not the stored `c`. Where the two differ, the computed order is the order on
  an autonomous problem `y' = f(y)` only: on `y' = f(t, y)` the method evaluates `f` at the stored
  nodes, and its order can be lower. The test suite compares the trees, their densities and
  symmetries and the elementary weights with RootedTrees.jl, a test dependency only.
- The order conditions and the classical order of a `PartitionedTableau`, from bicoloured rooted
  trees: `order_conditions(tab, p)` returns the residual of each bicoloured tree of order 1 to
  `p`, and `computed_order(tab; pmax = 10)` returns the order of the pair, with its route and
  whether it is exact, beside the computed order of each of its two tableaus as the fields `q`
  and `p`. A node of the `q` equation takes the coefficients `a` and `b` of `tab.q`, a node of the
  `p` equation those of `tab.p`. As for a single tableau, the trees use the row sums of the
  coefficients, not the stored nodes, so the order is the order on an autonomous partitioned
  problem. The order of a pair can be lower than the orders of both of its tableaus. The test
  suite compares the trees and the elementary weights with RootedTrees.jl.
- `stabilityplot(tab)` and `stabilityplot!(ax, tab)` plot the stability region of a tableau: the
  set where `|R(z)| ≤ 1` filled, its boundary, and the real and imaginary axes. They are a Makie
  recipe in the package extension `RungeKuttaMakieExt`, which loads with Makie, for example through
  a backend such as CairoMakie; Makie is a weak dependency. The data come from `stability_region`,
  with the same keywords `xlims`, `ylims` and `n` and the same defaults. The axis limits follow the
  window, also when it excludes 0.
- The documentation page *Diagnostics* is an overview of every diagnostic function, grouped by
  order, stability, plots, and symmetry and symplecticity. Two new pages give the theory:
  *Order Conditions* (rooted trees, the order conditions, the simplifying assumptions and
  Butcher's theorem, the stage order, the error constant and partitioned tableaus) and
  *Stability* (the stability function, the linear order, the Padé type, A-, L- and algebraic
  stability, `R(∞)`, the stability intervals and regions, and partitioned tableaus). Both have
  executed examples on tableaus of the package, and *Stability* shows the stability regions of
  six tableaus, drawn with `stabilityplot!`.
- The documentation has one generated page per family of tableaus: explicit, diagonally implicit
  and other implicit methods of `TableauList`, Gauss, Radau I, Radau II, Lobatto III and the
  partitioned tableaus. Each page has one table with a row of properties for each method, computed
  by the diagnostics of the package (the stated order `order(tab)`, the classical, linear and stage
  orders, the simplifying assumptions B, C and D, `A𝟙 = c`, `R(∞)` from the stability function,
  A-, L- and algebraic stability, symmetry, symplecticity, stiff accuracy and the error constant),
  and a section for each method with its tableau, with exact SymPy coefficients where SymPy gives
  them, and the plot of its stability region; a pair shows its order and the orders of its two
  tableaus, its interval on the harmonic oscillator, symmetry and symplecticity. Each property is
  decided in exact arithmetic, `Rational{BigInt}`, where the coefficients are rational with
  denominators below 2^64, and otherwise in `BigFloat` at 256 bits with the default tolerances
  of each function, `16eps(BigFloat)`; in exact arithmetic, the error constant is the `BigFloat`
  norm of exact residuals and the oscillator interval is a `BigFloat` endpoint; the last column
  names the arithmetic. The page of the partitioned tableaus and `methods.md` point to the column
  `A𝟙 = c` of the single-tableau family pages.
  The pages cover every exported constructor, Gauss with 1 to 4 stages and the other families with
  2 to 4, and now also Lobatto III and Lobatto IIIĀ, IIIB̄, IIID̄, IIIĒ, IIIF̄ and IIIḠ.
  `docs/families.jl` writes them, and `methods.md`, from the same records when `docs/make.jl`
  runs; the build stops when an exported constructor is on no page, and `docs/test/families.jl`
  tests the generator.
- The test group `doctests`, `test/quality/doctests.jl`, which runs the doctests of the manual as
  the `Doctests` job of CI does: `julia --project=test test/runtests.jl doctests`. `Documenter` is
  a test dependency for it.
- The test group `registry`, which CI runs as a job of its own:
  `julia --project=test test/runtests.jl registry`. It covers every tabulated tableau, each
  function of `TableauList` once, Gauss with 1 to 6 stages and the other Radau and Lobatto
  families with 2 to 6, and the 61 pairs of the exported partitioned constructors, in `Float64`,
  in `BigFloat` and, where the coefficients are rational, in `Rational{BigInt}`. It tests the
  stated order against `computed_order`, `isconsistent` against the seven tableaus whose nodes are
  not `c = A𝟙`, `R(∞)` of the stability function and the linear order against closed forms (the
  linear order of a function of `TableauList` against its stated order), the
  residuals of `order_conditions` against RootedTrees.jl, the observed order of each single
  tableau on a nonlinear non-autonomous system in `BigFloat`, and the coefficients against the
  reference file `test/tableaus/coefficients.toml`. The group replaces the testset of
  `test/tableaus/tableaus.jl` that checked the order conditions up to order four of the explicit
  tableaus.
- `scripts/checksum_tableaus.jl` prints the coefficients of every single tableau of the registry,
  `TableauSSPRK2` and the Gauss, Radau and Lobatto families included, and with a path argument
  writes the reference file of the coefficient test.

### Fixed

- The family pages of the documentation show the Radau IB and Radau IIB tableaus as their
  constructors build them, `(a + ā)/2`; the hand-written pages showed the symplectic conjugate `ā`
  alone, which differs by 0.125 in an entry of Radau IB(2).
- The rows of `methods.md`, generated from the constructors: Kraaijevanger–Spijker has the stated
  order 1, not 2, the implicit midpoint rule has 1 stage, not 2, `TableauSSPRK2` is listed, and
  aliases such as `TableauRK41` and `TableauRK4` share the row of the function they name.
- `issymmetric(tab::PartitionedTableau; atol, rtol)` passes its keywords on to both tableaus; it
  ignored them before, so that the `BigFloat` Lobatto IIIF–IIIF̄ pair with four stages was not
  symmetric at `atol = rtol = 1e-60`.
- `TableauGauss` and every constructor of the Radau and Lobatto families (Radau IA, IB, IIA, IIB;
  Lobatto III, IIIA, IIIĀ, IIIB, IIIB̄, IIIC, IIIC̄, IIID, IIID̄, IIIE, IIIĒ, IIIF, IIIF̄, IIIG,
  IIIḠ) compute their coefficients, nodes and weights at the working precision `2p`, twice the
  caller's `BigFloat` precision `p`, and round each entry once to `p`. Computed at `p`, the
  `BigFloat` entries lost up to tens of thousands of `eps(BigFloat)` at six stages, so that
  `computed_order`, `stage_order`, `linear_order`, `isconsistent` and `issymmetric` missed the
  orders and properties of many of these tableaus with five or six stages, and of some with four;
  the computed order of Lobatto IIIF(6) was 1. Each `BigFloat` entry now has the caller's
  precision. At 256 bits and up to six stages, each entry is within `eps(BigFloat)` of the same
  constructor run at 1024 bits, each of these `BigFloat` tableaus gives its stated classical
  order and the predicates of its `Float64` tableau, and the partitioned Gauss and Lobatto
  tableaus built from them give their stated classical order. The `Float64` and `Float32` entries
  do not change, except for round-off below `1e-60` in entries that are zero in exact arithmetic.
  This removes K16, K26, K36, K38 and K40, and the registry test runs the 43 `BigFloat` cases of
  these entries, which it marked broken, as tests.
- `SymplecticConjugateTableau(tab)` stores the order of `tab`, `tab.o`, as its order `o`; it stored
  the number of stages `tab.s`. `SymplecticPartitionedTableau(tab)` builds the pair
  `PartitionedTableau(name, tab, SymplecticConjugateTableau(tab))`, whose order is the smaller of
  the two, so its `o` is now `tab.o` too, where it was `tab.s`. The stored values that change, in
  the number of stages `s`: Gauss `2s`, Lobatto IIIA, IIIB and IIIC `2s - 2` and Radau IA and IIA
  `2s - 1`, each where it stored `s`. For example,
  `SymplecticConjugateTableau(TableauLobattoIIIA(3)).o` is 4, the order of `TableauLobattoIIIB(3)`,
  where it was 3. Code that reads `o` of such a tableau gets the order and no longer the number
  of stages. A new testset checks `o` of the conjugate and of the partitioned tableau against
  `tab.o` and `computed_order` for Gauss, Lobatto IIIA, Lobatto IIIC and Radau IA with 2 to 4
  stages. This removes K43, the stored order of `SymplecticConjugateTableau`.

### Changed

- The tests of the Lobatto tableaus are in two files, `test/tableaus/lobatto.jl` and
  `test/tableaus/lobatto_bigfloat.jl`, both in the `core` group, and each runs in less than 60 s
  cold (44 s and 25 s on Julia 1.13.4 at a load average of 4.6 to 6.5, where the single file took
  109 s). Both files open with the `failfast` check of the caller's `BigFloat` precision, from
  the new helper `test/helpers/lobatto_precision.jl`, so the suite runs this check twice. The
  description of `symtype()` in `test/helpers/symtype.jl` is a comment and no longer a docstring,
  because the docstring after `import SymPyPythonCall` was slow to load: every test file that
  includes the helper loads faster, and `test/tableaus/gauss.jl` runs in 47 s cold in place of
  89 s, at a load average of 9.5 to 11.8. This removes K43, the run time of
  `test/tableaus/lobatto.jl` above the 60 s limit of a `core` file.
- The "Diagnostics" section of the README lists the order, stability, plot, symmetry and
  symplecticity functions and links to the documentation, in place of the five functions it listed;
  the docstring of `imaginary_stability_interval` for a `PartitionedTableau` says that `M(ν)` acts
  on the variables `(ωq, p)`, where it depends on `ν = hω` alone.
- The coefficient functions of the Gauss, Radau and Lobatto tableaus (`gauss_coefficients`,
  `radau_1_coefficients`, `radau_2_coefficients`, `lobatto_nullvector` and
  `lobatto_a_coefficients` to `lobatto_g_coefficients`, with `lobatto_c̄_coefficients`) and
  `solve_simplifying_assumption_c` and `solve_simplifying_assumption_d` have a concrete inferred
  result type, `Matrix{T}` or `Vector{T}`, for `Float64`, `Float32`, `BigFloat` and
  `Rational{BigInt}`. Their values do not change. The splat `vcat([…]...)` over the rows inferred
  `Vector{Any}` beside the matrix, and JET reported a `MethodError` of
  `symplectic_conjugate_coefficients` on that branch in the constructors of Lobatto IIIĀ and
  IIIB̄ and Radau IB and IIB. With no stage, `gauss_coefficients(T, 0)`, also for SymPy's `Sym`,
  returns a `0×0` `Matrix{T}`, and the two solvers on an empty vector of element type `T` return a
  `0×0` `Matrix` of the element type of their result for that `T` (`Matrix{Float64}` for `Int`),
  or a `0×0` `Matrix{T}` for an abstract `T` such as `Any` or `Real`; each returned an empty
  `Vector{Any}`. On a non-empty vector of an abstract element type, such as `Vector{Any}` or
  `Vector{Integer}`, the two solvers return the result of the earlier version: `vcat` or `hcat`
  promotes the entries of the solves to a common type. `gauss_coefficients`,
  `lobatto_c_coefficients`, `lobatto_c̄_coefficients` and `lobatto_nullvector` with
  `T = AbstractFloat`, and `lobatto_nullvector` with `T = Real`, now give a result of element type
  `T`, where the earlier version gave `BigFloat`.

## v0.6.8

### Fixed

- `order` of `TableauLobattoIIIF(s)`, `TableauLobattoIIIF̄(s)`, `TableauLobattoIIIG(s)` and
  `TableauLobattoIIIḠ(s)` returns `2s - 2`, their classical order, where it returned `2s`. The
  `s` Lobatto weights satisfy the simplifying assumption B(2s - 2) and not B(2s - 1), so no
  tableau with these weights reaches order `2s`. The pairs `TableauLobattoIIIFIIIF̄(s)`,
  `TableauLobattoIIIF̄IIIF(s)` and `TableauLobattoIIIGIIIḠ(s)` take the smaller order of their
  tableaus, so their `order` changes from `2s` to `2s - 2` as well. The stability function of
  Lobatto IIIF and IIIF̄ is the (s, s)-Padé approximation of `exp(z)`, so their linear order is
  `2s`, which their docstrings state beside the classical order. The stored `R∞` of every
  tableau is unchanged.
- `check_order_conditions_b` compares with `one(T) / k` in the element type `T` of the tableau,
  where it compared with the `Float64` value `1/k`. `satisfies_simplifying_assumption_b` therefore
  holds for the Gauß, Radau IIA and Lobatto IIIA tableaus with 3, 4 and 5 stages in `BigFloat`,
  where it returned `false`.
- The default `atol` and `rtol` of `check_order_conditions_b`, `check_order_conditions_c` and
  `check_order_conditions_d`, and so of the three `satisfies_simplifying_assumption_*`, are
  exactly zero for an integer or rational element type, and these checks form the right-hand
  side `x / k` as the exact rational `x // k` in `BigInt` for such a type, so they compare
  exactly where the sums of the left-hand side do not overflow the element type. They
  raised a `MethodError` for `Rational{BigInt}`, because `eps` has no method for it. Other element
  types keep the default `16eps(T)` and the division in the element type.
- The default `atol` and `rtol` of `check_symplecticity` (for a `Tableau` and a
  `PartitionedTableau`) and of `check_symmetry` are exactly zero for an integer or rational
  element type, so `issymplectic` and `issymmetric` decide exactly for such a tableau where its
  sums do not overflow the element type, as checked `Rational{Int64}` arithmetic can near the
  Int64 limit. In 0.6.7
  all four raised a `MethodError` for `Rational{BigInt}`, because `eps` has no method for it. For
  `Rational{BigInt}`, `issymplectic` and `issymmetric` are now true for the implicit midpoint rule
  and false for `TableauRK4`. `check_symmetry` and `issymmetric` of a `PartitionedTableau` forward
  to the `Tableau` method and are fixed with it. Other element types keep the default `16eps(T)`.
- The methods page lists `TableauRK4`, an alias of `TableauRK416`, with 4 stages and order 4, where
  it listed 6 stages and order 5, and Lobatto IIIF and IIIG with order `2s-2`. The reference of
  Lobatto IIIF names its journal, the IAENG International Journal of Applied Mathematics,
  volume 46, issue 1, and no longer gives page numbers, which the paper does not print.
- The page on Runge-Kutta methods states the quadrature conditions of the weights as B(2s) for
  the Gauß methods, B(2s-1) for the Radau methods and B(2s-2) for the Lobatto methods, where it
  stated B(s), B(s-1) and B(s-2).

## v0.6.7

### Changed

- The documentation no longer uses Weave. The pages of the Gauß, Radau I, Radau II and Lobatto III
  tableaus are Markdown sources with Documenter `@eval` blocks, which print the same symbolic
  tableaus. This fixes the `Documentation` job, which failed while it loaded SymPyPythonCall
  (known issue K6): Weave 0.10.12 holds JSON at 0.21, so the docs environment could not install
  CondaPkg 0.2.38 and PythonCall 0.9.37, and PythonCall 0.9.36 finds no shared library in
  conda-forge's Python 3.15. No change to the package itself.

### Fixed

- `TableauRK42` has order four (issue #54). Its coefficient `a[4,3]` was `1`, where the order
  conditions require `2`, so the row sums of `a` did not equal `c`, four order conditions of
  order three and four failed, and an integrator with this tableau converged with order one.
  A new test checks the row sums and the order conditions up to order four of every explicit
  tableau, and `scripts/verify_rk42_order.jl` checks the tableau in exact rational arithmetic
  and by its observed convergence order.

## v0.6.6

### Changed

- The `StaticArrays` compat floor rises from `1` to `1.5.17` (the upper bound `< 2` is unchanged).
  The General registry caps the Julia compatibility of StaticArrays 1.0.0 through 1.5.16 below
  Julia 1.12, so on this package's Julia floor no earlier StaticArrays can be installed, and the
  `Downgrade` job's forced-minimum check failed. This is a compatibility change only, with no
  behaviour change: a caller who could install this package on Julia 1.12 already had StaticArrays
  1.5.17 or later.
- The `PrettyTables` compat floor rises from `3` to `3.0.9` (the upper bound `< 4` is
  unchanged). With PrettyTables 3.0.0, `show` of a `Tableau` throws `MethodError: no method
  matching length(::Nothing)`, because the text backend fails on a table without column labels,
  which is how `show` prints the coefficients. PrettyTables 3.0.9 fixes this error (PrettyTables
  issue #270).
- The `Aqua` compat floor of the test environment rises from `0.8` to `0.8.14`. Earlier 0.8
  releases read `Core.TypeName.mt` in `test_piracies`, a field that Julia 1.12 does not have,
  so `Aqua.test_all` errors on this package's Julia floor; 0.8.14 reads `Core.methodtable`
  instead.

## v0.6.5

### Changed

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  The `text/markdown` heading of `Tableau` keeps printing as text, and Markdown stays out of the
  dependencies, as in v0.6.4.
- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a
  test job saves the Julia cache only when it succeeds.

## v0.6.4

### Changed

- The Julia floor returns to 1.11, and the Markdown dependency goes. The `text/markdown`
  `show` method of `Tableau` prints its heading line as text instead of passing it through
  `Markdown.parse`, so no qualified access to `Markdown.parse` is left, and that function is
  public only from Julia 1.12.
- The `text/markdown` heading of a tableau whose name has underscores keeps the name
  literally. Before, `Markdown.parse` turned a name such as `my_tab_name` into emphasis.

## v0.6.3

### Changed

- Test suite reorganised: files now mirror `src/` structure, dependencies moved to
  `test/Project.toml`, per-file `@safetestset` groups introduced with filtering via
  `GROUPS` from `ARGS`, and Aqua checks added. No tests lost.
- Project.toml now carries compat entries `LinearAlgebra = "1"` and `Markdown = "1"`, so
  Aqua's deps_compat check passes (issue #32).
- The unused `big` import from `RungeKutta` in `src/Tableaus.jl` is removed. The module
  only uses the `@big` macro (from GeometricBase.Utils), which expands numeric literals
  at macro-expansion time using its own internal helper; the plain `big` binding was stale.
  Bit-identity of all 22 nullary tableau constructors (Float64 and BigFloat) confirmed by
  `scripts/checksum_tableaus.jl` on the base commit and this branch in separate Julia
  processes; the full test suite (2,543 tests) passes, confirming nothing else was affected.
- `test/order_conditions.jl` asserts `check_order_conditions_b(g, σ)` directly, not
  `== true`, so a non-`Bool` result fails the test. No source file changes.
- `test/Project.toml` no longer carries `QuadratureRules = "0.2.1"` in `[compat]`. A test or
  docs environment gives no `[compat]` entry for a dependency of the root `Project.toml`: the
  resolver already applies the root's bound (`"0.2"`), and a second entry can only narrow it.
- The test suite checks explicit imports with ExplicitImports.jl
  (`test/quality/explicit_imports.jl`, `core` group). `@big` is in its `ignore`, because the
  submodule `Tableaus` reaches it through `RungeKutta`.
- `fatou lint` reports no finding in `src/` or `test/`. The nested `if` in the
  `PartitionedTableau` constructor is one condition, and `from_file` no longer assigns the
  unused variable `T`.
- The floors rise to Julia 1.12, GeometricBase 0.15.0, QuadratureRules 0.2.2 and
  CompactBasisFunctions 0.4.2, because GeometricBase 0.15 declares its stubs public and
  requires Julia 1.11. The Julia floor is 1.12, not 1.11, because `Markdown.parse` is public
  only from Julia 1.12, and the explicit-imports check requires every qualified access to be
  public.
- The five `using` lines of `src/RungeKutta.jl` name every symbol that `src/` takes from
  DelimitedFiles, Markdown, PrettyTables, Reexport and StaticArrays.
  `test/quality/explicit_imports.jl` runs every check of `test_explicit_imports`; only `@big`
  stays in its `ignore`.

### Fixed

- `from_file` no longer evaluates the third word of a tableau file's header in `Main`. It ran
  code from the file and discarded the result. A header whose third word does not parse, or
  names an undefined name, no longer throws.
- The documentation builds again. `docs/make.jl` passed the Weave sources as paths relative to
  the working directory, so it worked only when run from `docs/`. The shared Documentation
  workflow runs it from the repository root, and every docs build since v0.6.1 stopped at
  `opening file "src/gauss.jmd": No such file or directory`. The paths now resolve from
  `docs/make.jl` itself.

## v0.6.2

### Changed

- Every tracked file is now Unicode NFC-normalised. Thirteen stored `ā` (38 times), `Ḡ` (28), `Ē`
  (28), `Ā` (27), `â` (9), `ĉ` (9), `Ã` (6), `Â` (5), `é` (4) and `ã` (3) as a base letter plus a
  combining mark, inherited from macOS rather than chosen. Eleven are `.jl`; the other two are the
  Weave documents `docs/src/radau1.jmd` and `docs/src/radau2.jmd`, which `docs/make.jl` executes.

  Nothing about the compiled code changes: Julia's parser normalises identifiers to NFC, so the
  symbols were already precomposed and dispatch is untouched. What changes is that the source now
  matches what a keyboard, an editor search or a `grep` pattern produces — in an NFD file a pattern
  typed in NFC matches nothing at all, silently.

  **Two kinds of string literal change at runtime**, since string literals are *not*
  parser-normalised.

  `Symbol("LobattoIIIAIIIĀ", s)`, `Symbol("LobattoIIIEIIIĒ", s)` and `Symbol("LobattoIIIGIIIḠ", s)`
  in `src/tableaus/prk.jl` now produce precomposed symbols where they produced decomposed ones.
  These become the `name` field of the returned `PartitionedTableau` — shown, and also compared in
  `Base.isequal` (`src/tableau_partitioned.jl:94`), though not in `==` or `hash`. Both operands
  there are constructed at run time, so both are NFC and the comparison is unaffected. Nothing in
  this package or downstream compares such a name against a symbol written in source, so no result
  changes. Code that did compare, having had to spell the name decomposed to match, would need the
  ordinary spelling now.

  The `reference(::Val{…})` bodies in `src/tableaus/lobatto.jl` and `src/tableaus/radau.jl` also
  change: `Padé` is now precomposed. `reference` is exported, so a caller sees the new bytes. The
  tests compare `reference` against `reference` rather than against a literal
  (`test/test_lobatto.jl:350`, `test/test_radau.jl:108–111`), and `Padé` appears nowhere else in
  the tree.

  Note that the file looked mixed before — `Symbol("LobattoIIIBIIIB̄", s)` and its `C̄`, `D̄` and `F̄`
  siblings were already NFC — but that was not an inconsistency: a macron over `B`, `C`, `D` or `F`
  has no precomposed codepoint, so NFC leaves those decomposed and they are unchanged here.

## v0.6.1

### Fixed

- **The `lobatto_nullvector` docstring no longer breaks downstream documentation builds.**
  It referred to the internal helper as ``[`_nullvector`](@ref)``. `_nullvector` lives in
  `RungeKutta`, not in `RungeKutta.Tableaus`, so the link resolves only in a build that
  documents the parent module too, as this package's own `docs/src/library.md` does. A
  downstream package that pulls the accessors in with `@autodocs Modules =
  [RungeKutta.Tableaus]` inherits the docstring but not the target, and Documenter then
  fails the build with a `:cross_references` error. Reported from GeometricIntegrators.jl,
  whose documentation job this broke on the upgrade to v0.6.0. The reference is now plain
  code formatting; nothing about the function itself changed.

## v0.6.0

This release is **breaking**: the tableau accessors are renamed, one of them is no longer
exported, and the dependency bounds are tightened. Downstream code has to be updated; there
are no deprecated aliases for the old names. In JuliaGNI, GeometricIntegrators.jl is the
package affected.

### Breaking

- **The `get_` prefix is dropped from the twelve tableau accessors that remain.**
  `get_gauss_coefficients` becomes `gauss_coefficients`, `get_lobatto_a_coefficients` becomes
  `lobatto_a_coefficients`, `get_lobatto_nullvector` becomes `lobatto_nullvector`, and so on
  for the Gauss, Lobatto and Radau coefficients and the Lobatto nullvector. The other eight of
  the twenty are removed outright, see below. The prefix carried no information, and the
  unprefixed names read consistently with `nodes`, which is now extended from GeometricBase.
  The old names are **removed**, not deprecated, so callers fail with an `UndefVarError`
  rather than on a warning they might not see.
- **`lobatto_nullvector` is no longer exported.** It was the only accessor that was, which
  made it the odd one out; the remaining twelve are now reached alike through
  `RungeKutta.Tableaus`, either qualified or by explicit import.
- **`CompactBasisFunctions` is restricted to `0.3`** and **`GeometricBase` to `0.14.8`**,
  dropping the previously allowed `0.2` and `0.10`–`0.13` respectively.
- **`QuadratureRules` `0.2` is now a dependency.** It is where the quadrature nodes and
  weights come from, so it is required, not optional.
- **The eight node and weight accessors are removed entirely**, not renamed:
  `get_gauss_nodes`, `get_gauss_weights`, `get_lobatto_nodes`, `get_lobatto_weights`,
  `get_radau_1_nodes`, `get_radau_1_weights`, `get_radau_2_nodes`, `get_radau_2_weights`.
  There is no `gauss_nodes` or `lobatto_weights` to migrate to. Once QuadratureRules learned to
  evaluate its nodes and weights on symbolic element types too, these had become one-line
  forwardings, and two public names for one function only invite drift. Call
  `QuadratureRules.gauss_legendre_nodes(T, s)`, `lobatto_legendre_weights(T, s)`,
  `radau_legendre_nodes(T, s, Val(:left))` for Radau IA and `Val(:right)` for Radau IIA.
  The QuadratureRules names are also the more precise ones, `gauss_nodes` being ambiguous
  now that Gauss-Chebyshev nodes exist alongside Gauss-Legendre. Note that the one-argument
  forms defaulted to `BigFloat` whereas QuadratureRules defaults to `Float64`, so pass the
  element type explicitly. `nodes(tab)`, `weights(tab)` and `coefficients(tab)` remain the
  way to read a tableau that has already been constructed.
- **The `normalize` keyword of `lobatto_nullvector` is removed.** It never controlled
  normalisation — the vector was of unit length either way — only whether the sign was fixed.
  Both are now unconditional, so the keyword had nothing left to select. Callers that passed
  `normalize=true` get the same vector by dropping the argument.
- **A one-stage Radau rule no longer throws.** The nodes and weights of the one-node Radau
  quadrature are perfectly well defined — it is a Riemann sum — and QuadratureRules returns
  them. What remains undefined is the one-stage Radau *tableau*, so
  `radau_1_coefficients(1)`, `radau_2_coefficients(1)` and the four `TableauRadau*(1)`
  constructors still throw an `ErrorException`.

### Added

- `coefficients`, `nodes` and `weights` are extended from GeometricBase and exported, so a
  tableau's entries are reached through the same generic functions as elsewhere in JuliaGNI.
  Previously all three were defined bare, which created RungeKutta-local functions: with any
  other package of the ecosystem in scope, `weights(tab)` resolved to that package's generic
  and raised a `MethodError`.

### Changed

- **The Gauss, Lobatto and Radau nodes and weights are taken from QuadratureRules.jl**
  instead of being computed here. QuadratureRules works on `[-1,+1]` and shifts afterwards,
  where the monomial basis is far better conditioned than for the polynomials shifted to
  `[0,1]` that were used before, so the values are more accurate. The worst violation of the
  moment conditions at `s = 10`, measured in `BigFloat`, falls from `5.7e-68` to `9.8e-75`
  for Gauss and from `3.6e-73` to `4.0e-77` for Lobatto; the residual of the defining
  polynomial at the Radau nodes improves by up to a factor 800. Results therefore differ from
  previous releases in the last digits.
- The Radau weights are now evaluated from the Radau closed form rather than by solving the
  Vandermonde system of the simplifying assumption `B(s)`, which is better conditioned for
  many stages.
- The delegation is unconditional in the element type. QuadratureRules evaluates its nodes and
  weights on symbolic element types too, so the tableaux still come out in closed form for
  those, as the manual shows them, without this package keeping a fallback of its own.
- `lobatto_nullvector` returns a vector of unit length whose first entry is positive. The
  nullvector is now spanned by a column-pivoted QR factorisation instead of an SVD, and its
  sign would otherwise have followed the pivot order: for `s = 2` and `s = 5` it came out
  opposite to the sign of previous releases.

### Removed

- **The `GenericLinearAlgebra` dependency.** It was never called by name; it was loaded for
  its methods, which supplied the two things the standard library does not provide for
  `BigFloat`: the eigenvalues of the companion matrix behind `Polynomials.roots`, and the
  singular value decomposition behind `nullspace`. Neither is needed any more — the nodes
  come from QuadratureRules, and the Lobatto nullvector is now obtained from a
  column-pivoted QR factorisation, which is implemented generically in `LinearAlgebra`.
- **The `Polynomials` dependency.** With the nodes and weights coming from QuadratureRules for
  every element type, the last callers of `_legendre` and `_shifted_legendre` were gone, and
  those two helpers were all this package used it for. Both are removed with it.

### Fixed

- **RungeKutta.jl again precompiles on Julia 1.13.** Since v0.4.0, GenericLinearAlgebra
  defines `LinearAlgebra.eigencopy_oftype` for `UpperHessenberg` under a `VERSION < v"1.14"`
  guard. Julia 1.13 added that method to LinearAlgebra itself, so loading the package there
  overwrote an existing method, which is an error during precompilation. Raising the Julia
  bound would not have helped: 1.13 added only the `UpperHessenberg` wrapper plumbing, and
  every dense `eigvals!` and `svd!` remains restricted to the BLAS element types.

## v0.5.23

### Added

- `TableauIRK3`, the two-stage, 3rd order fully implicit Runge-Kutta tableau.

## v0.5.22

### Fixed

- The order of `TableauKraaijevangerSpijker` is corrected from 2 to 1. The tableau itself is
  unchanged; only the reported order was wrong. Code that dispatches on or asserts against
  `order(TableauKraaijevangerSpijker())` sees a different value than in earlier releases.

## v0.5.21

### Changed

- The symbolic backend used by the tests and the documentation moves from `SymPy` to
  `SymPyPythonCall`, replacing the PyCall bridge with PythonCall and CondaPkg. This affects
  only the test and documentation environments, not the package API: `src/` contains no
  reference to SymPy and is generic in the coefficient element type. The practical difference
  is that the Python environment is now provisioned reproducibly by CondaPkg instead of
  requiring a manually configured system Python.

## v0.5.16 – v0.5.20

### Changed

- Dependency bounds and CI housekeeping: compat updates from CompatHelper, a Julia compat
  floor of 1.10, and CI coverage extended through Julia 1.12.
