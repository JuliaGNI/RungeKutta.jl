# Known issues

What is known to be broken or incomplete and is not fixed yet. Delete an entry when its issue is
fixed; the fix goes in `CHANGELOG.md`.

### K2 · ExplicitImports reports `@big` as stale, but it is not

- **location:** `src/RungeKutta.jl:13`
- **evidence:** `check_no_stale_explicit_imports(RungeKutta)` reports `@big` as a stale import of
  module `RungeKutta`. `@big` is imported there from `GeometricBase.Utils`, and the submodule
  `RungeKutta.Tableaus` reaches it through its parent
  (`src/Tableaus.jl:11`: `using ..RungeKutta: @big`), then uses it in
  `src/tableaus/erk.jl`, `src/tableaus/dirk.jl` and `src/tableaus/firk.jl`. ExplicitImports does
  not follow that path, so it reports the import as unused in `RungeKutta` itself. Removing the
  import breaks `RungeKutta.Tableaus`.
- **kind:** upstream
- **found:** 2026-09-01

### K4 · The docs build has its own `text/markdown` heading for SymPy tableaus

- **location:** `docs/SymbolicTableaus.jl:17-21`
- **evidence:** `docs/SymbolicTableaus.jl` defines its own
  `Base.show(io, ::MIME"text/markdown", tab::Tableau{symtype()})`. It builds the heading line with
  `Markdown.parse("Runge-Kutta Tableau $(tab.name) with $(tab.s) stages and order $(tab.o):")`,
  a copy of the heading in `src/tableau.jl`. The method in `src/tableau.jl` prints the heading as
  text, so a name with `_` or `*` keeps it literally. The docs method turns such a name into
  emphasis. A fix: print the heading in `docs/SymbolicTableaus.jl` as `src/tableau.jl` does.
- **kind:** docs
- **found:** 2026-10-02

### K5 · No test pins the line break after the `text/markdown` heading

- **location:** `test/tableau.jl:147-150`
- **evidence:** the tests compare only the first line of `repr("text/markdown", tab)`. The mutant
  that changes the end of the heading in `src/tableau.jl` from `:\n"` to `:\n\n"` survives
  `test/tableau.jl` and `test/quality/explicit_imports.jl`. A test to add:
  ```` @test startswith(repr("text/markdown", gauss), "Runge-Kutta Tableau Gauss with 2 stages and order 4:\n```math\n") ````.
- **kind:** missing test
- **found:** 2026-10-02

### K9 · The Lobatto constructors do not infer a concrete tableau type

- **location:** `src/tableaus/lobatto.jl`
- **evidence:** `Base.return_types(TableauLobattoIIIF, (Type{Float64}, Int))` and
  `Base.return_types(TableauLobattoIIIA, (Type{Float64}, Int))` both return
  `Tableau{Float64, _A, Int64} where _A`: the type of the coefficient matrix is not inferred.
- **kind:** defect
- **found:** 2026-11-27

### K10 · The symmetry, symplecticity and order checks overflow for a `Rational{Int64}` tableau near the Int64 limit

- **location:** `src/symmetry.jl:5`
- **evidence:** `check_symmetry`, `check_symplecticity` (`src/symplecticity.jl:5`, `:18`) and the
  left-hand sides of `check_order_conditions_b`, `_c` and `_d` (`src/order_conditions.jl:20`,
  `:25`, `:30`) form their sums in the element type, and checked `Rational{Int64}` arithmetic
  throws. With `M = typemax(Int64)` and `tab = Tableau(:edge, 1, [M // 1;;], [1 // 1], [0 // 1])`,
  both `check_symmetry(tab)` and `check_symplecticity(tab)` raise
  `OverflowError: 9223372036854775807 + 9223372036854775807 overflowed for type Int64`. With
  `tab2 = Tableau(:edge2, 1, [0//1 0//1; 0//1 0//1], [M // 1, M // 1], [0 // 1, 0 // 1])`,
  `check_order_conditions_b(tab2, 1)` raises the same error. `_divide` in
  `src/order_conditions.jl` forms only the right-hand side of the order checks in BigInt: it
  removes the overflow from the subtraction in `isapprox`, not from a sum on the left-hand side.
  A fix: widen integer and rational entries to BigInt before the sums in all five checks.
- **kind:** defect
- **found:** #57

### K12 · `isastable` refuses an A-stable tableau whose `P` cancels a pole of `Q` in the left half-plane

- **location:** `src/stability.jl:543`
- **evidence:** `Tableau{Rational{BigInt}}(:red, 1, [-1 0; 0 1], [0, 1], [0, 0])` has
  `P(z) = 1 + z` and `Q(z) = 1 - z²`, so `R(z) = 1/(1 - z)`, which is A-stable.
  `isastable` returns `false`, because condition (i) sees the zero `z = -1` of `Q`. The two
  conditions are equivalent to A-stability only where `P` and `Q` have no common zero.
- **kind:** found late
- **found:** 2026-11-27, condition (i) of the requirement "A- and L-stability by an algebraic test"

### K13 · In `Float32`, the interval of a pair can differ from its value in `Float64`

- **location:** `src/stability.jl:669`
- **evidence:** `imaginary_stability_interval(PartitionedTableau(f(Float32, 5)))` gives
  `13.720513`, `Inf32`, `5.597275` and `18.435873` for Gauss, Lobatto III, Lobatto IIIC and Radau
  IIA, where `imaginary_stability_interval(f(Float32, 5))` gives `Inf32`, `0.0f0`, `Inf32` and
  `Inf32`. `imaginary_stability_interval(TableauLobattoIIIAIIIB(T, 4))` is `5.4772263f0` in
  `Float32` and `3.112717648164224` in `Float64` and `BigFloat`. The tests assert the `Float32`
  pairs of one tableau with itself for `s ≤ 4` only.
- **kind:** found late
- **found:** 2026-11-27, the decided rule on the zero counts of the floating-point decisions,
  whose tested domain is `s ≤ 4`

### K14 · `linear_order` exceeds `deg P + deg Q` at a scale beyond `1/rtol`

- **location:** `src/stability.jl:287`
- **evidence:** for the θ-method
  `Tableau{T}(:θ, 1, [0 0; (1 - θ) θ], [1 - θ, θ], [0, 1])`, `linear_order` returns `4` with
  `θ = 1e8` in `Float32` and with `θ = 1e16` in `Float64`, where `deg P + deg Q = 2`. For
  `k = 3` the residual is `θ² - 1/6`, and the bound `rtol · k · |b|ᵀ|A|^(k−1)𝟙` grows as
  `rtol · 6 θ³`, which exceeds it once `θ` is beyond `1/rtol`.
- **kind:** found late
- **found:** 2026-11-27, the decided bound of the linear-order residual

### K15 · `stability_region` returns `NaN` where `P(z)` and `Q(z)` overflow

- **location:** `src/stability.jl:747`
- **evidence:**
  `stability_region(TableauGauss(2); xlims = (-1e200, 1e200), ylims = (-1.0, 1.0), n = 3).absR[1, 2]`
  is `NaN`; `|R(z)|` there is close to `1`. Both polynomials overflow to infinity in `Float64`,
  and their quotient is `NaN`.
- **kind:** found late
- **found:** 2026-11-27

### K17 · The interval of a pair throws an unclear `ArgumentError` where its conditions overflow

- **location:** `src/stability.jl:455`
- **evidence:** for the θ-method
  `Tableau{Float32}(:θ, 1, Float32[0 0; 1 - θ θ], Float32[1 - θ, θ], Float32[0, 1])` with
  `θ = 1f10`, `imaginary_stability_interval(PartitionedTableau(tab))` throws
  `ArgumentError: invalid rational: zero(BigInt)//zero(BigInt)`. The coefficient `1f20` of `D`
  makes the coefficient `1f40` of `D²` overflow to `Inf32`, and the conversion of the condition's
  coefficients to `Rational{BigInt}` fails. With `θ = 1f8` the result is `Inf32`. The tests do
  not go beyond `θ = 1e8`.
- **kind:** found late
- **found:** 2026-11-27

### K18 · The stability functions do not support an integer element type

- **location:** `src/stability.jl:254`
- **evidence:** an integer element type is not one of the decided element types (`Float64`,
  `Float32`, `BigFloat`, `Rational{BigInt}`). For `Tableau{Int}`, `stability_at_infinity` returns a
  `Float64`, not an `Int`: `0.5` for `Tableau{Int}(:half, 1, [2;;], [1], [2])` and `Inf` for
  `Tableau{Int}(:ee, 1, [0;;], [1], [0])`. `imaginary_stability_interval(PartitionedTableau(ee))`
  throws `MethodError: no method matching _pmul(::Vector{Int64}, ::Vector{Float64})`
  (`src/stability.jl:337`). The Faddeev–LeVerrier step `-tr(N) / k` (`src/stability.jl:49`)
  divides an integer trace to a `Float64`, which is converted back on its store into the
  coefficient vector of type `Vector{Int}`.
- **kind:** found late
- **found:** #59

### K19 · `real_stability_interval` throws where the endpoint is far below the Cauchy bound of the roots

- **location:** `src/stability.jl:444`
- **evidence:**
  `real_stability_interval(Tableau{Rational{BigInt}}(:k19, 1, [0;;], [big(2)^10001], [0]))`
  throws `the bisection did not locate a root to the precision of BigFloat`. The endpoint is
  `2^-10000`, and the bisection halves the bracket from `[0, 1 + 2^-10000]`, the Cauchy bound of
  the roots, in at most `4 * precision(F) + 4096` steps, fewer than the about `10000 + 256` that
  reach the endpoint to 256 bits. A bisection whose steps scale with the exponent of the root
  would locate it. The tested scales are `1e±8`.
- **kind:** found late
- **found:** #59

### K20 · The touching test of the intervals misses an excursion below the bound between two roots

- **location:** `src/stability.jl:481`
- **evidence:** for a nonzero `rtol`, a sign change ends an interval only where the polynomial
  falls below the bound of its change at the midpoint between that root and the next. An
  excursion below the bound away from the midpoint is not seen. No tableau that shows the miss is
  known for the intervals of a `Tableau`, which compute `P` and `Q` exactly from the stored
  entries: with `Tableau{Float64}(:rk, 1, [0 0; 1 0], [8/9, 1/9], [0, 1])`,
  `real_stability_interval(tab; rtol = 1/700)` and `real_stability_interval(tab)` are both
  `3.0000000000000004`.
- **kind:** not verified
- **found:** #59, the decided rule on the zero counts of the floating-point decisions

### K21 · The intervals of a single tableau run through a common zero of `P` and `Q` on the axis

- **location:** `src/stability.jl:593`
- **evidence:** `Tableau{Rational{BigInt}}(:c1, 1, [-1;;], [0], [0])` has `P = Q = 1 + z`, whose
  common zero `z = -1` is a singular stage system; `real_stability_interval` returns `Inf`.
  `Tableau{Rational{BigInt}}(:axis, 1, [0 1; -1 0], [0, 0], [0, 0])` has `P = Q = 1 + z²`, with
  the common zeros `±i`; `imaginary_stability_interval` returns `Inf` (`src/stability.jl:615`).
  Whether such a point ends an interval is not decided.
- **kind:** found late
- **found:** #59

### K22 · The interval of a pair runs through a singular stage system of the oscillator

- **location:** `src/stability.jl:669`
- **evidence:** for `PartitionedTableau(tab)` with
  `tab = Tableau{Rational{BigInt}}(:axis, 1, [0 1; -1 0], [0, 0], [0, 0])`, the denominator is
  `D(ν) = (1 - ν²)²`, so the stage system of one step is singular at `ν = 1`, and
  `N1 = D`, `N2 = 4D`. `imaginary_stability_interval(PartitionedTableau(tab))` returns `Inf`, in
  `Rational{BigInt}` and in `Float64`.
- **kind:** found late
- **found:** #59

### K23 · The box scan of the tests skips the callable of `StabilityFunction`

- **location:** `test/stability.jl:809`
- **evidence:** the testset "No captured variable is boxed" keeps the names of `RungeKutta` whose
  value is a `Function`. `StabilityFunction <: Function` is `false`, so the method
  `(R::StabilityFunction)(z)` at `src/stability.jl:24` is not scanned. It holds no closure and no
  box.
- **kind:** missing test
- **found:** #59

### K24 · A stability plot does not take a tableau of another concrete type after it is made

- **location:** `ext/RungeKuttaMakieExt.jl:9`
- **evidence:** with `p = stabilityplot!(Axis(Figure()[1, 1]), TableauRK4(); n = 5)`,
  `p[1][] = Tableau{Float64}(:ie, 1, [1.0;;], [1.0], [1.0])` throws
  `MethodError: Cannot convert an object of type Tableau{Float64,1,Missing,1} to an object of type Tableau{Float64,4,Missing,16}`.
  Makie stores the argument of a plot with its concrete type. A tableau of the same type,
  `p[1][] = TableauRK438()`, recomputes the plot. A change of an attribute (`p.n[] = 9`)
  recomputes it too.
- **kind:** found late
- **found:** 2026-11-28, the decided return values of `stabilityplot!`, which name only a change
  of an attribute

### K25 · With Makie loaded, the help of `stabilityplot` shows "No docstring defined"

- **location:** `ext/RungeKuttaMakieExt.jl:9`
- **evidence:** after `using CairoMakie`, `@doc stabilityplot` shows the docstring of
  `src/stabilityplot.jl`, then "No docstring defined." and the plot type and attributes that
  `@recipe` generates. `keys(Base.Docs.meta(Base.get_extension(RungeKutta, :RungeKuttaMakieExt)))`
  holds `RungeKutta.stabilityplot`, `RungeKutta.stabilityplot!` and
  `RungeKuttaMakieExt.StabilityPlot`. The docs build does not load Makie, so the docs pages show
  the docstring of `src/stabilityplot.jl` only.
- **kind:** docs
- **found:** 2026-11-28, the decided docstrings on the stubs in `src/` and the decided `@recipe`

### K27 · In `Float32`, `computed_order` gives one order more than the true order for some tableaus with six stages

- **location:** `src/order_conditions.jl:252`
- **evidence:** `computed_order(f(Float32, 6))` is
  `(order = 12, route = :simplifying_assumptions, exact = true)` for `TableauRadauIA` and
  `TableauRadauIIA` (order 11), and the same with order 11 for `TableauLobattoIIIA` and
  `TableauLobattoIIIC` (order 10). The count of B on these tableaus is 12 and 11, one more than
  in exact arithmetic: the residual of B(12) and B(11), 3.9e-7 for Radau and 1.7e-6 for Lobatto
  (the same weights and nodes in IIIA and IIIC) in `BigFloat`, lies below the absolute tolerance
  `16eps(Float32)` = 1.9e-6. The counts of C and D are the exact ones. In `Float64` each gives
  its order. The tests use `Float32` only up to four stages.
- **kind:** found late
- **found:** 2026-11-28

### K28 · `TableauGauss(symtype(), s)` holds `BigFloat` values converted to `Sym`, not exact ones

- **location:** `src/tableaus/gauss.jl:48`
- **evidence:** `TableauGauss(::Type{T}, s)` builds the coefficients in `BigFloat` and converts
  them to `T`, so for SymPy's `Sym` the entries are floating-point numbers, such as
  `0.211324865405187` for `c₁`. Four of the residuals of
  `order_conditions(TableauGauss(symtype(), 2), 4)` for the trees of order 3 and 4 lie between
  7e-18 and 6e-17, and `simplify` does not make them zero;
  `stage_order` gives 0 and `isconsistent` gives `false`, because `eps(Sym)` is 0 and the checks
  compare exactly: `check_order_conditions_c` gives `[false, true]` for C(1). The tableau built as
  `docs/families.jl` builds it, from `gauss_coefficients(S, s)`, `gauss_legendre_weights(S, s)`
  and `gauss_legendre_nodes(S, s)`, is exact: its residuals of order 4 or less simplify to zero,
  its stage order is 2 and it is consistent.
- **kind:** found late
- **found:** 2026-11-28

### K29 · In `Float16`, `computed_order` can give an order above the true order

- **location:** `src/order_conditions.jl:238`
- **evidence:** `computed_order(TableauGauss(Float16, 2))` is
  `(order = 5, route = :trees, exact = true)`, where the order is 4: the default
  `rtol = 16eps(Float16)` does not separate the residuals of the trees of order 5 from round-off.
  `Float16` is not one of the decided element types (`Float32`, `Float64`, `BigFloat`,
  `Rational{BigInt}`, `Sym`), and the tests do not use it.
- **kind:** found late
- **found:** 2026-11-28

### K30 · The default `rtol` of the order diagnostics follows the current `BigFloat` precision, not that of the tableau

- **location:** `src/order_conditions.jl:238`
- **evidence:** with `t = TableauGauss(BigFloat, 2)` built at 256 bits,
  `setprecision(512) do; (computed_order(t), stage_order(t), isconsistent(t)); end` gives
  `((order = 1, route = :trees, exact = true), 0, false)`: the default `16eps(BigFloat)` is taken
  at 512 bits, below the round-off of the 256-bit coefficients. At 256 bits the same calls give
  order 4, stage order 2 and `true`.
- **kind:** found late
- **found:** 2026-11-28

### K31 · `computed_order` takes any `rtol`, also `Inf`, `NaN` or a negative one

- **location:** `src/order_conditions.jl:246`
- **evidence:** for `g = TableauGauss(Float64, 2)`, `computed_order(g; rtol = Inf)` is
  `(order = 10, route = :trees, exact = true)`, and `rtol = NaN` and `rtol = -1.0` give
  `(order = 0, route = :trees, exact = true)`. No guard checks `rtol`, and which values to refuse
  is not decided. `error_constant` passes its `rtol` on to `computed_order`.
- **kind:** found late
- **found:** 2026-11-28

### K32 · `computed_order` builds the stage vectors of every tree up to `pmax` before it tests the first

- **location:** `src/order_conditions.jl:243`
- **evidence:** `computed_order` calls `_stage_vectors` on all trees of order 1 to `pmax`, 1205
  trees for the default `pmax = 10`, also where a tree of order 1 fails. `error_constant` calls
  `computed_order` and then builds the stage vectors of the trees up to order `p + 1` again
  (`src/order_conditions.jl:318`). The results are right; the cost is the only effect.
- **kind:** found late
- **found:** 2026-11-28

### K33 · For a `Tableau{Int64}`, the elementary weights wrap around without an error

- **location:** `src/rooted_trees.jl:104`
- **evidence:** `_stage_vectors` computes the stage vectors in the element type `T` of the
  tableau. For `t = Tableau{Int64}(:wrap, 1, [Int64(1) << 62;;], Int64[4], Int64[0])`,
  `order_conditions(t, 2)` gives the residuals `[3, -1//2]`: the elementary weight `4 · 2^62` of
  the tree of order 2 wraps to 0. `Tableau{BigInt}` with the same coefficients gives
  `[3, 36893488147419103231//2]`, and `Tableau{Rational{Int64}}` throws the `OverflowError` of
  K10. An integer element type is not one of the decided element types (K18). The tests of
  `order_conditions` use an `Int` tableau only with small coefficients
  (`test/order_conditions.jl:190`).
- **kind:** found late
- **found:** #61, a review comment

### K34 · At a nonzero `rtol`, the order of `computed_order` can depend on `pmax`

- **location:** `src/order_conditions.jl:252`
- **evidence:** above `pmax`, the route counts B, C and D with the absolute floor
  `atol = rtol`, and the trees up to `pmax` use the scaled bound
  `rtol · |t| · |b|ᵀ|ψ|(t)`. So the route can pass a condition that a tree of the same order
  fails. `computed_order(TableauExplicitEuler(Rational{BigInt}); rtol = 1//2)` gives
  `(order = 2, route = :simplifying_assumptions, exact = true)` with `pmax = 1` and
  `(order = 1, route = :trees, exact = true)` with `pmax = 2`; `error_constant` with the same
  keywords gives 0.2357… and 0.5. A `Float64` Gauss(3) whose `a` is changed so that the residuals of C(3) are 8
  to 15 eps, with `c = A𝟙`, gives `(order = 4, route = :simplifying_assumptions, exact = false)`
  with `pmax = 2` and 3, and `(order = 3, route = :trees, exact = true)` with `pmax = 4` and 6. At
  the default `rtol` of an exact type both routes test exact zero and agree. Gauss, Radau IIA and
  Lobatto IIIA, s = 2 … 4, in `Float64` and `BigFloat` give the same order with `pmax = 2` and
  `pmax = 2s + 1`. The route rule is decided; a change of it is open. See also K27 and K31.
- **kind:** found late
- **found:** #61, a review comment

### K35 · A symbolic coefficient that holds a free symbol and complex infinity passes the finiteness check

- **location:** `src/stability.jl:28`
- **evidence:** for SymPy's `Sym`, `x / S(0)` with a free symbol `x` is `zoo*x`. For it,
  `isinf` and `isnan` give `false`, so `isfinite` (SymPy's `!isinf`) and `_isfinite` give `true`.
  With `t = Tableau(:p, 1, [S(0);;], [x / S(0)], [S(0)])`, `order_conditions(t, 1)` gives the
  residual `zoo*x - 1`. With `x / S(0)` in `a` and `b = [S(1)]`, `order_conditions(t, 2)` gives
  `[0, zoo*x - 1/2]`. In the same place in `b`, `Sym(NaN)`, `S(0) / S(0)`, `S(1) / S(0)` (`zoo`)
  and `±S(Inf)` raise the `ArgumentError` of `_check_finite`. A test of the atoms of an expression,
  such as `x.has(zoo, oo, nan)`, needs SymPy in `src`, which the package does not depend on.
- **kind:** found late
- **found:** 2026-11-28

### K37 · A tree condition whose residual and bound both overflow to `Inf` holds in `computed_order`

- **location:** `src/order_conditions.jl:246`, `src/order_conditions_partitioned.jl:112`
- **evidence:** a tree condition holds where `abs(r) <= rtol · |t| · |b|ᵀ|ψ|(t)`, and
  `Inf <= Inf` is `true`. With `fm = floatmax(Float64)`,
  `q = Tableau{Float64}(:big, 1, [0 0; fm fm], [0.5, 0.5], [0, 1.0])` and `p` the same with
  `b = [0.25, 0.75]`, every residual of order 2 of
  `order_conditions(PartitionedTableau(:x, q, p), 2)` is `Inf`, but
  `computed_order(PartitionedTableau(:x, q, p); pmax = 4).order` and
  `computed_order(q; pmax = 4).order` are 2, where the order is 1. The tableau with
  `a = [0 0 0; 1e200 0 0; 0 1e200 0]`, `b = [1 − 2w, w, w]` and `w = 1/(4e200)` has the order
  2; `computed_order` gives 2 in `BigFloat` and 3 in `Float64`, as a single tableau and as a pair
  with itself. `_check_finite` refuses only non-finite coefficients, not an overflow in the stage
  vectors. Whether a non-finite residual or bound fails the condition is not decided; the tests
  use no such tableau.
- **kind:** found late
- **found:** 2026-11-28

### K39 · `tableaus_markdown` in the docs has no caller, and two docstrings name `@eval` blocks that no page has

- **location:** `docs/SymbolicTableaus.jl:44-47`
- **evidence:** `grep -rn tableaus_markdown docs` finds only its definition. The family pages,
  which `docs/families.jl` generates, use `symtype` and the `text/markdown` method of the module,
  and have no `@eval` block. The module docstring (`docs/SymbolicTableaus.jl:1`) and the
  docstring of `tableaus_markdown` still name `@eval` blocks. A fix: remove `tableaus_markdown`
  and describe the module as the `text/markdown` method of SymPy tableaus.
- **kind:** dead code
- **found:** 2026-11-29; the module moves verbatim out of `docs/make.jl`, as the spec of the
  family pages decides

### K41 · The observed-order test cannot tell which problem the seven tableaus with c ≠ A𝟙 run on

- **location:** `test/tableaus/observed_order.jl:111`
- **evidence:** the test runs Lobatto IIIB, IIIĀ, IIIE, IIIĒ, IIIF̄, IIIG and IIIḠ with two stages
  on the autonomised problem, where the nodes `c` are never read. Each has `sum(b .* c) == 1/2`
  and the order 2, so the problem as given gives the same slope: at N = 16, 20, 24 and 32 the
  fitted slopes are between 1.9989 and 2.0021 on the problem as given, and between 2.0002 and
  2.0079 on the autonomised one. A change that runs the seven on the problem as given
  (`c in INCONSISTENT` → `false`) passes the test.
- **kind:** not verified
- **found:** 2026-11-29; the route by name for the tableaus with c ≠ A𝟙, as the spec of the
  registry test decides it

### K42 · The 15 Lobatto constructors repeat one block of five to seven lines

- **location:** `src/tableaus/lobatto.jl:202-611`
- **evidence:** each constructor calls `_at_working_precision` with its coefficient function, the
  Lobatto weights and nodes, and passes the result to `Tableau{T}`; only the coefficient
  function, the name, the stored R∞ and the conjugation differ. On `ee9c539`, each of the 15
  bodies has the same shape without `_at_working_precision`: the coefficient function, the
  Lobatto weights and nodes, a conjugation in some, and a call of `Tableau{T}`. A helper of about
  10 lines, such as `_lobatto_tableau(T, name, s, coeffs; conjugate, R∞)`, removes about 60
  lines.
- **kind:** defect
- **found:** 2026-11-29

### K44 · In `Float16` and `Float32`, `linear_order` and `pade_type` can differ from the `Float64` tableau

- **location:** `src/stability.jl:287`
- **evidence:** at the default `rtol = eps(T)`, 29 of the 72 `linear_order` results of the
  tableaus of the testset "Low-precision R(∞)" in `test/stability.jl` (Gauss, Lobatto IIIA, Radau
  IIA, Lobatto IIIC and Lobatto III up to 8 stages, in `Float16` and `Float32`) differ from those
  of the `Float64` tableau of the same constructor and `s`, and so do the 29 `pade_type` results:
  Lobatto IIIA s = 4–8, Radau IIA s = 3–8, Lobatto IIIC s = 4–8 and Lobatto III s = 5–8 in
  `Float16`, and Lobatto IIIA s = 7, 8, Radau IIA s = 6–8, Lobatto IIIC s = 6–8 and Lobatto III
  s = 8 in `Float32`. Each `linear_order` is too high (`Float16` Radau IIA(4): 8 for 7) and each
  `pade_type` is `nothing`. The residuals of the rounded entries at low `k` are larger, relative to
  their bounds, than the genuine residual at the true order + 1, so no `rtol` separates them: for
  `TableauRadauIIA(Float32, 6)` the residual over its bound at `rtol = eps(Float32)` is 0.109 at
  `k = 1` and 0.0582 at `k = 12`; for `TableauRadauIIA(Float16, 4)` at `rtol = eps(Float16)` it
  is 0.0161 at `k = 2` and 0.0159 at `k = 8`. The docstrings of `linear_order` and `pade_type`
  state the limit.
- **kind:** defect
- **found:** 2026-12-01; the exact route with the residual bound of the linear order, as the spec
  of the zero count of the stability function decides it

### K45 · In `Float16` with 8 stages, `isastable` of Lobatto III and the degrees of Lobatto III and IIIC differ from the `Float64` tableau

- **location:** `src/stability.jl:170`
- **evidence:** of the 72 tableaus of the testset "Low-precision R(∞)" in `test/stability.jl`,
  three results at the default `rtol = eps(T)` differ from those of the `Float64` tableau of the
  same constructor and `s`, and the testset names them:
  `isastable(TableauLobattoIII(Float16, 8))` is `true` (`Float64`: `false`);
  `RungeKutta._stability_degrees(TableauLobattoIIIC(Float16, 8), eps(Float16))` is `(6, 7)`
  (`Float64`: `(6, 8)`); `RungeKutta._stability_degrees(TableauLobattoIII(Float16, 8),
  eps(Float16))` is `(7, 6)` (`Float64`: `(8, 6)`). R(∞) of the two is still right (`0` and
  `Inf`), and so is every other R(∞), `isastable` and `islstable` of the 72. A leading
  coefficient of `P` or `Q` lies within its bound `B_k` and counts as zero. Above 8 stages, and
  for other families, nothing is measured.
- **kind:** defect
- **found:** 2026-12-01; the exact route with the all-order bound `B_k` and the default
  `eps(T)`, as the spec of the zero count of the stability function decides them

### K46 · The bound `B_k` of a coefficient of `P` does not cover every difference of the stored and the true `A - 𝟙bᵀ`

- **location:** `src/stability.jl:170`
- **evidence:** the bound `B_k` covers a change of each entry of `M` by at most `rtol · |M|`. For
  `P`, `M = A - 𝟙bᵀ` is computed from the stored entries, and the difference cancels: of the 25
  entries of `M` of `TableauRadauIIA(Float16, 5)`, 6 differ from those of the `BigFloat` tableau
  by more than `eps(Float16)` times their magnitude (the true last row is zero). `P`'s `c₁` then
  differs from the true one by `2.31e-4`, within its bound `4.34e-4` at `rtol = eps(Float16)`.
  An absolute change of a zero entry of `A - 𝟙bᵀ` lies outside `B_k` at every `rtol` below
  `√2 - 1`: in a stiffly accurate tableau whose last row of `a` moves off `b`, such as
  `TableauRadauIIA(BigFloat, 2)` with `a[2, :] .+= [δ, -δ]`, `δ = 1e-70`, `P`'s `c₂` is `2δ/3`
  and its bound `((1 + rtol)^2 - 1) · 2δ/3`, so at `rtol = 1e-60` R(∞) is `4.0e-70`, not 0, and
  `islstable` is `false`; the testset "the tolerance reaches every call" in
  `docs/test/families.jl` asserts it.
- **kind:** defect
- **found:** 2026-12-01; the entry model `Δ = rtol · |M|` for `P`, as the spec of the zero count
  of the stability function decides it

### K47 · `TableauLobattoIII` stores a nonzero below `1e-150` in `a[s, 1]` for an odd `s`

- **location:** `src/tableaus/lobatto.jl:124`
- **evidence:** `TableauLobattoIII(BigFloat, s).a[s, 1]` is `-4.85e-154` for `s = 5`,
  `-2.37e-153` for `s = 7` and `-7.02e-152` for `s = 9`, where the true value is 0: the row
  `a[s, 1:s-1]` holds the weights of the interpolatory quadrature on the nodes `c_1, …, c_{s-1}`,
  and the weight of `c_1 = 0` is a multiple of `P_{s-1}(1) - P_{s-1}(-1)`, which is 0 for an odd
  `s`. `lobatto_c̄_coefficients` solves the row only to working precision. The tests and the
  registry test of the tabulated tableaus pass with it.
- **kind:** defect
- **found:** 2026-12-01

### K48 · For `rtol > 0`, the time of the seven decisions of a `Tableau` grows exponentially with the number of stages

- **location:** `src/stability.jl:170`
- **evidence:** For `rtol > 0`, `stability_at_infinity`, `linear_order`, `pade_type`,
  `isastable`, `islstable`, `real_stability_interval` and `imaginary_stability_interval` of a
  `Tableau` sum the permanents of the principal submatrices of `|M|` for the bound `B_k`, over the
  sets of columns of each size, about `2^s s²` exact operations.
  `stability_at_infinity(TableauGauss(Float64, s))`, the fastest of 5 calls (2 for `s ≥ 14`)
  after a compiling call in a new process, Julia 1.13.4, load average 24–36: 1.7 ms and 3.2 MiB
  allocated for `s = 6`, 31 ms and 57 MiB for `s = 10`, 1.1 s and 1.3 GiB for `s = 14`, 6.7 s
  and 6.4 GiB for `s = 16`. The sum keeps the sets of two sizes at a time: at `s = 16` its tables
  hold 29 MiB, where a table of every set holds 107 MiB. The constructors accept 16 stages; the
  tests call these functions up to 8 stages, and the docs up to 6. At `rtol = 0`, the default of
  a rational `T`, every bound is 0 and no sum is computed:
  `stability_at_infinity(TableauGauss(Rational{BigInt}, s))`, the fastest of 3 calls after a
  compiling call, load average 143, takes 5.4 ms for `s = 8` and 0.16 s, with 249 MiB allocated,
  for `s = 16`.
- **kind:** defect
- **found:** 2026-12-02; the bound `B_k` by sums of permanents, as the spec of the zero count of
  the stability function decides it
