"""
The generator of the family pages and of `methods.md`.

For each method of a family, it computes the properties with the diagnostics of RungeKutta.jl
and builds the tableau with SymPy coefficients where SymPy gives them. Each page holds one
property table with a row for each method, and a section for each method: the tableau and an
`@example` block with the stability plot of a single tableau, or the two tableaus of a pair.
`write_pages(dir)` writes the nine pages into `dir`; `docs/make.jl` calls it before `makedocs`.
"""
module FamilyPages

using Printf: @sprintf
using QuadratureRules: gauss_legendre_nodes, gauss_legendre_weights,
                       lobatto_legendre_nodes, lobatto_legendre_weights,
                       radau_legendre_nodes, radau_legendre_weights
using RungeKutta
using RungeKutta: _default_tolerance, _leading_count
using RungeKutta.Tableaus: gauss_coefficients, radau_1_coefficients, radau_2_coefficients,
                           lobatto_a_coefficients, lobatto_b_coefficients,
                           lobatto_c_coefficients, lobatto_c̄_coefficients,
                           lobatto_d_coefficients, lobatto_e_coefficients,
                           lobatto_f_coefficients, lobatto_g_coefficients

import SymPyPythonCall
import SymPyPythonCall: Sym

using ..SymbolicTableaus: symtype

const QQ = Rational{BigInt}

"""
The absolute bound on the difference between each SymPy coefficient of a tableau and the
coefficient of its `BigFloat` tableau, at the default 256 bits of `BigFloat`. It is the bound of
that check only; the records use the default tolerances of every function.
"""
const SYM_ATOL = big"1e-60"

"The first lines of every generated page."
const MARKER = "```@meta\nEditURL = \"../families.jl\"\n```\n"

# --- the data ------------------------------------------------------------------------------

"""
    Family(f, stages)

The constructor `f` with the numbers of stages `stages`. An empty `stages` stands for a function
of `TableauList`, which is called as `f()` or `f(T)`.
"""
struct Family
    f::Function
    stages::Vector{Int}
end

Family(f::Function) = Family(f, Int[])

"""
    Page(file, title, intro, pairs, families)

One family page: its file name in `docs/src`, its title, its introduction, whether it lists
partitioned tableaus, and its families in the order of the page.
"""
struct Page
    file::String
    title::String
    intro::String
    pairs::Bool
    families::Vector{Family}
end

"Return the distinct functions of `TableauList`, in the order of their first appearance."
tableau_list_functions() = unique(values(RungeKutta.Tableaus.TableauList))

"Return the functions of `TableauList` whose `Float64` tableau satisfies `predicate`."
function tableau_list_functions(predicate)
    [f for f in tableau_list_functions() if predicate(f())]
end

"Return the exported names of `RungeKutta.Tableaus` whose binding is `f`, `nameof(f)` first."
function aliases(f::Function)
    others = sort([n
                   for n in names(RungeKutta.Tableaus)
                   if n != nameof(f) && isdefined(RungeKutta.Tableaus, n) &&
                          getfield(RungeKutta.Tableaus, n) === f])
    return [nameof(f); others]
end

const SINGLE_INTRO = """
The table lists the properties of each tableau, and the section of each tableau below it shows
its coefficients and its stability region. The properties are computed from the coefficients by
the diagnostics of RungeKutta.jl:

- Stated order: `order(tab)`, the order that the constructor stores.
- Classical order: the order computed from the order conditions of the rooted trees by
  [`computed_order`](@ref). "(B, C, D)" marks an order that follows from the simplifying
  assumptions, and "≥" an order that is a lower bound. The order conditions use the row sums
  `A𝟙`, not the stored nodes `c`, so the classical order is the order on an autonomous problem
  `y' = f(y)`. Where the column `A𝟙 = c` reads "no", the order on a non-autonomous problem
  `y' = f(t, y)` can be lower.
- Linear order: the order of the stability function as an approximation of `exp(z)`, by
  [`linear_order`](@ref).
- Stage order: [`stage_order`](@ref).
- B/C/D: the largest q, η and ζ, up to 2s, s and s, such that the simplifying assumptions
  B(1) to B(q), C(1) to C(η) and D(1) to D(ζ) hold on the stored nodes, as
  `check_order_conditions_b`, `check_order_conditions_c` and `check_order_conditions_d` test them.
- `A𝟙 = c`: whether the stored nodes are the row sums of the coefficients, by
  [`isconsistent`](@ref).
- R(∞): the limit of the stability function at infinity, computed from the stability function by
  [`stability_at_infinity`](@ref). The value that the tableau stores is not used.
- A-stable, L-stable and algebraically stable: [`isastable`](@ref), [`islstable`](@ref) and
  [`isalgebraicallystable`](@ref).
- Symmetric and symplectic: `issymmetric` and `issymplectic`.
- Stiffly accurate: whether the last row of the coefficients equals the weights.
- Error constant: [`error_constant`](@ref).
- Arithmetic: "exact" where every coefficient of the tableau in `Rational{BigInt}` has a
  denominator below ``2^{64}``; every test of the row is then exact, in rational arithmetic, and
  the error constant is the `BigFloat` norm of exact residuals. "BigFloat" where the tableau is
  built in `BigFloat` with 256 bits; every test of the row then uses the default tolerances of
  its function: `rtol = 2eps(BigFloat)` for R(∞), the linear order and A- and L-stability, which
  compute the stability function exactly from the stored coefficients, and
  `rtol = 16eps(BigFloat)` for the others, with `atol = 16eps(BigFloat)` where the function takes
  one.

Where the stated order and the classical order differ, a sentence below the table states both.
The tableaus are shown with exact coefficients where SymPy gives them. The stability plots use the
`Float64` tableau of the constructor and the defaults of [`stabilityplot`](@ref).
"""

const PAIR_INTRO = """
The table lists the properties of each partitioned tableau, a pair of the tableaus `q` and `p`,
and the section of each pair below it shows the coefficients of both. The properties are
computed from the coefficients by the diagnostics of RungeKutta.jl:

- Stated order: `order(tab)`, the order that the constructor stores.
- Classical order: the order of the pair computed from the order conditions of the bicoloured
  rooted trees by [`computed_order`](@ref), with the marks of the single tableaus. The order
  conditions use the row sums of the coefficients of `q` and `p`, not their stored nodes, so
  these orders are orders on an autonomous problem. On a non-autonomous problem the order can be
  lower where the nodes of `q` and `p` differ, or where the column `A𝟙 = c` reads "no" for `q` or
  `p` on the single-tableau family page of that tableau, which the section of the pair links.
- Order of `q` and order of `p`: the classical orders of the two tableaus.
- Oscillator interval: the supremum of the ``r ≥ 0`` such that the amplification matrix of one
  step on the harmonic oscillator has spectral radius at most 1 for every step ``ν = h ω`` in
  ``[0, r]``, by [`imaginary_stability_interval`](@ref), with ∞ where no bound exists.
- Symmetric and symplectic: `issymmetric` and `issymplectic` of the pair.
- Arithmetic: "exact" or "BigFloat", as on the pages of the single tableaus. In a row marked
  "exact", every test is exact, and the oscillator interval is the `BigFloat` endpoint of exact
  decisions.

Where the stated order and the classical order differ, a sentence below the table states both.
The sections of the two tableaus of a pair, linked from its section, show their stability
regions.
"""

const LOBATTO_FUNCTIONS = [TableauLobattoIII, TableauLobattoIIIA, TableauLobattoIIIĀ,
    TableauLobattoIIIB, TableauLobattoIIIB̄, TableauLobattoIIIC, TableauLobattoIIIC̄,
    TableauLobattoIIID, TableauLobattoIIID̄, TableauLobattoIIIE, TableauLobattoIIIĒ,
    TableauLobattoIIIF, TableauLobattoIIIF̄, TableauLobattoIIIG, TableauLobattoIIIḠ]

const PAIR_FUNCTIONS = [
    TableauLobattoIIIAIIIB, TableauLobattoIIIBIIIA, TableauLobattoIIIAIIIĀ,
    TableauLobattoIIIBIIIB̄, TableauLobattoIIICIIIC̄, TableauLobattoIIIC̄IIIC,
    TableauLobattoIIIDIIID̄, TableauLobattoIIIEIIIĒ, TableauLobattoIIIFIIIF̄,
    TableauLobattoIIIF̄IIIF, TableauLobattoIIIGIIIḠ]

"The eight family pages, in the order of the navigation."
const PAGES = [
    Page("explicit.md", "Explicit Runge-Kutta Methods",
        "The explicit tableaus of `TableauList`.", false,
        Family.(tableau_list_functions(isexplicit))),
    Page("diagonally_implicit.md", "Diagonally Implicit Runge-Kutta Methods",
        "The diagonally implicit tableaus of `TableauList`.", false,
        Family.(tableau_list_functions(isdiagonallyimplicit))),
    Page("implicit.md", "Other Implicit Runge-Kutta Methods",
        "The fully implicit tableaus of `TableauList`.", false,
        Family.(tableau_list_functions(isfullyimplicit))),
    Page("gauss.md", "Gauss-Legendre Runge-Kutta Methods",
        "The Gauss-Legendre tableaus with s = 1 to 4 stages.", false,
        [Family(TableauGauss, 1:4)]),
    Page("radau1.md", "Radau-I Runge-Kutta Methods",
        "The Radau IA and Radau IB tableaus with s = 2 to 4 stages.", false,
        [Family(TableauRadauIA, 2:4), Family(TableauRadauIB, 2:4)]),
    Page("radau2.md", "Radau-II Runge-Kutta Methods",
        "The Radau IIA and Radau IIB tableaus with s = 2 to 4 stages.", false,
        [Family(TableauRadauIIA, 2:4), Family(TableauRadauIIB, 2:4)]),
    Page("lobatto.md", "Lobatto III Runge-Kutta Methods",
        "The Lobatto III tableaus with s = 2 to 4 stages.", false,
        [Family(f, 2:4) for f in LOBATTO_FUNCTIONS]),
    Page("partitioned.md", "Partitioned Runge-Kutta Methods",
        "The partitioned Lobatto tableaus with s = 2 to 4 stages and the partitioned Gauss " *
        "tableaus with s = 1 to 4 stages.", true,
        [[Family(f, 2:4) for f in PAIR_FUNCTIONS]; Family(PartitionedTableauGauss, 1:4)])
]

# --- coverage ------------------------------------------------------------------------------

"""
    exported_constructors()

Return the names of the exported constructors: the functions of `RungeKutta.Tableaus` whose name
starts with `Tableau`, except `TableauList`, and the functions of `RungeKutta.PartitionedTableaus`
whose name starts with `Tableau` or `PartitionedTableau`, each as a pair of its module and name.
"""
function exported_constructors()
    T, P = RungeKutta.Tableaus, RungeKutta.PartitionedTableaus
    single = [T => n
              for n in names(T)
              if startswith(string(n), "Tableau") && n != :TableauList &&
                     getfield(T, n) isa Function]
    pairs = [P => n
             for n in names(P)
             if (startswith(string(n), "Tableau") ||
                 startswith(string(n), "PartitionedTableau")) &&
        getfield(P, n) isa Function]
    return [single; pairs]
end

"""
    check_coverage(pages)

Throw an `ArgumentError` when an exported constructor is on no page of `pages`, or on more than
one; return `nothing` otherwise.
"""
function check_coverage(pages)
    for (m, name) in exported_constructors()
        f = getfield(m, name)
        n = count(p -> any(fam -> fam.f === f, p.families), pages)
        n == 0 &&
            throw(ArgumentError("the exported constructor $name is on no family page"))
        n > 1 &&
            throw(ArgumentError("the exported constructor $name is on more than one family page"))
    end
    return nothing
end

# --- the records ---------------------------------------------------------------------------

"Return `f(T)` for `s === nothing` and `f(T, s)` otherwise."
build(f, s, ::Type{T}) where {T} = s === nothing ? f(T) : f(T, s)

"Return whether every coefficient of `a`, `b` and `c` of `tab` has a denominator below 2^64."
function small_denominators(tab::Tableau{QQ})
    return all(x -> denominator(x) < big(2)^64, [vec(tab.a); tab.b; tab.c])
end
function small_denominators(tab::PartitionedTableau{QQ})
    small_denominators(tab.q) &&
        small_denominators(tab.p)
end

"Return the route of the entry `(f, s)`: `:exact` or `:BigFloat`."
route(f, s) = small_denominators(build(f, s, QQ)) ? :exact : :BigFloat

"""
    isstifflyaccurate(tab; atol, rtol)

Return whether the last row of the coefficients of `tab` equals its weights, `a[s, j] = b[j]`
for every `j`, compared with `isapprox`. The defaults are `16eps(T)` for a floating-point `T`
and zero for a rational one.
"""
function isstifflyaccurate(tab::Tableau{T}; atol = _default_tolerance(T),
        rtol = _default_tolerance(T)) where {T}
    return all(isapprox(tab.a[tab.s, j], tab.b[j]; atol = atol, rtol = rtol)
    for j in 1:(tab.s))
end

function arithmetic(::Type{T}) where {T}
    T <: Rational ? "exact" : T === BigFloat ? "BigFloat" : string(T)
end

"""
    method_record(tab; rtol = nothing)

Return the properties of the single tableau `tab` as a named tuple. With `rtol === nothing`,
every function runs with its defaults; otherwise `rtol` goes to the functions that take a
relative tolerance alone, and `atol = rtol = rtol` to those that take both.
"""
function method_record(tab::Tableau{T}; rtol = nothing) where {T}
    kw = rtol === nothing ? (;) : (; rtol = rtol)
    kwa = rtol === nothing ? (;) : (; atol = rtol, rtol = rtol)
    s = tab.s
    return (name = tab.name, s = s, stated = order(tab),
        classical = computed_order(tab; kw...),
        linear = linear_order(tab; kw...),
        stage = stage_order(tab; kwa...),
        B = _leading_count(k -> check_order_conditions_b(tab, k; kwa...), 2s),
        C = _leading_count(k -> all(check_order_conditions_c(tab, k; kwa...)), s),
        D = _leading_count(k -> all(check_order_conditions_d(tab, k; kwa...)), s),
        consistent = isconsistent(tab; kwa...),
        rinf = stability_at_infinity(tab; kw...),
        astable = isastable(tab; kw...),
        lstable = islstable(tab; kw...),
        algstable = isalgebraicallystable(tab; kw...),
        symmetric = issymmetric(tab; kwa...),
        symplectic = issymplectic(tab; kwa...),
        stiffly = isstifflyaccurate(tab; kwa...),
        errconst = error_constant(tab; kw...),
        arithmetic = arithmetic(T))
end

"""
    pair_record(tab; rtol = nothing)

Return the properties of the partitioned tableau `tab` as a named tuple, with the tolerances as
in [`method_record`](@ref).
"""
function pair_record(tab::PartitionedTableau{T}; rtol = nothing) where {T}
    kw = rtol === nothing ? (;) : (; rtol = rtol)
    kwa = rtol === nothing ? (;) : (; atol = rtol, rtol = rtol)
    return (name = tab.name, s = tab.s, stated = order(tab),
        classical = computed_order(tab; kw...),
        interval = imaginary_stability_interval(tab; kw...),
        symmetric = issymmetric(tab; kwa...),
        symplectic = issymplectic(tab; kwa...),
        arithmetic = arithmetic(T))
end

record(tab::Tableau; kwargs...) = method_record(tab; kwargs...)
record(tab::PartitionedTableau; kwargs...) = pair_record(tab; kwargs...)

const RECORDS = Dict{Tuple{Function, Union{Nothing, Int}}, Any}()

"""
    entry_record(f, s)

Return the record of the entry `(f, s)` on its route, with the default tolerances of every
function: `f(Rational{BigInt}[, s])` on the exact route, `f(BigFloat[, s])` on the `BigFloat`
route. Each entry is computed once per session.
"""
function entry_record(f, s)
    get!(RECORDS, (f, s)) do
        tab = build(f, s, route(f, s) === :exact ? QQ : BigFloat)
        rec = record(tab)
        s === nothing || tab.s == s ||
            throw(ArgumentError("$(nameof(f))($s) has $(tab.s) stages, not $s"))
        rec
    end
end

# --- the cells -----------------------------------------------------------------------------

yesno(x::Bool) = x ? "yes" : "no"

function classical_cell(r)
    cell = string(r.order)
    r.exact || (cell = "≥ " * cell)
    r.route === :simplifying_assumptions && (cell *= " (B, C, D)")
    return cell
end

function number_cell(x::Rational)
    isinf(x) && return x > 0 ? "∞" : "-∞"
    denominator(x) == 1 && return string(numerator(x))
    return "$(numerator(x))/$(denominator(x))"
end

function number_cell(x::AbstractFloat)
    y = Float64(x)
    isinf(y) && return y > 0 ? "∞" : "-∞"
    iszero(y) && return "0"
    return @sprintf("%.6g", y)
end

function errconst_cell(x)
    y = Float64(x)
    isinf(y) && return "∞"
    return @sprintf("%.4g", y)
end

"Return the cells of a single tableau's record after the method cell."
function method_cells(r)
    return [string(r.s), string(r.stated), classical_cell(r.classical), string(r.linear),
        string(r.stage), "B($(r.B)) C($(r.C)) D($(r.D))", yesno(r.consistent),
        number_cell(r.rinf), yesno(r.astable), yesno(r.lstable), yesno(r.algstable),
        yesno(r.symmetric), yesno(r.symplectic), yesno(r.stiffly), errconst_cell(r.errconst),
        r.arithmetic]
end

"Return the cells of a pair's record after the method cell."
function pair_cells(r)
    return [string(r.s), string(r.stated), classical_cell(r.classical),
        classical_cell(r.classical.q), classical_cell(r.classical.p), number_cell(r.interval),
        yesno(r.symmetric), yesno(r.symplectic), r.arithmetic]
end

const METHOD_HEADER = [
    "Method", "Stages", "Stated order", "Classical order", "Linear order",
    "Stage order", "B/C/D", "`A𝟙 = c`", "R(∞)", "A-stable", "L-stable",
    "Algebraically stable", "Symmetric", "Symplectic", "Stiffly accurate", "Error constant",
    "Arithmetic"]

const PAIR_HEADER = ["Method", "Stages", "Stated order", "Classical order", "Order of `q`",
    "Order of `p`", "Oscillator interval", "Symmetric", "Symplectic", "Arithmetic"]

table_row(cells) = "| " * join(cells, " | ") * " |\n"

"""
    stated_sentence(label, r)

Return the sentence that states a difference between the stated order and the classical order
of the record `r`, or `""` where they are equal.
"""
function stated_sentence(label, r)
    r.stated == r.classical.order && return ""
    p = r.classical.exact ? string(r.classical.order) : "at least $(r.classical.order)"
    return "The stated order `order(tab)` of `$label` is $(r.stated); the classical order " *
           "computed from its order conditions is $p.\n"
end

"""
    table_markdown(rows)

Return the property table of `rows`, each a named tuple `(cell, label, record)`, followed by the
sentences of [`stated_sentence`](@ref).
"""
function table_markdown(rows)
    pairs = haskey(first(rows).record, :interval)
    header = pairs ? PAIR_HEADER : METHOD_HEADER
    io = IOBuffer()
    print(io, table_row(header))
    print(io, table_row([":--" for _ in header]))
    for row in rows
        cells = pairs ? pair_cells(row.record) : method_cells(row.record)
        print(io, table_row([row.cell; cells]))
    end
    sentences = join(stated_sentence(row.label, row.record) for row in rows)
    isempty(sentences) || print(io, "\n", sentences)
    return String(take!(io))
end

# --- the tableaus --------------------------------------------------------------------------

"Return `string(name)` with each macron written as `bar`, for an anchor or a file name."
function slug(name)
    s = replace(Base.Unicode.normalize(string(name), :NFD), "̄" => "bar")
    isascii(s) || throw(ArgumentError("no ASCII slug for $name"))
    return s
end

label(f, s) = s === nothing ? string(nameof(f)) : "$(nameof(f))($s)"
anchor(f, s) = s === nothing ? "family-$(slug(nameof(f)))" : "family-$(slug(nameof(f)))-$s"

conjugate(a, b) = symplectic_conjugate_coefficients(a, b)

gauss_rule(S, s) = (gauss_legendre_weights(S, s), gauss_legendre_nodes(S, s))
function radau_left(S, s)
    (radau_legendre_weights(S, s, Val(:left)), radau_legendre_nodes(S, s, Val(:left)))
end
function radau_right(S, s)
    (radau_legendre_weights(S, s, Val(:right)),
        radau_legendre_nodes(S, s, Val(:right)))
end
lobatto_rule(S, s) = (lobatto_legendre_weights(S, s), lobatto_legendre_nodes(S, s))

lobatto(coefficients) = (S, s) -> (coefficients(S, s), lobatto_rule(S, s)...)
function lobatto_conjugate(coefficients)
    (S, s) -> begin
        b, c = lobatto_rule(S, s)
        (conjugate(coefficients(S, s), b), b, c)
    end
end
function radau_b(coefficients, rule)
    (S, s) -> begin
        a = coefficients(S, s)
        b, c = rule(S, s)
        ((a .+ conjugate(a, b)) ./ 2, b, c)
    end
end

"The coefficients `(a, b, c)` of each family in the type `S`, as its constructor builds them."
const FAMILY_COEFFICIENTS = Dict{Function, Function}(
    TableauGauss => (S, s) -> (gauss_coefficients(S, s), gauss_rule(S, s)...),
    TableauRadauIA => (S, s) -> (radau_1_coefficients(S, s), radau_left(S, s)...),
    TableauRadauIB => radau_b(radau_1_coefficients, radau_left),
    TableauRadauIIA => (S, s) -> (radau_2_coefficients(S, s), radau_right(S, s)...),
    TableauRadauIIB => radau_b(radau_2_coefficients, radau_right),
    TableauLobattoIII => lobatto(lobatto_c̄_coefficients),
    TableauLobattoIIIA => lobatto(lobatto_a_coefficients),
    TableauLobattoIIIĀ => lobatto_conjugate(lobatto_a_coefficients),
    TableauLobattoIIIB => lobatto(lobatto_b_coefficients),
    TableauLobattoIIIB̄ => lobatto_conjugate(lobatto_b_coefficients),
    TableauLobattoIIIC => lobatto(lobatto_c_coefficients),
    TableauLobattoIIIC̄ => lobatto_conjugate(lobatto_c_coefficients),
    TableauLobattoIIID => lobatto(lobatto_d_coefficients),
    TableauLobattoIIID̄ => lobatto_conjugate(lobatto_d_coefficients),
    TableauLobattoIIIE => lobatto(lobatto_e_coefficients),
    TableauLobattoIIIĒ => lobatto_conjugate(lobatto_e_coefficients),
    TableauLobattoIIIF => lobatto(lobatto_f_coefficients),
    TableauLobattoIIIF̄ => lobatto_conjugate(lobatto_f_coefficients),
    TableauLobattoIIIG => lobatto(lobatto_g_coefficients),
    TableauLobattoIIIḠ => lobatto_conjugate(lobatto_g_coefficients)
)

"""
The coefficients `(a, b, c)` of the functions of `TableauList` whose coefficients are
irrational, copied from their constructors in `src/tableaus/dirk.jl` and `src/tableaus/firk.jl`.
"""
function irrational_coefficients(f)
    h = Sym(1) / 2
    if f === TableauCrouzeix
        fac = h / sqrt(Sym(3))
        return ([h+fac 0; -2*fac h+fac], [h, h], [h + fac, h - fac])
    elseif f === TableauIRK3
        r3 = sqrt(Sym(3))
        return ([h -r3/6; r3/6 h], [h, h], [h - r3 / 6, h + r3 / 6])
    elseif f === TableauSRK3
        r15 = sqrt(Sym(15))
        q(n, d) = Sym(n) / d
        return (
            [q(5, 36) q(2, 9) q(5, 36)-r15/10
             q(5, 36) q(2, 9) q(5, 36)
             q(5, 36)+r15/10 q(2, 9) q(5, 36)],
            [q(5, 18), q(4, 9), q(5, 18)], [h - r15 / 10, h, h + r15 / 10])
    end
    return nothing
end

"The Radau tableaus with four stages or more, whose exact coefficients are not shown."
function isdecimal(f, s)
    s !== nothing && s >= 4 &&
        f in (TableauRadauIA, TableauRadauIB, TableauRadauIIA, TableauRadauIIB)
end

const DECIMAL_SENTENCE = "Three nodes of this tableau are the roots of a cubic polynomial, " *
                         "and the tableau above shows the decimal `Float64` coefficients " *
                         "of the constructor in place of the exact ones.\n"

"Convert the SymPy number `x` to `BigFloat` through 80 decimal digits."
sym_to_big(x) = parse(BigFloat, string(x.evalf(80)))

"""
    sym_tableau(f, s)

Return the tableau of the entry `(f, s)` with SymPy coefficients, named `tab.name` with `(s)`
added for a family, with the order of the package's constructor. Throws an `ArgumentError` where
a coefficient is not within `1e-60` of `f(BigFloat[, s])`. Each entry is built once per session.
"""
sym_tableau(f, s) = get!(() -> build_sym_tableau(f, s), SYM_TABLEAUS, (f, s))

const SYM_TABLEAUS = Dict{Tuple{Function, Union{Nothing, Int}}, Any}()

function build_sym_tableau(f, s)
    S = symtype()
    ftab = build(f, s, Float64)
    if s !== nothing
        a, b, c = FAMILY_COEFFICIENTS[f](S, s)
        name = Symbol(ftab.name, "(", s, ")")
    elseif irrational_coefficients(f) !== nothing
        a, b, c = irrational_coefficients(f)
        name = ftab.name
    else
        route(f, s) === :exact ||
            throw(ArgumentError("no exact coefficients of $(nameof(f)) are given"))
        t = build(f, s, QQ)
        a, b, c = Sym.(t.a), Sym.(t.b), Sym.(t.c)
        name = ftab.name
    end
    tab = Tableau{S}(name, order(ftab), Matrix{S}(a), Vector{S}(b), Vector{S}(c))
    btab = build(f, s, BigFloat)
    for (x, y) in zip([vec(tab.a); tab.b; tab.c], [vec(btab.a); btab.b; btab.c])
        abs(sym_to_big(x) - y) <= SYM_ATOL ||
            throw(ArgumentError("a coefficient of $(label(f, s)) differs from the constructor"))
    end
    return tab
end

const TABLEAUS = Dict{Tuple{Function, Union{Nothing, Int}}, String}()

"""
    tableau_markdown(f, s)

Return the Markdown of the tableau of the entry `(f, s)`: exact with SymPy, or, for a Radau
tableau with four stages, the `Float64` tableau of the constructor and one sentence. Each entry
is computed once per session.
"""
function tableau_markdown(f, s)
    get!(TABLEAUS, (f, s)) do
        if isdecimal(f, s)
            repr("text/markdown", build(f, s, Float64)) * "\n" * DECIMAL_SENTENCE
        else
            repr("text/markdown", sym_tableau(f, s))
        end
    end
end

# --- the pages -----------------------------------------------------------------------------

page_name(page::Page) = first(splitext(page.file))

"Return the `@example` block and the image of the stability plot of the entry `(f, s)`."
function plot_markdown(page::Page, f, s)
    call = s === nothing ? "$(nameof(f))()" : "$(nameof(f))($s)"
    png = replace(anchor(f, s), "family-" => "family-$(page_name(page))-"; count = 1) *
          ".png"
    return """
    ```@example family-$(page_name(page))
    fig = stabilityplot($call; axis = (; aspect = DataAspect()))
    save("$png", fig) # hide
    nothing # hide
    ```

    ![Stability region of $(label(f, s))]($png)
    """
end

"The method cell of the entry `(f, s)`: links to the constructor and its aliases."
function method_cell(f, s)
    s === nothing || return "[`$(nameof(f))`](@ref)($s)"
    return join(("[`$n`](@ref)" for n in aliases(f)), ", ")
end

entries(fam::Family) = isempty(fam.stages) ? [nothing] : fam.stages

"Return the single families of `pages` by the name of their tableau, for the pair sections."
function single_lookup(pages)
    lookup = Dict{Tuple{Symbol, Int}, Function}()
    for page in pages, fam in page.families

        page.pairs && continue
        for s in entries(fam)
            tab = build(fam.f, s, Float64)
            lookup[(tab.name, tab.s)] = fam.f
        end
    end
    return lookup
end

function section_markdown(page::Page, f, s, lookup)
    io = IOBuffer()
    print(io, "## [`$(label(f, s))`](@id $(anchor(f, s)))\n\n")
    if page.pairs
        tab = build(f, s, Float64)
        fq, fp = lookup[(tab.q.name, tab.s)], lookup[(tab.p.name, tab.s)]
        print(io, "The tableaus `q` and `p` of this pair are ",
            "[`$(label(fq, s))`](@ref $(anchor(fq, s))) and ",
            "[`$(label(fp, s))`](@ref $(anchor(fp, s))).\n\n")
        print(io, tableau_markdown(fq, s), "\n", tableau_markdown(fp, s), "\n")
    else
        print(io, tableau_markdown(f, s), "\n", plot_markdown(page, f, s), "\n")
    end
    return String(take!(io))
end

"""
    page_markdown(page, pages = PAGES)

Return the Markdown of `page`: one property table with a row for each entry, in the order of
the page, then one section for each entry. The pairs' tableaus are taken from the single
families of `pages`.
"""
function page_markdown(page::Page, pages = PAGES)
    lookup = single_lookup(pages)
    io = IOBuffer()
    print(io, MARKER, "\n# ", page.title, "\n\n", page.intro, "\n\n",
        page.pairs ? PAIR_INTRO : SINGLE_INTRO, "\n")
    page.pairs || print(io, "```@setup family-$(page_name(page))\n",
        "using RungeKutta, CairoMakie\nCairoMakie.activate!(type = \"png\")\n```\n\n")
    rows = [(cell = method_cell(fam.f, s), label = label(fam.f, s),
                record = entry_record(fam.f, s))
            for fam in page.families for s in entries(fam)]
    print(io, table_markdown(rows), "\n")
    for fam in page.families, s in entries(fam)

        print(io, section_markdown(page, fam.f, s, lookup))
    end
    return String(take!(io))
end

const METHODS_INTRO = """
# Methods with Tabulated Coefficients

RungeKutta.jl provides tabulated coefficients for various explicit and implicit (both diagonally and fully implicit) Runge-Kutta methods.
All constructors take an optional type argument, defaulting to `Float64`.

The coefficients of the Gauß, Lobatto and Radau methods are computed on-the-fly by their constructors.
The argument `s` refers to the number of stages (``s \\ge 1`` for Gauß and ``s \\ge 2`` for all other methods). The type specifier can also be omitted.
For each method, a second constructor exists, where the first argument specifies the number type of the coefficients and the second argument the number of stages. Internally, all coefficients are computed using `BigFloat` and then converted to the requested number type, defaulting to `Float64`.

The tables below list each constructor with its stages, its stated order `order(tab)`, its
classical order computed from the order conditions by [`computed_order`](@ref) and its linear
order, the order of the stability function, by [`linear_order`](@ref). The classical order is
the order on an autonomous problem `y' = f(y)`: the order conditions use the row sums `A𝟙`, not
the stored nodes `c`. Where the column `A𝟙 = c` of a single-tableau family page reads "no", the
order on `y' = f(t, y)` can be lower. A family lists one value for each number of stages on its
page. Each table links to the page of its methods, which shows all their properties.
"""

const METHODS_HEADER = [
    "Function and Aliases", "Stages", "Stated order", "Classical order",
    "Linear order"]
const METHODS_PAIR_HEADER = ["Function", "Stages", "Stated order", "Classical order"]

"""
    methods_markdown(pages = PAGES)

Return the Markdown of `methods.md`: one table for each page of `pages`, built from the same
records as the pages.
"""
function methods_markdown(pages = PAGES)
    io = IOBuffer()
    print(io, MARKER, "\n", METHODS_INTRO, "\n")
    for page in pages
        title = replace(page.title, " Runge-Kutta" => "")
        print(io, "## ", title, "\n\n")
        print(io, "The properties of these methods are on the page [$(page.title)]($(page.file)).\n\n")
        header = page.pairs ? METHODS_PAIR_HEADER : METHODS_HEADER
        print(io, table_row(header), table_row([":--" for _ in header]))
        for fam in page.families
            rs = [entry_record(fam.f, s) for s in entries(fam)]
            cells = [
                isempty(fam.stages) ? method_cell(fam.f, nothing) :
                "[`$(nameof(fam.f))`](@ref)",
                join((string(r.s) for r in rs), ", "),
                join((string(r.stated) for r in rs), ", "),
                join((classical_cell(r.classical) for r in rs), ", ")]
            page.pairs || push!(cells, join((string(r.linear) for r in rs), ", "))
            print(io, table_row(cells))
        end
        print(io, "\n")
    end
    return String(take!(io))
end

# --- writing -------------------------------------------------------------------------------

"""
    write_pages(dir; pages = PAGES)

Write `methods.md` and the family pages of `pages` into the directory `dir`, and return their
paths. Before it writes any file, it throws an `ArgumentError` when `dir` is not a directory,
when one of the targets exists and does not start with the marker of a generated page, or when
[`check_coverage`](@ref) fails.
"""
function write_pages(dir::AbstractString; pages = PAGES)
    isdir(dir) || throw(ArgumentError("$dir is not a directory"))
    paths = [joinpath(dir, file) for file in ["methods.md"; [p.file for p in pages]]]
    for path in paths
        ispath(path) && !(isfile(path) && startswith(read(path, String), MARKER)) &&
            throw(ArgumentError("$path exists and is not a page generated by docs/families.jl; remove it"))
    end
    check_coverage(pages)
    texts = [methods_markdown(pages); [page_markdown(page, pages) for page in pages]]
    for (path, text) in zip(paths, texts)
        write(path, text)
    end
    return paths
end

end
