@doc raw"""
Tableau of a Partitioned Runge-Kutta method
```math
\begin{aligned}
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, v(t_{n} + c_j \Delta t, Q_{n,j}, P_{n,j}) , &
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i}  \, v(t_{n} + c_j \Delta t, Q_{n,i}, P_{n,i}) , \\
P_{n,i} &= p_{n} + h  \sum \limits_{i=1}^{s} \bar{a}_{ij} \, f(t_{n} + c_j \Delta t, Q_{n,j}, P_{n,j}) , &
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i}   \, f(t_{n} + c_j \Delta t, Q_{n,i}, P_{n,i}) .
\end{aligned}
```

Parameters:
 * `T`: datatype of coefficient arrays

Fields:
 * `name`: symbolic name of the tableau
 * `o`: order of the method
 * `s`: number of stages
 * `q`: Tableau for `q`
 * `p`: Tableau for `p`
 * `R∞`: the scalar $r$ with $M(\infty) = r I$, where $M(\nu)$ is the amplification matrix of the
   pair on the variables $(\omega q, p)$ of the harmonic oscillator $\dot{q} = p$,
   $\dot{p} = -\omega^2 q$, with $\nu = h \omega$;
   `Inf` where $M(\nu)$ is unbounded, and `missing` where $M(\infty)$ is not a multiple of $I$ or
   no value is stored. `PartitionedTableau(name, q)` stores `q.R∞`; a pair of two tableaus
   stores the keyword `R∞`, and `missing` without it.

The actual tableaus are stored in `q` and `p`:
 * `a`: coefficients $a_{ij}$ with $ 1 \le i,j \le s$
 * `b`: weights $b_{i}$  with $ 1 \le i \le s$
 * `c`: nodes $c_{i}$  with $ 1 \le i \le s$

Constructors:
```julia
PartitionedTableau{T}(name, o, q, p)
PartitionedTableau{T}(name, q, p)
PartitionedTableau(name::Symbol, q::Tableau, p::Tableau)
PartitionedTableau(name::Symbol, q::Tableau)
```
"""
struct PartitionedTableau{T, S, RT <: Union{Real, Missing}, RTq, RTp, L} <:
       AbstractPartitionedTableau{T}
    @TableauHeader

    q::Tableau{T, S, RTq, L}
    p::Tableau{T, S, RTp, L}

    R∞::RT

    function PartitionedTableau{T}(name, o, q, p; R∞ = missing) where {T}
        @assert q.s == p.s
        # the stage count from the static size of `q.a`, which inference knows, not the field `q.s`
        s = size(q.a, 1)
        new{T, s, typeof(R∞), typeof(q.R∞), typeof(p.R∞), s * s}(name, o, s, q, p, R∞)
    end

    function PartitionedTableau{T}(name, q, p; kwargs...) where {T}
        PartitionedTableau{T}(name, min(q.o, p.o), q, p; kwargs...)
    end
end

function PartitionedTableau(name::Symbol, q::Tableau{T}, p::Tableau{T}; kwargs...) where {T}
    PartitionedTableau{T}(name, q, p; kwargs...)
end
PartitionedTableau(name::Symbol, q::Tableau) = PartitionedTableau(name, q, q; R∞ = q.R∞)
function PartitionedTableau(q::Tableau, p::Tableau; kwargs...)
    PartitionedTableau(Symbol(q.name, p.name), q, p; kwargs...)
end
PartitionedTableau(q::Tableau) = PartitionedTableau(q.name, q)

function Base.hash(tab::PartitionedTableau, h::UInt)
    hash(tab.o, hash(tab.s, hash(tab.q, hash(tab.p, hash(:PartitionedTableau, h)))))
end

function Base.:(==)(tab1::PartitionedTableau, tab2::PartitionedTableau)
    (
        tab1.o == tab2.o
        && tab1.s == tab2.s
        && tab1.q == tab2.q
        && tab1.p == tab2.p
        && coalesce(tab1.R∞ == tab2.R∞, ismissing(tab1.R∞) && ismissing(tab2.R∞)))
end

function Base.isapprox(tab1::PartitionedTableau, tab2::PartitionedTableau; kwargs...)
    (
        tab1.o == tab2.o
        && tab1.s == tab2.s
        &&
        coalesce(isapprox(tab1.R∞, tab2.R∞; kwargs...),
            ismissing(tab1.R∞) && ismissing(tab2.R∞))
        && isapprox(tab1.q, tab2.q; kwargs...)
        && isapprox(tab1.p, tab2.p; kwargs...))
end

function Base.isequal(tab1::PartitionedTableau{T1}, tab2::PartitionedTableau{T2}) where {
        T1, T2}
    (tab1 == tab2 && T1 == T2 && tab1.name == tab2.name)
end

Base.eltype(::PartitionedTableau{T}) where {T} = T

GeometricBase.name(tab::PartitionedTableau) = tab.name
GeometricBase.order(tab::PartitionedTableau) = tab.o
nstages(tab::PartitionedTableau) = tab.s
eachstage(tab::PartitionedTableau) = 1:nstages(tab)

function GeometricBase.description(tab::PartitionedTableau)
    "$(tab.name) with $(tab.s) $(tab.s == 1 ? "stage" : "stages") and order $(tab.o)"
end
GeometricBase.reference(tab::PartitionedTableau) = reference(Val(tab.name))

function isexplicit(tab::PartitionedTableau)
    istril(tab.q.a) && istril(tab.p.a) &&
        all([tab.q.a[i, i] == 0 || tab.p.a[i, i] == 0 for i in 1:tab.s]) &&
        (tab.q.c[1] == 0 || tab.p.c[1] == 0)
end
isimplicit(tab::PartitionedTableau) = !isexplicit(tab)
function isdiagonallyimplicit(tab::PartitionedTableau)
    isimplicit(tab) && tab.s != 1 && istril(tab.q.a) && istril(tab.p.a)
end
isfullyimplicit(tab::PartitionedTableau) = !isexplicit(tab) && !(isdiagonallyimplicit(tab))

"""
```julia
Base.show(io::IO, tab::PartitionedTableau)
```

Pretty-print Partitioned Runge-Kutta tableau.
"""
function Base.show(io::IO, tab::PartitionedTableau)
    print(io, "\nPartitioned Runge-Kutta Tableau $(description(tab)):\n")
    show_coefficients(io, tab.q)
    show_coefficients(io, tab.p)
end
