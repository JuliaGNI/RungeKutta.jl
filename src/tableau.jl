@doc raw"""
Holds the tableau of a Runge-Kutta method
```math
\begin{aligned}
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, v(t_{n} + c_j \Delta t, Q_{n,j}) , &
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i}  \, v(t_{n} + c_j \Delta t, Q_{n,i}) , \\
\end{aligned}
```

Parameters:
 * `T`: datatype of coefficient arrays

Fields:
 * `name`: symbolic name of the tableau
 * `o`: order of the method
 * `s`: number of stages
 * `a`: coefficients $a_{ij}$ with $ 1 \le i,j \le s$
 * `b`: weights $b_{i}$  with $ 1 \le i \le s$
 * `c`: nodes $c_{i}$  with $ 1 \le i \le s$
 * `R∞`: the value $R(\infty)$ of the stability function $R(z)$ of the tableau, `Inf` where
   $R$ is unbounded, and `missing` where no value is stored; [`stability_at_infinity`](@ref)
   computes $R(\infty)$ from the coefficients

Constructors:
```julia
Tableau{T}(name, o, s, a, b, c)
Tableau{T}(name, o, a, b, c)
Tableau(name::Symbol, o::Int, s::Int, a::AbstractMatrix, b::AbstractVector, c::AbstractVector)
Tableau(name::Symbol, o::Int, a::AbstractMatrix, b::AbstractVector, c::AbstractVector)
Tableau(name::Symbol, o::Int, t::AbstractMatrix)
```

The last constructor accepts an $(s+1) \times (s+1)$ array that holds the whole tableau in the form
of a Butcher tableau, i.e.,

 c | a
---|---
   | b

"""
struct Tableau{T, S, RT <: Union{Real, Missing}, L} <: AbstractTableau{T}
    @TableauHeader

    a::SMatrix{S, S, T, L}
    b::SVector{S, T}
    c::SVector{S, T}

    â::SMatrix{S, S, T, L}
    b̂::SVector{S, T}
    ĉ::SVector{S, T}

    R∞::RT

    # The stage count `s` sets the type parameters, so its value has to reach inference: the
    # constructor is too large to inline, and constant propagation needs `:aggressive` here.
    Base.@constprop :aggressive function Tableau{T}(
            name, o, s, a, b, c; R∞ = missing) where {T}
        @assert s > 0 "Number of stages must be > 0"
        @assert s == size(a, 1) == size(a, 2) == length(b) == length(c)

        ã = SMatrix{s, s}(convert(Matrix{T}, a))
        b̃ = SVector{s}(convert(Vector{T}, b))
        c̃ = SVector{s}(convert(Vector{T}, c))

        â = SMatrix{s, s}(a .- ã)
        b̂ = SVector{s}(b .- b̃)
        ĉ = SVector{s}(c .- c̃)

        new{T, s, typeof(R∞), s * s}(name, o, s, ã, b̃, c̃, â, b̂, ĉ, R∞)
    end

    Base.@constprop :aggressive function Tableau{T}(name, o, a, b, c; kwargs...) where {T}
        Tableau{T}(name, o, length(c), a, b, c; kwargs...)
    end
end

function Tableau(
        name::Symbol, o::Int, s::Int, a::AbstractMatrix{AT}, b::AbstractVector{BT},
        c::AbstractVector{CT}; kwargs...) where {AT, BT, CT}
    Tableau{promote_type(AT, BT, CT)}(name, o, s, a, b, c; kwargs...)
end
function Tableau(name::Symbol, o::Int, a::AbstractMatrix,
        b::AbstractVector, c::AbstractVector; kwargs...)
    Tableau(name, o, length(c), a, b, c; kwargs...)
end

function Tableau(name::Symbol, o::Int, t::AbstractMatrix{T}; kwargs...) where {T}
    @assert size(t, 1) == size(t, 2)

    local s = size(t, 1) - 1
    local a = copy(t[1:s, 2:(s + 1)])
    local b = copy(t[s + 1, 2:(s + 1)])
    local c = copy(t[1:s, 1])

    Tableau{T}(name, o, s, a, b, c; kwargs...)
end

function Base.hash(tab::Tableau, h::UInt)
    hash(tab.o,
        hash(tab.s,
            hash(tab.a, hash(tab.b, hash(tab.c, hash(tab.â, hash(tab.b̂, hash(tab.ĉ, hash(:Tableau, h)))))))))
end

function Base.:(==)(tab1::Tableau, tab2::Tableau)
    (tab1.o == tab2.o
     && tab1.s == tab2.s
     && tab1.a == tab2.a
     && tab1.b == tab2.b
     && tab1.c == tab2.c
     && tab1.â == tab2.â
     && tab1.b̂ == tab2.b̂
     && tab1.ĉ == tab2.ĉ
     && coalesce(tab1.R∞ == tab2.R∞, ismissing(tab1.R∞) && ismissing(tab2.R∞)))
end

function Base.isapprox(tab1::Tableau, tab2::Tableau; kwargs...)
    (
        tab1.o == tab2.o
        && tab1.s == tab2.s
        &&
        coalesce(isapprox(tab1.R∞, tab2.R∞; kwargs...),
            ismissing(tab1.R∞) && ismissing(tab2.R∞))
        && isapprox(tab1.a, tab2.a; kwargs...)
        && isapprox(tab1.b, tab2.b; kwargs...)
        && isapprox(tab1.c, tab2.c; kwargs...))
end

function Base.isequal(tab1::Tableau{T1}, tab2::Tableau{T2}) where {T1, T2}
    (tab1 == tab2 && T1 == T2 && tab1.name == tab2.name)
end

Base.eltype(::Tableau{T}) where {T} = T

function to_array(tab::Tableau{T}) where {T}
    local s = tab.s
    local arr = zeros(T, s + 1, s + 1)
    arr[1:s, 1] .= tab.c
    arr[s + 1, 2:(s + 1)] .= tab.b
    arr[1:s, 2:(s + 1)] .= tab.a
    return arr
end

function Base.convert(::Type{Tableau}, t::AbstractMatrix; name::Symbol = :nonamespecified, o::Int = 0)
    Tableau(name, o, t)
end
Base.convert(::Type{Matrix{T}}, tab::Tableau) where {T} = convert(Matrix{T}, to_array(tab))
Base.convert(::Type{Matrix}, tab::Tableau{T}) where {T} = convert(Matrix{T}, tab)
Base.convert(::Type{Array{T}}, tab::Tableau) where {T} = convert(Matrix{T}, tab)
Base.convert(::Type{Array}, tab::Tableau{T}) where {T} = convert(Matrix{T}, tab)

"""
```julia
from_file(dir::AbstractString, name::AbstractString)
```

Read Runge-Kutta tableau from the file `<name>.tsv` in the directory `dir`.
"""
function from_file(dir::AbstractString, name::AbstractString)
    file = string(dir, "/", name, ".tsv")

    # Reads and parse Tableau metadata from file
    f = open(file, "r")
    header = readline(f)
    close(f)

    if header[1] == '#'
        header = split(header[2:end])
    else
        header = ()
    end

    if length(header) ≥ 1
        o = Base.parse(Int, header[1])
    else
        o = 0
    end

    if length(header) ≥ 2
        s = Base.parse(Int, header[2])
    else
        s = 0
    end

    # TODO Read data in original format (e.g., Rational).
    #      For this we need to save tableaus as jld or hdf5.
    # tab_array = readdlm(file, T), with T the type named in header[3]
    tab_array = readdlm(file, comments = true)

    if s == 0
        s = size(tab_array, 1) - 1
    end

    @assert s == size(tab_array, 1) - 1 == size(tab_array, 2) - 1

    @info("Reading Runge-Kutta tableau $(name) with $(s) stages and order $(o) from file\n$(file)")

    Tableau(Symbol(name), o, tab_array)
end

"""
```julia
to_file(dir::AbstractString, tab::Tableau)
```

Write Runge-Kutta tableau to the file `<tab.name>.tsv` in the directory `dir`.
"""
function to_file(dir::AbstractString, tab::Tableau{T}) where {T}
    # tab_array = zeros(T, S+1, S+1)
    # tab_array[1:S, 2:S+1] = tab.a
    # tab_array[S+1, 2:S+1] = tab.b
    # tab_array[1:S, 1] = tab.c
    # tab_array[S+1, 1] = tab.order

    tab_array = convert(Matrix, tab)
    header = string("# ", tab.o, " ", tab.s, " ", T, "\n")
    file = string(dir, "/", tab.name, ".tsv")

    @info("Writing Runge-Kutta tableau $(tab.name) with $(tab.s) stages and order $(tab.o) to file\n$(file)")

    f = open(file, "w")
    write(f, header)
    writedlm(f, float(tab_array))
    close(f)

    # TODO Write data in original format (e.g., Rational).
end

GeometricBase.name(tab::Tableau) = tab.name
GeometricBase.order(tab::Tableau) = tab.o
nstages(tab::Tableau) = tab.s
eachstage(tab::Tableau) = 1:nstages(tab)
coefficients(tab::Tableau) = tab.a
weights(tab::Tableau) = tab.b
nodes(tab::Tableau) = tab.c

function GeometricBase.description(tab::Tableau)
    "$(tab.name) with $(tab.s) $(tab.s == 1 ? "stage" : "stages") and order $(tab.o)"
end
GeometricBase.reference(tab::Tableau) = reference(Val(tab.name))

isexplicit(tab::Tableau) = istrilstrict(tab.a) && tab.c[1] == 0
isimplicit(tab::Tableau) = !isexplicit(tab)
isdiagonallyimplicit(tab::Tableau) = tab.s != 1 && !istrilstrict(tab.a) && istril(tab.a)
function isfullyimplicit(tab::Tableau)
    (tab.s == 1 && tab.a[1, 1] != 0) || (!istrilstrict(tab.a) && !istril(tab.a))
end

function butcher_text_tableau_format(tab::Tableau)
    TextTableFormat(
        borders = TextTableBorders(' ', ' ', ' ', ' ', ' ', ' ', ' ', '┼', ' ', '│', '─'),
        horizontal_line_at_beginning = false,
        horizontal_line_after_data_rows = false,
        horizontal_lines_at_data_rows = [tab.s],
        vertical_line_at_beginning = false,
        vertical_line_after_data_columns = false,
        vertical_lines_at_data_columns = [1]
    )
end

function butcher_latex_tableau_format(tab::Tableau)
    LatexTableFormat(
        horizontal_line_at_beginning = false,
        horizontal_line_after_data_rows = false,
        horizontal_lines_at_data_rows = [tab.s],
        vertical_line_at_beginning = false,
        vertical_line_after_data_columns = false,
        vertical_lines_at_data_columns = [1]
    )
end

function show_coefficients(io::IO, tab::Tableau)
    arr = convert(Matrix{Any}, tab)
    arr[tab.s + 1, 1] = ""
    pretty_table(io, arr,
        table_format = butcher_text_tableau_format(tab),
        show_column_labels = false,
        show_row_number_column = false
    )
end

function Base.string(tab::Tableau)
    strio = IOBuffer()
    show_coefficients(strio, tab)
    String(take!(strio))
end

"""
```julia
Base.show(io::IO, tab::Tableau)
```

Pretty-print Runge-Kutta tableau.
"""
function Base.show(io::IO, tab::Tableau)
    print(io, "\nRunge-Kutta Tableau $(description(tab)):\n")
    show_coefficients(io, tab)
end

"""
```julia
Base.show(io::IO, ::MIME"text/markdown", tab::Tableau)
```

Generate and print a nice markdown table for the Runge-Kutta tableau.
"""
function Base.show(io::IO, ::MIME"text/markdown", tab::Tableau)
    print(io, "Runge-Kutta Tableau $(tab.name) with $(tab.s) stages and order $(tab.o):\n")

    tab_arr = convert(Matrix{Any}, tab)
    tab_arr[tab.s + 1, 1] = ""

    strio = IOBuffer()
    pretty_table(strio, LatexCell.(tab_arr),
        backend = :latex,
        table_format = butcher_latex_tableau_format(tab),
        show_column_labels = false,
        show_row_number_column = false
    )
    tab_latex = String(take!(strio))

    tab_markdown = replace(tab_latex, "tabular" => "array")
    # tab_markdown = replace(tab_markdown, "\\begin{table}" => "```math")
    # tab_markdown = replace(tab_markdown, "\\end{table}" => "```")
    tab_markdown = "```math\n" * tab_markdown * "```\n"

    print(io, tab_markdown)
end
