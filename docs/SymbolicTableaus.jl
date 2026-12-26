"Helpers for symbolic tableaus in the docs: `symtype` and the `text/markdown` method."
module SymbolicTableaus
using PrettyTables
using RungeKutta

import SymPyPythonCall
import SymPyPythonCall: latex, simplify

"""
    symtype()

Return `Sym{T}` for `T` being the underlying type of `Sym(1)`.
"""
symtype() = typeof(SymPyPythonCall.Sym(1))

"Markdown-print Runge-Kutta tableau with SymPy coefficients."
function Base.show(io::IO, ::MIME"text/markdown", tab::Tableau{symtype()})
    print(io, "Runge-Kutta Tableau $(tab.name) with $(tab.s) stages and order $(tab.o):\n")

    tab_arr = simplify.(convert(Matrix, tab))
    str_arr = latex.(tab_arr)
    str_arr[tab.s + 1, 1] = ""

    strio = IOBuffer()
    pretty_table(strio, LatexCell.(str_arr),
        backend = :latex,
        table_format = RungeKutta.butcher_latex_tableau_format(tab),
        show_column_labels = false,
        show_row_number_column = false
    )
    tab_latex = String(take!(strio))

    tab_markdown = replace(tab_latex, "tabular" => "array")
    # tab_markdown = replace(tab_markdown, "\\begin{table}" => "```math")
    # tab_markdown = replace(tab_markdown, "\\end{table}" => "```")
    tab_markdown = "```math\n" * tab_markdown * "```\n"

    print(io, tab_markdown * "\n")
end
end
