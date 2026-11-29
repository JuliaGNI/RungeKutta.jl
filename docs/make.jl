using RungeKutta
using Documenter
using DocumenterCitations

bib = CitationBibliography(joinpath(@__DIR__, "RungeKutta.bib"))

include("SymbolicTableaus.jl")

include("families.jl")
include("test/families.jl")
FamilyPages.write_pages(joinpath(@__DIR__, "src"))

makedocs(
    sitename = "RungeKutta.jl",
    authors = "Michael Kraus",
    plugins = [bib],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
    ),
    modules = [RungeKutta],
    pages = [
        "Home" => "index.md",
        "Runge-Kutta Methods" => "rungekutta.md",
        "Tableau" => "tableau.md",
        "Diagnostics" => "diagnostics.md",
        "Order Conditions" => "order_conditions.md",
        "Stability" => "stability.md",
        "Tabulated Methods" => "methods.md",
        "Explicit Methods" => "explicit.md",
        "Diagonally Implicit Methods" => "diagonally_implicit.md",
        "Other Implicit Methods" => "implicit.md",
        "Gauß Methods" => "gauss.md",
        "Radau I Methods" => "radau1.md",
        "Radau II Methods" => "radau2.md",
        "Lobatto III Methods" => "lobatto.md",
        "Partitioned Methods" => "partitioned.md",
        "Library" => "library.md",
        "Bibliography" => "bibliography.md"
    ]
)

deploydocs(
    repo = "github.com/JuliaGNI/RungeKutta.jl",
    devurl = "latest",
    devbranch = "main"
)
