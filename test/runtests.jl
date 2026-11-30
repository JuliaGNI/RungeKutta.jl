using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow", "registry"] : ARGS

if "core" in GROUPS
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
    @safetestset "Utility functions" include("utils.jl")
    @safetestset "Tableau" include("tableau.jl")
    @safetestset "Partitioned tableau" include("tableau_partitioned.jl")
    @safetestset "Rooted trees" include("rooted_trees.jl")
    @safetestset "Order conditions" include("order_conditions.jl")
    @safetestset "Partitioned order conditions" include("order_conditions_partitioned.jl")
    @safetestset "Symmetry" include("symmetry.jl")
    @safetestset "Symplecticity" include("symplecticity.jl")
    @safetestset "Stability" include("stability.jl")
    @safetestset "Gauss tableaus" include("tableaus/gauss.jl")
    @safetestset "Lobatto tableaus" include("tableaus/lobatto.jl")
    @safetestset "Lobatto tableaus, BigFloat" include("tableaus/lobatto_bigfloat.jl")
    @safetestset "Radau tableaus" include("tableaus/radau.jl")
    @safetestset "Coefficient functions" include("tableaus/coefficient_functions.jl")
    @safetestset "Explicit and implicit tableaus" include("tableaus/tableaus.jl")
    @safetestset "Partitioned tableaus" include("tableaus/prk.jl")
    @safetestset "Tableau list" include("Tableaus.jl")
    @safetestset "Stability plot" include("stabilityplot.jl")
end

if "slow" in GROUPS
    @safetestset "BigFloat partitioned tableaus at s = 6" include("tableaus/prk_bigfloat.jl")
end

if "registry" in GROUPS
    @safetestset "Registry of the tabulated tableaus" include("tableaus/registry.jl")
    @safetestset "Observed order of the tabulated tableaus" include("tableaus/observed_order.jl")
    @safetestset "Coefficients of the tabulated tableaus" include("tableaus/coefficients.jl")
end

if "doctests" in GROUPS
    @safetestset "Doctests" include("quality/doctests.jl")
end
