module RungeKutta

using DelimitedFiles: DelimitedFiles, readdlm, writedlm
using PrettyTables: PrettyTables, LatexCell, LatexTableFormat, TextTableBorders,
                    TextTableFormat, pretty_table
using Reexport: Reexport, @reexport
using StaticArrays: StaticArrays, SMatrix, SVector

import GeometricBase
import GeometricBase: name, order, description, reference
import GeometricBase: coefficients, nodes, weights
import GeometricBase.Utils: @big, @define
import LinearAlgebra
import LinearAlgebra: istril

include("utils.jl")

include("abstract.jl")
include("tableau.jl")
include("tableau_partitioned.jl")

export Tableau, PartitionedTableau

export isexplicit,
       isimplicit,
       isdiagonallyimplicit,
       isfullyimplicit

export name, order, description, reference
export coefficients, nodes, weights

include("rooted_trees.jl")
include("order_conditions.jl")
include("order_conditions_partitioned.jl")

export order_conditions,
       computed_order,
       stage_order,
       error_constant,
       isconsistent

export check_order_conditions_b,
       check_order_conditions_c,
       check_order_conditions_d,
       satisfies_simplifying_assumption_b,
       satisfies_simplifying_assumption_c,
       satisfies_simplifying_assumption_d,
       solve_simplifying_assumption_b,
       solve_simplifying_assumption_c,
       solve_simplifying_assumption_d

include("symmetry.jl")

export check_symmetry,
       issymmetric

include("symplecticity.jl")

export SymplecticTableau,
       SymplecticConjugateTableau,
       SymplecticPartitionedTableau

export check_symplecticity,
       symplecticity_error,
       issymplectic,
       symplectic_conjugate_coefficients

include("stability.jl")

export StabilityFunction,
       stability_function,
       stability_at_infinity,
       linear_order,
       pade_type,
       isastable,
       islstable,
       isalgebraicallystable,
       algebraic_stability_matrix,
       real_stability_interval,
       imaginary_stability_interval,
       stability_region

include("stabilityplot.jl")

export stabilityplot, stabilityplot!

include("Tableaus.jl")
@reexport using .Tableaus

include("PartitionedTableaus.jl")
@reexport using .PartitionedTableaus

end
