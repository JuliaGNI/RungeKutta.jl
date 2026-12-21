using ExplicitImports
using RungeKutta
using Test

test_explicit_imports(
    RungeKutta;
    # `@big` is imported in RungeKutta for the submodule Tableaus, which reaches it through
    # its parent (`using ..RungeKutta: @big`); ExplicitImports calls it stale (KNOWN_ISSUES.md, K2).
    no_stale_explicit_imports = (; ignore = (Symbol("@big"),))
)

# Load the Makie extension after checking `RungeKutta` alone so `RungeKutta`'s checks do not
# inherit the extension's ignore lists.
using CairoMakie

# Each name in an ignore tuple carries its owner in a comment.
const MAKIE_EXT_NON_OWNER_QUALIFIED = (
    :add_input!,  # ComputePipeline (reached through Makie)
)
const MAKIE_EXT_NON_PUBLIC_QUALIFIED = (
    :add_input!,           # ComputePipeline (reached through Makie)
    :update_boundingbox!  # Makie
)

const MAKIE_EXT = Base.get_extension(RungeKutta, :RungeKuttaMakieExt)
@test MAKIE_EXT isa Module

test_explicit_imports(
    MAKIE_EXT;
    all_qualified_accesses_via_owners = (; ignore = MAKIE_EXT_NON_OWNER_QUALIFIED),
    all_qualified_accesses_are_public = (; ignore = MAKIE_EXT_NON_PUBLIC_QUALIFIED)
)
