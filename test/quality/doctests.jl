# The doctests of this package, in its docstrings and in the manual under `docs/src`, as the
# `Doctests` job of `CI.yml` runs them.
#
# Documenter evaluates a page's `@meta` block in `Main`, and a `@safetestset` file runs in a module
# of its own, so `RungeKutta` is imported into `Main` first.

using RungeKutta
using Documenter: DocMeta, doctest

@eval Main import RungeKutta

DocMeta.setdocmeta!(RungeKutta, :DocTestSetup, :(using RungeKutta); recursive = true)

doctest(RungeKutta)
