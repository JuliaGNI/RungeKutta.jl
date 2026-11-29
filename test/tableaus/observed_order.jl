using RungeKutta
using Test

using LinearAlgebra: istril

include("../helpers/registry.jl")

# The observed order of every single tableau of the registry on a nonlinear non-autonomous
# system, integrated in BigFloat on [0, 1] with N steps of size h = 1/N. The problem
#
#     y' = f(t, y) = g(y) + y*'(t) - g(y*(t)),    g(y) = (y₁y₂ - y₂², -y₁²/4 + sin y₂),
#
# has the exact solution y*(t) = (2 + sin t, e^(-t/2) cos t). It is a system, not a scalar
# equation: on a scalar problem, distinct trees of order 5 or more share an elementary
# differential, and an order condition of such a tree could fail unseen.

@test precision(BigFloat) == 256

exact_solution(t) = [2 + sin(t), exp(-t / 2) * cos(t)]
exact_derivative(t) = [cos(t), -exp(-t / 2) * (cos(t) / 2 + sin(t))]
nonlinearity(y) = [y[1] * y[2] - y[2]^2, -y[1]^2 / 4 + sin(y[2])]
rhs(t, y) = nonlinearity(y) .+ exact_derivative(t) .- nonlinearity(exact_solution(t))

# The same problem with t as a third state, τ' = 1, so that the stored nodes c are never read.
autonomous_rhs(z) = vcat(rhs(z[3], z[1:2]), one(eltype(z)))

const MAXSWEEPS = 500

# The stages K of one step, where `F(i, Δ)` is the right-hand side at the stage i with the state
# increment Δ = h Σⱼ aᵢⱼ Kⱼ. A strictly lower triangular `a` gives the stages in order. Otherwise
# fixed-point sweeps run from Kᵢ = K0, the right-hand side at the start of the step, until
# max|ΔK| ≤ 8 eps(BigFloat) max|K|; a sweep count above MAXSWEEPS, or stages above 1e30, throw
# an error rather than return stages that have not converged.
function stages(F, K0, a, h, s)
    if istril(a, -1)
        K = Vector{Vector{BigFloat}}(undef, s)
        for i in 1:s
            K[i] = F(i, h * sum((a[i, j] * K[j] for j in 1:(i - 1)); init = zero(K0)))
        end
        return K
    end
    K = [K0 for _ in 1:s]
    for _ in 1:MAXSWEEPS
        Knew = [F(i, h * sum(a[i, j] * K[j] for j in 1:s)) for i in 1:s]
        δ = maximum(i -> maximum(abs.(Knew[i] .- K[i])), 1:s)
        κ = maximum(i -> maximum(abs.(Knew[i])), 1:s)
        K = Knew
        δ <= 8 * eps(BigFloat) * κ && return K
        # The stages of this problem are of order 1. A diverging iteration stops here, before
        # `sin` of a huge argument makes each sweep slow.
        κ <= 1e30 || error("the fixed-point sweeps of the stages diverge")
    end
    error("the stages did not converge in $MAXSWEEPS fixed-point sweeps")
end

# The max-norm of the error y(1) - y*(1) of N steps of `tab`, on the autonomised problem where
# `autonomous` is true and on the problem as given otherwise.
function global_error(tab::Tableau{BigFloat}, N, autonomous)
    a, b, c, s = tab.a, tab.b, tab.c, tab.s
    h = one(BigFloat) / N
    t = zero(BigFloat)
    y = autonomous ? vcat(exact_solution(t), t) : exact_solution(t)
    for n in 1:N
        K = let y0 = y, t0 = t
            if autonomous
                stages((i, Δ) -> autonomous_rhs(y0 .+ Δ), autonomous_rhs(y0), a, h, s)
            else
                stages((i, Δ) -> rhs(t0 + c[i] * h, y0 .+ Δ), rhs(t0, y0), a, h, s)
            end
        end
        y = y .+ h .* sum(b[i] .* K[i] for i in 1:s)
        t = n * h
    end
    return maximum(abs.(y[1:2] .- exact_solution(one(BigFloat))))
end

# the least-squares slope of log(error) over log(1/N)
function fitted_slope(Ns, errors)
    x = log.(1 ./ BigFloat.(Ns))
    y = log.(errors)
    x̄, ȳ = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- x̄) .* (y .- ȳ)) / sum((x .- x̄) .^ 2)
end

# the slope between two consecutive numbers of steps
pair_slope(N1, N2, e1, e2) = log(e1 / e2) / log(BigFloat(N2) / N1)

# The numbers of steps of each tableau, in the asymptotic range: every error is at least 1e-50,
# far above round-off, and the slope of each consecutive pair is within 0.1 of the fit. They are
# measured per tableau. Most tableaus reach that range at N = 16. The explicit trapezoidal rule
# (Heun2, SSPRK2, and Lobatto III and IIIC̄ with two stages) reaches it at N = 32. Two slopes rise
# from below: Kraaijevanger–Spijker reaches the range at N = 64 (0.89 between N = 24 and 32, 0.97
# between 64 and 96), and RK42 at N = 128 (3.66 between N = 24 and 32, 3.95 between 128 and 192).
const STEPS = Dict{String, Vector{Int}}(
    "TableauHeun2" => [32, 48, 64, 96],
    "TableauSSPRK2" => [32, 48, 64, 96],
    "TableauLobattoIII(2)" => [32, 48, 64, 96],
    "TableauLobattoIIIC̄(2)" => [32, 48, 64, 96],
    "TableauKraaijevangerSpijker" => [64, 96, 128, 192],
    "TableauRK42" => [128, 192, 256, 384])
steps(c::Case) = get(STEPS, label(c), [16, 20, 24, 32])

@testset "$(rpad("Observed order of the tabulated tableaus",80))" begin
    @test issubset(keys(STEPS), label.(SINGLES))
    # Kraaijevanger–Spijker has a₂₂ = 2, and with h = 1/2 the fixed-point sweeps diverge.
    @test_throws "diverge" global_error(TableauKraaijevangerSpijker(BigFloat), 2, false)
    for c in SINGLES
        tab = build(c, BigFloat)
        p = computed_order(build(c, Float64)).order
        Ns = steps(c)
        errors = [global_error(tab, N, c in INCONSISTENT) for N in Ns]
        slope = fitted_slope(Ns, errors)
        @test all(errors .>= big"1e-50")
        @test all(abs(pair_slope(Ns[i], Ns[i + 1], errors[i], errors[i + 1]) - slope) <=
                  0.1
        for i in 1:(length(Ns) - 1))
        @test abs(slope - p) <= 0.2
    end
end
