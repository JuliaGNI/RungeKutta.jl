module Tableaus

import GeometricBase
import GeometricBase: description, reference
import GeometricBase.Utils: @big

using QuadratureRules: gauss_legendre_nodes, gauss_legendre_weights,
                       lobatto_legendre_nodes, lobatto_legendre_weights,
                       radau_legendre_nodes, radau_legendre_weights

using ..RungeKutta
using ..RungeKutta: _nullvector

export description, reference

"""
```julia
_at_working_precision(f)
```

Calls `f()` with the `BigFloat` precision set to `2p`, twice the caller's precision `p`, and
rounds each entry of each array of the tuple that `f` returns once to `p`, to nearest, whatever
the caller's `BigFloat` rounding mode. The Gauss, Radau and Lobatto constructors compute their
coefficients, nodes and weights in `f`: computed at `p`, these lose many bits, and the working
precision `2p` keeps `p` bits of margin for that loss. The caller's precision holds again on
return and on an exception.
"""
function _at_working_precision(f)
    p = precision(BigFloat)
    results = setprecision(BigFloat, 2p) do
        f()
    end
    map(x -> BigFloat.(x, RoundNearest; precision = p), results)
end

include("tableaus/dirk.jl")

export TableauCrankNicolson,
       TableauCrouzeix,
       TableauKraaijevangerSpijker,
       TableauQinZhang

include("tableaus/erk.jl")

export TableauExplicitEuler, TableauForwardEuler,
       TableauExplicitMidpoint,
       TableauHeun2, TableauRK21,
       TableauHeun3,
       TableauRalston2,
       TableauRalston3,
       TableauRunge, TableauRunge2, TableauRK22,
       TableauKutta, TableauKutta3, TableauRK32,
       TableauRK31,
       TableauRK416, TableauRK41, TableauRK4,
       TableauRK42,
       TableauRK438,
       TableauRK5,
       TableauSSPRK2,
       TableauSSPRK3

include("tableaus/firk.jl")

export TableauImplicitEuler, TableauBackwardEuler,
       TableauImplicitMidpoint,
       TableauIRK3,
       TableauSRK3

include("tableaus/gauss.jl")

export TableauGauss

include("tableaus/lobatto.jl")

export TableauLobattoIII,
       TableauLobattoIIIA,
       TableauLobattoIIIĀ,
       TableauLobattoIIIB,
       TableauLobattoIIIB̄,
       TableauLobattoIIIC,
       TableauLobattoIIIC̄,
       TableauLobattoIIID,
       TableauLobattoIIID̄,
       TableauLobattoIIIE,
       TableauLobattoIIIĒ,
       TableauLobattoIIIF,
       TableauLobattoIIIF̄,
       TableauLobattoIIIG,
       TableauLobattoIIIḠ

include("tableaus/radau.jl")

export TableauRadauIA, TableauRadauIIA,
       TableauRadauIB, TableauRadauIIB

TableauList = (
    # explicit
    forward_euler = TableauForwardEuler,
    explicit_euler = TableauExplicitEuler,
    explicit_midpoint = TableauExplicitMidpoint,
    heun2 = TableauHeun2,
    heun3 = TableauHeun3,
    ralston2 = TableauRalston2,
    ralston3 = TableauRalston3,
    runge = TableauRunge,
    runge2 = TableauRunge2,
    kutta = TableauKutta,
    kutta3 = TableauKutta3,
    rk21 = TableauRK21,
    rk22 = TableauRK22,
    rk31 = TableauRK31,
    rk32 = TableauRK32,
    rk4 = TableauRK4,
    rk41 = TableauRK41,
    rk416 = TableauRK416,
    rk42 = TableauRK42,
    rk438 = TableauRK438,
    rk5 = TableauRK5,
    ssprk2 = TableauSSPRK2,
    ssprk3 = TableauSSPRK3,
    # dirk
    crank_nicolson = TableauCrankNicolson,
    crouzeix = TableauCrouzeix,
    kraaijevanger_spijker = TableauKraaijevangerSpijker,
    qin_zhang = TableauQinZhang,
    # firk
    backward_euler = TableauBackwardEuler,
    implicit_euler = TableauImplicitEuler,
    implicit_midpoint = TableauImplicitMidpoint,
    irk3 = TableauIRK3,
    srk3 = TableauSRK3
)

export TableauList

end
