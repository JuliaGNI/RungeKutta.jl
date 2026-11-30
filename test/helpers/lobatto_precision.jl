# The precision check of the Lobatto constructors that test/tableaus/lobatto.jl and
# lobatto_bigfloat.jl share. Each file includes this one after `using RungeKutta` and `using Test`,
# so the names of RungeKutta and Test resolve in the file's module, and calls it before any other
# constructor call.

# The caller's precision holds after a call and after the error for one stage, at the global
# precision. This testset runs before any other constructor call of the including file and stops
# at its first failure: a constructor that leaves the precision raised would make every later call
# slower.
function _test_lobatto_precision()
    @testset failfast=true "$(rpad("BigFloat precision of the Lobatto constructors",80))" begin
        for f in (TableauLobattoIII, TableauLobattoIIIA, TableauLobattoIIIĀ, TableauLobattoIIIB,
            TableauLobattoIIIB̄, TableauLobattoIIIC, TableauLobattoIIIC̄, TableauLobattoIIID,
            TableauLobattoIIID̄, TableauLobattoIIIE, TableauLobattoIIIĒ, TableauLobattoIIIF,
            TableauLobattoIIIF̄, TableauLobattoIIIG, TableauLobattoIIIḠ)
            p = precision(BigFloat)
            f(BigFloat, 2)
            @test precision(BigFloat) == p
            # ast-grep-ignore: test-throws-bare-type
            @test_throws ErrorException f(BigFloat, 1)
            @test_throws r"^Lobatto \S+ coefficients for one stage are not defined\.$" f(BigFloat, 1)
            @test precision(BigFloat) == p
        end
    end
end
