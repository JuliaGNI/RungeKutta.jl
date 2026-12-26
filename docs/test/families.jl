# The tests of the generator of the family pages, docs/families.jl. Run them alone with
# `julia --project=docs docs/test/families.jl`; docs/make.jl includes this file before it
# writes the pages.

using Test
using RungeKutta

isdefined(Main, :SymbolicTableaus) ||
    include(joinpath(@__DIR__, "..", "SymbolicTableaus.jl"))
isdefined(Main, :FamilyPages) || include(joinpath(@__DIR__, "..", "families.jl"))

@testset "Family pages" begin
    FP = Main.FamilyPages
    symtype = Main.SymbolicTableaus.symtype
    QQ = Rational{BigInt}

    # --- helpers -----------------------------------------------------------------------

    # the message of the error that `f()` throws, or "" where it throws none
    function errmsg(f)
        try
            f()
        catch err
            return sprint(showerror, err)
        end
        return ""
    end

    # the text of the section headed by `label`, up to the next section
    function section(text, label)
        start = findfirst("## [`$label`](@id ", text)
        @assert start !== nothing "no section $label"
        rest = text[first(start):end]
        stop = findnext("\n## ", rest, 2)
        return stop === nothing ? rest : rest[1:first(stop)]
    end

    # the cells of the table rows of `text` whose first cell is `cell`
    function rows(text, cell)
        [strip.(split(strip(line), "|")[2:(end - 1)])
         for line in split(text, '\n') if startswith(line, "| $cell |")]
    end

    # the cells after the method cell of the one row of the entry `(f, s)` on `text`
    function cells(text, f, s)
        rs = rows(text, FP.method_cell(f, s))
        @assert length(rs) == 1
        return rs[1][2:end]
    end

    # the constructor names in the first cells of the table rows of `text`
    function linked_names(text)
        names = String[]
        for line in split(text, '\n')
            startswith(line, "| [`") || continue
            first_cell = split(line, "|")[2]
            append!(names, [m[1] for m in eachmatch(r"\[`([^`]+)`\]\(@ref\)", first_cell)])
        end
        return names
    end

    constructor(name) = isdefined(RungeKutta.Tableaus, Symbol(name)) ?
                        getfield(RungeKutta.Tableaus, Symbol(name)) :
                        getfield(RungeKutta.PartitionedTableaus, Symbol(name))

    exported = FP.exported_constructors()
    exported_functions = Set(getfield(m, n) for (m, n) in exported)
    exported_names = Set(string(n) for (_, n) in exported)

    # the records agree as the cross-check against Float64 requires
    function agree(a, b)
        keys(a) == keys(b) || return false
        for k in keys(a)
            k in (:name, :arithmetic) && continue
            x, y = a[k], b[k]
            if k in (:errconst, :interval)
                (isinf(x) && isinf(y)) || isapprox(Float64(x), Float64(y); rtol = 1e-10) ||
                    return false
            elseif k === :rinf
                (isinf(x) && isinf(y) && sign(x) == sign(y)) ||
                    abs(Float64(x) - Float64(y)) <= 1e-12 || return false
            else
                x == y || return false
            end
        end
        return true
    end

    all_entries = [(page, fam.f, s) for page in FP.PAGES for fam in page.families
                   for s in FP.entries(fam)]
    single_entries = [(page, f, s) for (page, f, s) in all_entries if !page.pairs]
    pair_entries = [(page, f, s) for (page, f, s) in all_entries if page.pairs]

    @test Set((f, s) for (_, f, s) in single_entries if FP.isdecimal(f, s)) ==
          Set((f, 4)
    for f in (TableauRadauIA, TableauRadauIB, TableauRadauIIA, TableauRadauIIB))

    pagedir = mktempdir()
    paths = FP.write_pages(pagedir)
    text = Dict(basename(p) => read(p, String) for p in paths)
    family_files = [p.file for p in FP.PAGES]
    page_of(f) = only(p.file for p in FP.PAGES if any(fam -> fam.f === f, p.families))
    entry_cells(f, s) = cells(text[page_of(f)], f, s)

    @testset "the pages and their marker" begin
        @test sort(basename.(paths)) ==
              sort(["methods.md", "explicit.md", "diagonally_implicit.md", "implicit.md",
            "gauss.md", "radau1.md", "radau2.md", "lobatto.md", "partitioned.md"])
        @test all(startswith(t, "```@meta\nEditURL = \"../families.jl\"\n```\n")
        for t in values(text))
        @test length(single_entries) == 84
        @test length(pair_entries) == 37
    end

    @testset "coverage" begin
        @test FP.check_coverage(FP.PAGES) === nothing
        @test length(exported) == 64
        @test length(exported_functions) == 43 + 12

        noG = [FP.Page(p.file, p.title, p.intro, p.pairs,
                   [fam for fam in p.families if fam.f !== TableauLobattoIIIḠ])
               for p in FP.PAGES]
        e = try
            FP.check_coverage(noG)
        catch err
            err
        end
        @test e isa ArgumentError
        @test occursin(
            r"^ArgumentError: the exported constructor TableauLobattoIIIḠ is on no family page$",
            sprint(showerror, e))
        e = try
            FP.write_pages(mktempdir(); pages = noG)
        catch err
            err
        end
        @test occursin(
            r"^ArgumentError: the exported constructor TableauLobattoIIIḠ is on no family page$",
            sprint(showerror, e))

        dup = [FP.Page(p.file, p.title, p.intro, p.pairs,
                   p.file == "implicit.md" ? [p.families; FP.Family(TableauRK42)] :
                   p.families)
               for p in FP.PAGES]
        e = try
            FP.check_coverage(dup)
        catch err
            err
        end
        @test occursin(
            r"^ArgumentError: the exported constructor TableauRK42 is on more than one family page$",
            sprint(showerror, e))

        page_names = reduce(vcat, [linked_names(text[f]) for f in family_files])
        @test Set(constructor.(page_names)) == exported_functions
        @test Set(page_names) == exported_names
    end

    @testset "the page of each tableau" begin
        rk416 = rows(text["explicit.md"], FP.method_cell(TableauRK416, nothing))
        @test length(rk416) == 1
        @test occursin("[`TableauRK41`](@ref)", rk416[1][1])
        @test occursin("[`TableauRK4`](@ref)", rk416[1][1])
        @test length(rows(text["explicit.md"], "[`TableauSSPRK2`](@ref)")) == 1
        @test length(rows(text["diagonally_implicit.md"], "[`TableauCrankNicolson`](@ref)")) ==
              1
        @test entry_cells(TableauImplicitEuler, nothing)[1] == "1"
        @test entry_cells(TableauImplicitMidpoint, nothing)[1] == "1"
        @test page_of(TableauImplicitEuler) == "implicit.md"
        @test page_of(TableauImplicitMidpoint) == "implicit.md"
        explicit = [f
                    for f in unique(values(RungeKutta.Tableaus.TableauList))
                    if isexplicit(f())]
        on_page = [first(m.captures)
                   for m in eachmatch(r"^## \[`(\w+)`\]"m, text["explicit.md"])]
        @test on_page == string.(nameof.(explicit))
    end

    @testset "one property table per family page" begin
        for page in FP.PAGES
            t = text[page.file]
            header = FP.table_row(page.pairs ? FP.PAIR_HEADER : FP.METHOD_HEADER)
            @test count(header, t) == 1
            # the rows follow the data order of the page
            first_cells = [strip(split(l, "|")[2])
                           for l in split(t, '\n') if startswith(l, "| [`")]
            @test first_cells ==
                  [FP.method_cell(fam.f, s) for fam in page.families
                   for s in FP.entries(fam)]
            # the table comes before the first section, and no section holds a table row
            @test findfirst(header, t)[1] < findfirst("\n## ", t)[1]
            for fam in page.families, s in FP.entries(fam)

                @test !occursin("\n| ", section(t, FP.label(fam.f, s)))
            end
        end
    end

    @testset "golden rows" begin
        golden = [
            (TableauExplicitMidpoint, nothing,
                "2, 2, 2, 2, 1, B(2) C(1) D(0), yes, ∞, no, no, no, no, no, no, 0.1718, exact"),
            (TableauGauss, 2,
                "2, 4, 4, 4, 2, B(4) C(2) D(2), yes, 1, yes, no, yes, yes, yes, no, 0.004331, BigFloat"),
            (TableauRadauIB, 2,
                "2, 3, 3, 4, 1, B(3) C(1) D(1), yes, 1, yes, no, yes, no, yes, no, 0.01464, BigFloat"),
            (TableauRadauIIA, 3,
                "3, 5, 5, 5, 3, B(5) C(3) D(2), yes, 0, yes, yes, yes, no, no, yes, 0.0009895, BigFloat"),
            (TableauLobattoIII, 2,
                "2, 2, 2, 2, 1, B(2) C(1) D(1), yes, ∞, no, no, no, no, no, no, 0.1863, exact"),
            (TableauLobattoIIIA, 3,
                "3, 4, 4, 4, 3, B(4) C(3) D(1), yes, 1, yes, no, no, yes, no, yes, 0.005705, BigFloat"),
            (TableauLobattoIIIB, 2,
                "2, 2, 2, 2, 0, B(2) C(0) D(2), no, -1, yes, no, no, yes, no, no, 0.09317, exact"),
            (TableauLobattoIIIF, 2,
                "2, 2, 2, 4, 1, B(2) C(1) D(0), yes, 1, yes, no, no, yes, no, no, 0.08333, BigFloat"),
            (TableauCrouzeix, nothing,
                "2, 3, 3, 3, 1, B(4) C(1) D(1), yes, -0.732051, yes, no, yes, no, no, no, 0.127, BigFloat"),
            (TableauKraaijevangerSpijker, nothing,
                "2, 1, 1, 1, 1, B(1) C(1) D(0), yes, 1/2, yes, no, no, no, no, no, 1.5, exact")
        ]
        for (f, s, expected) in golden
            want = strip.(split(expected, ","))
            got = entry_cells(f, s)
            @test length(got) == length(want) == 16
            @test got[[1:14; 16]] == want[[1:14; 16]]
            @test isapprox(parse(Float64, got[15]), parse(Float64, want[15]); rtol = 1e-3)
        end
        # the B count reaches its cap 2s, above s + 2
        @test entry_cells(TableauGauss, 4)[6] == "B(8) C(4) D(4)"
    end

    @testset "stated and computed" begin
        fake = Tableau{QQ}(:Fake, 3, [0 0; 1//2 0], [0, 1], [0, 1//2])
        md = FP.table_markdown([(cell = "`Fake`", label = "Fake",
            record = FP.method_record(fake))])
        row = only(rows(md, "`Fake`"))
        @test row[3] == "3"
        @test row[4] == "2"
        sentence = "The stated order `order(tab)` of `Fake` is 3; the classical order " *
                   "computed from its order conditions is 2."
        @test count(==(sentence), split(md, '\n')) == 1
        @test count(l -> startswith(l, "The stated order"), split(md, '\n')) == 1
        # every stated order equals its classical order, so no page holds the sentence; the
        # linear order of RadauIB(2) is higher, and gives none either
        @test all(!occursin("The stated order", text[f]) for f in family_files)
        @test FP.stated_sentence("TableauRadauIB(2)", FP.entry_record(TableauRadauIB, 2)) ==
              ""
        judging = r"\b(best|better|worse|worst|wrong|incorrect|superior|inferior)\b"i
        @test all(!occursin(judging, t) for t in values(text))
        @test all(occursin("on an autonomous problem", t) for t in values(text))
    end

    @testset "the pointers to the column A𝟙 = c" begin
        # partitioned.md has no column `A𝟙 = c`, so every sentence of the pair introduction and
        # of methods.md that names the column points to a single-tableau family page
        @test !any(occursin("`A𝟙 = c`", h) for h in FP.PAIR_HEADER)
        for intro in (FP.PAIR_INTRO, FP.METHODS_INTRO)
            sentences = split(replace(intro, '\n' => ' '), ". ")
            pointers = filter(x -> occursin("`A𝟙 = c`", x), sentences)
            @test length(pointers) == 1
            @test occursin("single-tableau family page", only(pointers))
        end
        @test occursin("the section of the pair links", FP.PAIR_INTRO)
    end

    @testset "the route" begin
        exact = Set{Tuple{Function, Union{Nothing, Int}}}()
        for f in FP.tableau_list_functions()
            f in (TableauCrouzeix, TableauIRK3, TableauSRK3) || push!(exact, (f, nothing))
        end
        push!(exact, (TableauGauss, 1))
        for f in (TableauLobattoIII, TableauLobattoIIIA, TableauLobattoIIIĀ, TableauLobattoIIIB,
            TableauLobattoIIIB̄, TableauLobattoIIIC, TableauLobattoIIIC̄, TableauLobattoIIID,
            TableauLobattoIIID̄, TableauLobattoIIIE, TableauLobattoIIIĒ)
            push!(exact, (f, 2))
        end
        for (_, f, s) in single_entries
            @test FP.route(f, s) === ((f, s) in exact ? :exact : :BigFloat)
            r = FP.entry_record(f, s)
            @test r.arithmetic == ((f, s) in exact ? "exact" : "BigFloat")
            # element types of the record values
            if (f, s) in exact
                @test r.rinf isa QQ
            else
                @test r.rinf isa BigFloat
            end
            @test r.errconst isa BigFloat
        end
        for (_, f, s) in pair_entries
            r = FP.entry_record(f, s)
            @test r.interval isa BigFloat
            @test r.arithmetic == FP.arithmetic(f == PartitionedTableauGauss && s == 1 ||
                                s == 2 && f in (TableauLobattoIIIAIIIB,
                TableauLobattoIIIBIIIA, TableauLobattoIIIAIIIĀ, TableauLobattoIIIBIIIB̄,
                TableauLobattoIIICIIIC̄, TableauLobattoIIIC̄IIIC, TableauLobattoIIIDIIID̄,
                TableauLobattoIIIEIIIĒ) ? QQ : BigFloat)
        end
    end

    @testset "the default tolerances on the BigFloat route" begin
        for (page, f, s) in all_entries
            FP.route(f, s) === :BigFloat || continue
            r = FP.entry_record(f, s)
            tab = FP.build(f, s, BigFloat)
            # the record equals the record at the default tolerances of every function
            @test r == FP.record(tab)
            # every cell of the row is the one that `rtol = 1e-60` gives
            cells_of = page.pairs ? FP.pair_cells : FP.method_cells
            @test cells_of(r) == cells_of(FP.record(tab; rtol = big"1e-60"))
        end
        # a perturbation of 1e-70 lies above the defaults, 16eps(BigFloat), and below 1e-60:
        # the record of an entry on the BigFloat route sees it
        δ = big"1e-70"
        perturbed = (T, s) -> begin
            g = TableauGauss(T, s)
            T === BigFloat ? Tableau{T}(:Gauss, 2s, g.a .+ δ, g.b, g.c) : g
        end
        @test FP.route(perturbed, 2) === :BigFloat
        r = FP.entry_record(perturbed, 2)
        @test r.arithmetic == "BigFloat"
        @test (r.classical.order, r.stage, r.consistent) == (1, 0, false)
        @test FP.method_record(FP.build(perturbed, 2, BigFloat); rtol = big"1e-60").classical.order ==
              4
    end

    @testset "the tolerance reaches every call" begin
        rtol = big"1e-60"
        δ = big"1e-70"
        g2 = TableauGauss(BigFloat, 2)
        pg2 = Tableau{BigFloat}(:Gauss, 4, g2.a .+ δ, g2.b .+ [δ, -δ], g2.c)
        @test agree(FP.method_record(pg2; rtol), FP.method_record(g2; rtol))
        r = FP.method_record(pg2)
        @test (r.classical.order, r.linear, r.stage) == (1, 1, 0)
        @test (r.B, r.C, r.D) == (1, 0, 0)
        @test (r.consistent, r.symmetric, r.symplectic) == (false, false, false)
        @test isapprox(Float64(r.errconst), 1.4e-70; rtol = 0.05)

        r2 = TableauRadauIIA(BigFloat, 2)
        a = Matrix(r2.a)
        a[2, :] .+= [δ, -δ]
        pr2 = Tableau{BigFloat}(:RadauIIA, 3, a, r2.b, r2.c)
        # the shift moves the zero last row of A - 𝟙bᵀ; the bound of a coefficient of P allows
        # each entry of A - 𝟙bᵀ a change of rtol times its magnitude only, so no rtol below
        # √2 - 1 covers it (#108), and R(∞) and L-stability see it at rtol = 1e-60 too
        r = FP.method_record(pr2; rtol)
        @test isapprox(Float64(r.rinf), 4.0e-70; rtol = 0.05)
        @test !r.lstable
        r = FP.method_record(pr2)
        @test isapprox(Float64(r.rinf), 4.0e-70; rtol = 0.05)
        @test (r.lstable, r.stiffly) == (false, false)

        # det A = 0 by a cancellation among nonzero entries of A: a relative change of a[1, 1]
        # by 1e-70 lies within the bound of the leading coefficient of Q at rtol = 1e-60
        ac = BigFloat[1//2 1//4; 1//4 1//8]
        bc = BigFloat[1 // 2, 1 // 2]
        c0 = Tableau{BigFloat}(:cancel, 1, ac, bc, vec(sum(ac; dims = 2)))
        ac1 = copy(ac)
        ac1[1, 1] *= 1 + δ
        c1 = Tableau{BigFloat}(:cancel, 1, ac1, bc, c0.c)
        @test agree(FP.method_record(c1; rtol), FP.method_record(c0; rtol))
        @test FP.method_record(c1; rtol).rinf == Inf
        @test isapprox(Float64(FP.method_record(c1).rinf), -1.0e70; rtol = 0.05)

        # a relative change of a[1, 1] of Radau IIA(2) by -1e-70: A- and L-stability turn on it
        # at the default tolerance, and not at rtol = 1e-60
        a1 = Matrix(r2.a)
        a1[1, 1] *= 1 - δ
        qr2 = Tableau{BigFloat}(:RadauIIA, 3, a1, r2.b, r2.c)
        @test agree(FP.method_record(qr2; rtol), FP.method_record(r2; rtol))
        r = FP.method_record(qr2; rtol)
        @test (r.astable, r.lstable) == (true, true)
        r = FP.method_record(qr2)
        @test (r.astable, r.lstable) == (false, false)

        g1p = Tableau{BigFloat}(:g1p, 2, [1 / 2 - δ;;], [1], [1 / 2])
        g1 = Tableau{BigFloat}(:g1p, 2, [big(1) / 2;;], [1], [1 / 2])
        @test agree(FP.method_record(g1p; rtol), FP.method_record(g1; rtol))
        r = FP.method_record(g1p; rtol)
        @test (r.astable, r.algstable) == (true, true)
        r = FP.method_record(g1p)
        @test (r.astable, r.algstable) == (false, false)

        p = FP.pair_record(PartitionedTableau(pg2); rtol)
        @test (p.classical.order, p.classical.q.order, p.classical.p.order) == (4, 4, 4)
        @test (p.symmetric, p.symplectic) == (true, true)
        p = FP.pair_record(PartitionedTableau(pg2))
        @test (p.classical.order, p.classical.q.order, p.classical.p.order) == (1, 1, 1)
        @test (p.symmetric, p.symplectic) == (false, false)
        gb = Tableau{BigFloat}(:Gauss, 4, g2.a, g2.b .* (1 + δ), g2.c)
        @test FP.pair_record(PartitionedTableau(gb); rtol).interval == Inf
        @test FP.pair_record(PartitionedTableau(gb)).interval == 0

        # the upper side of the threshold
        g55 = Tableau{BigFloat}(:Gauss, 4, g2.a .+ big"1e-55", g2.b, g2.c)
        @test FP.method_record(g55; rtol).classical.order == 1
    end

    @testset "the cross-check against Float64" begin
        for (_, f, s) in all_entries
            r64 = FP.record(FP.build(f, s, Float64))
            @test r64.arithmetic == "Float64"
            @test r64 isa NamedTuple &&
                  (haskey(r64, :interval) ? r64.interval isa Float64 :
                   r64.rinf isa Float64)
            @test agree(FP.entry_record(f, s), r64)
        end
        # an exact-route entry also agrees with its BigFloat tableau at the default tolerances
        for (_, f, s) in all_entries
            FP.route(f, s) === :exact || continue
            @test agree(FP.entry_record(f, s), FP.record(FP.build(f, s, BigFloat)))
        end
    end

    @testset "the tableaus" begin
        maxerr(st, bt) = maximum(abs(FP.sym_to_big(x) - y)
        for (x, y) in zip([vec(st.a); st.b; st.c], [vec(bt.a); bt.b; bt.c]))
        for (_, f, s) in single_entries
            FP.isdecimal(f, s) && continue
            st = FP.sym_tableau(f, s)
            @test eltype(st.a) == symtype()
            @test maxerr(st, FP.build(f, s, BigFloat)) <= big"1e-60"
        end
        lookup = FP.single_lookup(FP.PAGES)
        for (_, f, s) in pair_entries
            pt = FP.build(f, s, BigFloat)
            for t in (pt.q, pt.p)
                g = lookup[(t.name, s)]
                FP.isdecimal(g, s) && continue
                @test maxerr(FP.sym_tableau(g, s), t) <= big"1e-60"
            end
        end
        @test occursin("\nRunge-Kutta Tableau LobattoIIIF(3) with 3 stages and order 4:\n",
            text["lobatto.md"])
        # the heading of a symbolic tableau is printed as raw text (matching src/tableau.jl), not passed through Markdown.parse
        gsym = FP.sym_tableau(TableauGauss, 2)
        underscored = Tableau{symtype()}(:my_tab_name, gsym.o, gsym.a, gsym.b, gsym.c)
        @test startswith(repr("text/markdown", underscored),
            "Runge-Kutta Tableau my_tab_name with 2 stages and order 4:\n```math\n")

        mathblock(t) = [m.match for m in eachmatch(r"```math\n.*?```"s, t)]
        sec = section(text["radau2.md"], "TableauRadauIIA(4)")
        @test mathblock(sec) == mathblock(repr("text/markdown", TableauRadauIIA(4)))
        @test occursin(FP.DECIMAL_SENTENCE, sec)
        for (page, f, s) in all_entries
            sec = section(text[page.file], FP.label(f, s))
            @test length(mathblock(sec)) == (page.pairs ? 2 : 1)
            @test count("```@example", sec) == (page.pairs ? 0 : 1)
        end
        # a pair section links to the sections of q and p and shows their tableaus, in this order
        for (page, f, s) in pair_entries
            pt = FP.build(f, s, Float64)
            fq, fp = lookup[(pt.q.name, s)], lookup[(pt.p.name, s)]
            sec = section(text[page.file], FP.label(f, s))
            @test occursin(
                "The tableaus `q` and `p` of this pair are " *
                "[`$(FP.label(fq, s))`](@ref $(FP.anchor(fq, s))) and " *
                "[`$(FP.label(fp, s))`](@ref $(FP.anchor(fp, s))).",
                sec)
            @test mathblock(sec) ==
                  [mathblock(FP.tableau_markdown(fq, s));
                   mathblock(FP.tableau_markdown(fp, s))]
        end
        @test occursin(
            "[`TableauLobattoIIIA(2)`](@ref family-TableauLobattoIIIA-2) and " *
            "[`TableauLobattoIIIB(2)`](@ref family-TableauLobattoIIIB-2).",
            section(text["partitioned.md"], "TableauLobattoIIIAIIIB(2)"))
    end

    @testset "the plot call" begin
        plotline(sec) = only(l for l in split(sec, '\n') if occursin("stabilityplot(", l))
        @test plotline(section(text["lobatto.md"], "TableauLobattoIIIA(3)")) ==
              "fig = stabilityplot(TableauLobattoIIIA(3); axis = (; aspect = DataAspect()))"
        @test plotline(section(text["explicit.md"], "TableauRK416")) ==
              "fig = stabilityplot(TableauRK416(); axis = (; aspect = DataAspect()))"
        @test !occursin("stabilityplot(", text["partitioned.md"])
        @test !occursin("R(∞)", text["partitioned.md"])
        sec = section(text["lobatto.md"], "TableauLobattoIIIA(3)")
        @test occursin("\nsave(\"family-lobatto-TableauLobattoIIIA-3.png\", fig) # hide\n", sec)
        @test occursin("](family-lobatto-TableauLobattoIIIA-3.png)", sec)
    end

    @testset "pairs" begin
        golden = [
            (TableauLobattoIIIAIIIB, 2, "2, 2, 2, 2, 2, yes, yes, exact"),
            (TableauLobattoIIICIIIC̄, 2, "2, 2, 2, 2, 1.23607, no, yes, exact"),
            (PartitionedTableauGauss, 1, "2, 2, 2, 2, ∞, yes, yes, exact"),
            # the interval is 3.1127176…, so "%.6g" writes 3.11272
            (TableauLobattoIIIFIIIF̄, 4, "6, 6, 6, 6, 3.11272, yes, yes, BigFloat")
        ]
        for (f, s, expected) in golden
            got = entry_cells(f, s)
            @test got[1] == string(s)
            @test got[2:end] == strip.(split(expected, ","))
        end
        mh = FP.pair_record(PartitionedTableau(:MH, TableauExplicitMidpoint(QQ), TableauHeun2(QQ)))
        @test (mh.classical.order, mh.classical.q.order, mh.classical.p.order) == (1, 2, 2)
        # a pair needs two tableaus with the same number of stages: the explicit midpoint rule
        # with a third stage of zero weight has order 2, Heun's three-stage tableau order 3
        mid3 = Tableau{QQ}(:mid3, 2, [0 0 0; 1//2 0 0; 0 0 0], [0, 1, 0], [0, 1//2, 0])
        @test computed_order(mid3).order == 2
        hm = FP.pair_record(PartitionedTableau(:HM, TableauHeun3(QQ), mid3))
        @test (hm.classical.q.order, hm.classical.p.order) == (3, 2)
        # the cells of the pair, its order, the order of q and the order of p
        @test FP.pair_cells(mh)[3:5] == ["1", "2", "2"]
        @test FP.pair_cells(hm)[4:5] == ["3", "2"]
    end

    @testset "methods.md" begin
        m = text["methods.md"]
        names = linked_names(m)
        @test Set(names) == exported_names
        @test Set(constructor.(names)) == exported_functions
        rk416 = only(rows(m, FP.method_cell(TableauRK416, nothing)))
        @test occursin("[`TableauRK41`](@ref)", rk416[1]) &&
              occursin("[`TableauRK4`](@ref)", rk416[1])
        @test only(rows(m, "[`TableauLobattoIIIF`](@ref)"))[2:5] ==
              ["2, 3, 4", "2, 4, 6", "2, 4, 6", "4, 6, 8"]
        @test only(rows(m, "[`TableauKraaijevangerSpijker`](@ref)"))[3] == "1"
        @test only(rows(m, "[`TableauImplicitMidpoint`](@ref)"))[2] == "1"
        @test length(rows(m, "[`TableauSSPRK2`](@ref)")) == 1
        for page in FP.PAGES, fam in page.families

            cell = isempty(fam.stages) ? FP.method_cell(fam.f, nothing) :
                   "[`$(nameof(fam.f))`](@ref)"
            row = only(rows(m, cell))
            page_cells = [cells(text[page.file], fam.f, s) for s in FP.entries(fam)]
            columns = page.pairs ? (1:3) : (1:4)
            @test row[2:end] == [join((c[k] for c in page_cells), ", ") for k in columns]
        end
    end

    @testset "the cells and guards that the pages do not reach" begin
        @test FP.classical_cell((
            order = 10, route = :simplifying_assumptions, exact = false)) ==
              "≥ 10 (B, C, D)"
        @test FP.classical_cell((
            order = 12, route = :simplifying_assumptions, exact = true)) ==
              "12 (B, C, D)"
        @test FP.classical_cell((order = 4, route = :trees, exact = true)) == "4"
        @test FP.stated_sentence("X", (stated = 12,
            classical = (order = 10, route = :trees, exact = false))) ==
              "The stated order `order(tab)` of `X` is 12; the classical order computed " *
              "from its order conditions is at least 10.\n"
        @test FP.number_cell(-big(1) // 0) == "-∞"
        @test FP.number_cell(big(1) // 0) == "∞"
        @test FP.number_cell(-Inf) == "-∞"
        @test FP.number_cell(-0.0) == "0"
        @test FP.number_cell(-big(1) // 2) == "-1/2"
        @test FP.number_cell(big"1e400") == "∞"
        @test FP.number_cell(-big"1e400") == "-∞"
        @test FP.errconst_cell(big"0.004331234") == "0.004331"
        @test FP.errconst_cell(1.5) == "1.5"
        @test FP.errconst_cell(big"1e400") == "∞"
        @test FP.errconst_cell(big"0.0") == "0"
        # the stiffly-accurate test defaults to 16eps(T) for a floating-point T
        sa = Tableau{Float64}(:sa, 1, [0.0 0.0; 0.5 0.5+2eps()], [0.5, 0.5], [0.0, 1.0])
        @test FP.isstifflyaccurate(sa)
        @test !FP.isstifflyaccurate(sa; atol = 0, rtol = 0)
        @test !FP.isstifflyaccurate(Tableau{QQ}(:sa, 1, [0 0; 1//2 1//2 + 1//10^30],
            [1//2, 1//2], [0, 1]))
        @test FP.slug("TableauLobattoIIIB̄IIIḠ") == "TableauLobattoIIIBbarIIIGbar"
        @test occursin(r"^ArgumentError: no ASCII slug for Tableauα$",
            errmsg(() -> FP.slug("Tableauα")))

        # the built tableau must have the stages of its entry
        @test occursin(r"^ArgumentError: .*\(2\) has 3 stages, not 2$",
            errmsg(() -> FP.entry_record((T, s) -> TableauGauss(T, s + 1), 2)))
        # a function of TableauList with irrational coefficients needs them written out
        gauss2(T = Float64) = TableauGauss(T, 2)
        @test occursin(r"^ArgumentError: no exact coefficients of .*gauss2.* are given$",
            errmsg(() -> FP.sym_tableau(gauss2, nothing)))
        # a SymPy tableau that differs from its constructor is refused
        radau = (T, s) -> TableauRadauIA(T, s)
        FP.FAMILY_COEFFICIENTS[radau] = FP.FAMILY_COEFFICIENTS[TableauRadauIIA]
        @test occursin(
            r"^ArgumentError: a coefficient of .*\(2\) differs from the constructor$",
            errmsg(() -> FP.sym_tableau(radau, 2)))
        delete!(FP.FAMILY_COEFFICIENTS, radau)
        # the bound of that check is 1e-60: a coefficient off by 1e-50 is refused
        gauss = (T, s) -> TableauGauss(T, s)
        FP.FAMILY_COEFFICIENTS[gauss] = (S, s) -> begin
            a, b, c = FP.FAMILY_COEFFICIENTS[TableauGauss](S, s)
            (a .+ FP.Sym(1) / FP.Sym(10)^50, b, c)
        end
        @test occursin(
            r"^ArgumentError: a coefficient of .*\(2\) differs from the constructor$",
            errmsg(() -> FP.sym_tableau(gauss, 2)))
        delete!(FP.FAMILY_COEFFICIENTS, gauss)

        # the decimal tableaus are the four Radau tableaus with four stages
        decimal = [(f, s)
                   for (page, f, s) in single_entries
                   if occursin(FP.DECIMAL_SENTENCE, section(text[page.file], FP.label(f, s)))]
        @test Set(decimal) == Set((f, 4)
        for f in (TableauRadauIA, TableauRadauIB,
            TableauRadauIIA, TableauRadauIIB))
    end

    @testset "stale pages" begin
        dir = mktempdir()
        write(joinpath(dir, "gauss.md"), "# Gauss\n")
        e = try
            FP.write_pages(dir)
        catch err
            err
        end
        @test occursin(
            r"^ArgumentError: .*gauss\.md exists and is not a page generated by docs/families\.jl; remove it$",
            sprint(showerror, e))
        @test readdir(dir) == ["gauss.md"]
        write(joinpath(dir, "gauss.md"), FP.MARKER * "\n# old\n")
        FP.write_pages(dir)
        @test read(joinpath(dir, "gauss.md"), String) == text["gauss.md"]
        @test length(readdir(dir)) == 9

        file = joinpath(mktempdir(), "file.md")
        write(file, "x")
        e = try
            FP.write_pages(file)
        catch err
            err
        end
        @test occursin(r"^ArgumentError: .*file\.md is not a directory$", sprint(showerror, e))

        # a directory in the place of a page is no generated page either
        dir = mktempdir()
        mkdir(joinpath(dir, "lobatto.md"))
        @test occursin(
            r"^ArgumentError: .*lobatto\.md exists and is not a page generated by docs/families\.jl; remove it$",
            errmsg(() -> FP.write_pages(dir)))
        @test readdir(dir) == ["lobatto.md"]
    end
end
