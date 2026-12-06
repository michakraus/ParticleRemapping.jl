using Test

module NotesSyncScript
include(joinpath(@__DIR__, "..", "..", "scripts", "check_notes_sync.jl"))
end
const NS = NotesSyncScript

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const DOCS_DIR = joinpath(REPO_ROOT, "docs", "src")
const REFS_BIB = joinpath(DOCS_DIR, "refs.bib")
const KNOWN_ISSUES_MD = joinpath(REPO_ROOT, "KNOWN_ISSUES.md")
const VERIF_KNOWN_ISSUES_MD = joinpath(DOCS_DIR, "verification", "known_issues.md")
const MAKE_JL = joinpath(REPO_ROOT, "docs", "make.jl")

const EXISTING_BIB_KEYS = (
    "Low:1958",
    "Kraus:2017gempic",
    "BottinoSonnendrucker:2015",
    "SquireQinTang:2012",
    "EvstatievShadwick:2013",
    "MarsdenWest:2001",
    "HairerLubichWanner:2006",
    "Kraus:2017",
    "Moser:1965",
    "KochLubich:2007",
    "EinkemmerLubich:2018",
    "CerutiKuschLubich:2022",
    "Villani:2009"
)

const VERIFIED_NEW_RECORDS = (
    "BirdsallLangdon:2004" => (;
        year = "2004",
        doi = "10.1201/9781315275048",
        isbn = "978-0-7503-1025-3",
        author = "Birdsall",
        title = "Plasma Physics via Computer Simulation"
    ),
    "HockneyEastwood:1988" => (;
        year = "1988",
        doi = "10.1201/9781439822050",
        isbn = "978-0-85274-392-8",
        author = "Hockney",
        title = "Computer Simulation Using Particles"
    ),
    "Brenier:1991" => (;
        year = "1991",
        doi = "10.1002/cpa.3160440402",
        isbn = nothing,
        author = "Brenier",
        title = "Polar factorization and monotone rearrangement"
    ),
    "Rosenblatt:1952" => (;
        year = "1952",
        doi = "10.1214/aoms/1177729394",
        isbn = nothing,
        author = "Rosenblatt",
        title = "Remarks on a Multivariate Transformation"
    ),
    "Knothe:1957" => (;
        year = "1957",
        doi = "10.1307/mmj/1028990175",
        isbn = nothing,
        author = "Knothe",
        title = "Contributions to the theory of convex bodies"
    ),
    "Csiszar:1975" => (;
        year = "1975",
        doi = "10.1214/aop/1176996454",
        isbn = nothing,
        author = "Csisz",
        title = "Divergence Geometry of Probability Distributions"
    ),
    "NocedalWright:2006" => (;
        year = "2006",
        doi = "10.1007/978-0-387-40065-5",
        isbn = "978-0-387-30303-1",
        author = "Nocedal",
        title = "Numerical Optimization"
    ),
    "Corless:1996" => (;
        year = "1996",
        doi = "10.1007/BF02124750",
        isbn = nothing,
        author = "Corless",
        title = "Lambert"
    ),
    "deBoor:2001" => (;
        year = "2001",
        doi = "10.1007/978-1-4612-6333-3",
        isbn = "978-0-387-95366-3",
        author = "de Boor",
        title = "A Practical Guide to Splines"
    ),
    "Marsden:1970" => (;
        year = "1970",
        doi = "10.1016/0021-9045(70)90058-4",
        isbn = nothing,
        author = "Marsden",
        title = "An identity for spline functions"
    ),
    "Wong:2011" => (;
        year = "2011",
        doi = "10.1038/nmeth.1618",
        isbn = nothing,
        author = "Wong",
        title = "Color blindness"
    ),
    "Lapenta:2002" => (;
        year = "2002",
        doi = "10.1006/jcph.2002.7126",
        isbn = nothing,
        author = "Lapenta",
        title = "Particle rezoning for multidimensional kinetic"
    ),
    "WangMillerColella:2011" => (;
        year = "2011",
        doi = "10.1137/100811805",
        isbn = nothing,
        author = "Wang",
        title = "Adaptive Phase-space Remapping"
    ),
    "Faghihi:2020" => (;
        year = "2020",
        doi = "10.1016/j.jcp.2020.109317",
        isbn = nothing,
        author = "Faghihi",
        title = "Moment preserving constrained resampling"
    ),
    "BhatiaDavis:2000" => (;
        year = "2000",
        doi = "10.1080/00029890.2000.12005203",
        isbn = nothing,
        author = "Bhatia",
        title = "A Better Bound on the Variance"
    ),
    "PusztayKnepleyAdams:2022" => (;
        year = "2022",
        doi = "10.1137/21M1454079",
        isbn = nothing,
        author = "Pusztay",
        title = "Conservative Projection Between Finite Element and Particle Bases"
    ),
    "AdamsFinnKnepleyPusztay:2026" => (;
        year = "2026",
        doi = "10.1016/j.cpc.2026.110024",
        isbn = nothing,
        author = "Adams",
        title = "A projection method for particle resampling"
    ),
    "Monaghan:1985" => (;
        year = "1985",
        doi = "10.1016/0021-9991(85)90006-3",
        isbn = nothing,
        author = "Monaghan",
        title = "Extrapolating B-splines for interpolation"
    ),
    "CottetKoumoutsakos:2000" => (;
        year = "2000",
        doi = "10.1017/CBO9780511526442",
        isbn = "978-0-521-62186-3",
        author = "Cottet",
        title = "Vortex Methods: Theory and Practice"
    )
)

const KNOWN_ISSUE_SECTIONS = (
    "Upstream",
    "Remapping",
    "Redistribution",
    "Projection",
    "SlicedRedistribution",
    "Common",
    "Standard test set",
    "Manual"
)

function write_text(path, content; crlf = false)
    mkpath(dirname(path))
    data = crlf ? replace(replace(content, "\r\n" => "\n"), "\n" => "\r\n") : content
    write(path, data)
end

function make_sync_fixture(root;
        bib_extra = "",
        bib_drop_year = false,
        docs_cite = "[Low:1958, Moser:1965](@cite)",
        docs_extra_id = "",
        known_issues_doc_override = nothing,
        proj_tex_cite = "\\citep[p. 12]{Low:1958,\n  Faghihi:2020} and \\citet{Moser:1965} and \\citeauthor{Kraus:2017gempic} (\\citeyear{Low:1958}) \\citep{}",
        proj_tex_fig = "projection-remap.pdf",
        proj_tex_ref = "\\eqref{eq:proj}",
        proj_tex_extra_label = "",
        proj_tex_date = "run of 2026-12-04",
        proj_tex_sync_line = "% sync-check: W900/summary.csv key=sliced variant=positive T=25.0 V=3.0 col=max_v quoted=2.88",
        proj_tex_body_num = "2.88",
        proj_script_comment_out = false,
        crlf = false)
    docs_dir = joinpath(root, "docs", "src")
    scripts_dir = joinpath(root, "scripts")
    notes_dir = joinpath(root, "notes")

    bib = """
    @article{Low:1958,
        author  = {Low, Francis E.},
        title   = {A {L}agrangian formulation},
        year    = {1958},
        journal = {Proc. R. Soc. A},
    }

    @article{Moser:1965,
        author  = {Moser, J{\\"u}rgen},
        title   = {On the volume elements on a manifold},
        year    = {1965},
        journal = {Trans. Amer. Math. Soc.},
        pages   = {286--294},
    }

    @article{Kraus:2017gempic,
        author  = {Kraus, Michael},
        title   = {{GEMPIC}},
        year    = {2017},
        journal = {J. Plasma Phys.},
    }

    @article{Faghihi:2020,
        author  = {Faghihi, D.},
        title   = {Moment preserving constrained resampling},
        $(bib_drop_year ? "" : "year    = {2020},")
        journal = {J. Comput. Phys.},
    }
    $bib_extra
    """
    write_text(joinpath(docs_dir, "refs.bib"), bib; crlf)

    index_md = """
    # [Home](@id home)

    See $docs_cite.
    $docs_extra_id
    """
    write_text(joinpath(docs_dir, "index.md"), index_md; crlf)

    known_root = """
    # Known issues

    ## Upstream

    ### K1 · Example upstream issue

    - **location:** `src/a.jl:1`
    - **problem:** Example.
    - **evidence:** Example.
    - **kind:** upstream
    - **found:** 2026-11-20

    ## Redistribution

    ### K36 · Example redistribution issue

    - **location:** `src/b.jl:2`
    - **problem:** Example.
    - **evidence:** Example.
    - **kind:** defect
    - **found:** 2026-11-29
    """
    write_text(joinpath(root, "KNOWN_ISSUES.md"), known_root; crlf)

    known_doc = something(known_issues_doc_override,
        """
        # [Known issues](@id verification-known-issues)

        ## Upstream

        | ID | Location | Kind | Summary |
        |:--|:--|:--|:--|
        | `K1` | `src/a.jl:1` | `upstream` | Example upstream issue. |

        ## Redistribution

        | ID | Location | Kind | Summary |
        |:--|:--|:--|:--|
        | `K36` | `src/b.jl:2` | `defect` | Example redistribution issue. |
        """)
    write_text(joinpath(docs_dir, "verification", "known_issues.md"), known_doc; crlf)

    csv = """
    # benchmark 2026-12-04 julia 1.13.4 ParticleRemapping 0.1.0 VlasovMethods 0.5.1 subset full
    key,variant,N,T,V,class,outside,max_v,max_v_min,max_v_max,empty_after
    sliced,positive,900,25.0,3.0,pass,0,2.88,2.80,2.95,9
    """
    write_text(joinpath(docs_dir, "assets", "standard", "W900", "summary.csv"), csv; crlf)

    proj_script = """
    savefig(name, fig) = (path = joinpath(dir, "projection-\$name.pdf"); save(path, fig))
    $(proj_script_comment_out ? "# savefig(\"remap\", fig)" : "savefig(\"remap\", fig)")
    """
    write_text(joinpath(scripts_dir, "projection", "make_figures.jl"), proj_script; crlf)
    write_text(joinpath(scripts_dir, "redistribution", "make_figures.jl"),
        "save(out(\"redistribution-remap.pdf\"), fig)\n"; crlf)
    write_text(joinpath(scripts_dir, "remapping", "make_figures.jl"),
        "function savefig(name, f)\n    path = joinpath(OUT, \"remapping-\$name.pdf\")\n    save(path, f)\nend\nsavefig(\"gauge-remap\", f)\n";
        crlf)
    write_text(joinpath(scripts_dir, "sliced", "make_figures.jl"),
        "save_pdf(\"sliced-remap.pdf\", fig)\n"; crlf)

    proj_tex = """
    \\section{Intro}
    \\label{sec:intro}
    Citations: $proj_tex_cite.
    \\begin{equation}\\label{eq:proj} x = 0 \\end{equation}
    $proj_tex_extra_label
    See $proj_tex_ref and Section~\\ref{sec:intro}.
    \\includegraphics[width=\\textwidth]{$proj_tex_fig}
    Benchmark $proj_tex_date.
    $proj_tex_sync_line
    % sync-check: W900/summary.csv key=sliced variant=positive T=25.0 V=3.0 col=max_v_min..max_v_max quoted=2.80--2.95
    The largest speed is $proj_tex_body_num (range 2.80--2.95).
    """
    write_text(
        joinpath(notes_dir, "Hamiltonian-Particle-Projection",
            "Hamiltonian-Particle-Projection.tex"),
        proj_tex; crlf)

    for (dir_name, fig_name) in (
        ("Symplectic-Particle-Redistribution", "redistribution-remap.pdf"),
        ("Hamiltonian-Particle-Remapping", "remapping-gauge-remap.pdf"),
        ("Sliced-Symplectic-Particle-Redistribution", "sliced-remap.pdf")
    )
        tex = """
        \\section{Intro}
        \\label{sec:intro}
        See \\cite{Low:1958} and Section~\\ref{sec:intro}.
        \\includegraphics[width=\\textwidth]{$fig_name}
        Benchmark run of 2026-12-04.
        """
        write_text(joinpath(notes_dir, dir_name, "$dir_name.tex"), tex; crlf)
    end

    (; docs_dir, scripts_dir, notes_dir)
end

@testset "docs/src/refs.bib holds all 32 verified unique entries and fixed Moser:1965 pages" begin
    lf = replace(read(REFS_BIB, String), "\r\n" => "\n")
    crlf = replace(lf, "\n" => "\r\n")
    entries, errors = NS.parse_bib_text(lf)
    entries_crlf, errors_crlf = NS.parse_bib_text(crlf)
    @test isempty(errors)
    @test isempty(errors_crlf)
    @test entries == entries_crlf
    @test length(entries) == 32

    expected_keys = union(Set(EXISTING_BIB_KEYS), Set(first.(VERIFIED_NEW_RECORDS)))
    @test Set(keys(entries)) == expected_keys

    for (k, fields) in entries
        @test !isempty(get(fields, "author", ""))
        @test !isempty(get(fields, "title", ""))
        @test !isempty(get(fields, "year", ""))
    end

    @test entries["Moser:1965"]["pages"] == "286--294"

    for (k, rec) in VERIFIED_NEW_RECORDS
        e = entries[k]
        @test e["year"] == rec.year
        @test e["doi"] == rec.doi
        if rec.isbn !== nothing
            @test get(e, "isbn", "") == rec.isbn
        end
        @test occursin(rec.author, e["author"])
        @test occursin(rec.title, replace(e["title"], r"[{}]" => ""))
    end
end

@testset "docs/src/verification/known_issues.md parity and docs/make.jl wiring" begin
    @test isfile(VERIF_KNOWN_ISSUES_MD)
    known_root = replace(read(KNOWN_ISSUES_MD, String), "\r\n" => "\n")
    known_doc = replace(read(VERIF_KNOWN_ISSUES_MD, String), "\r\n" => "\n")

    @test occursin("# [Known issues](@id verification-known-issues)", known_doc)
    @test !occursin("~/", known_doc)
    @test !occursin("/Users/", known_doc)

    doc_headings = [String(m[1]) for m in eachmatch(r"^##\s+(.+?)\s*$"m, known_doc)]
    @test doc_headings == collect(KNOWN_ISSUE_SECTIONS)

    root_ids = NS.extract_known_issue_root_ids(known_root)
    doc_declared, doc_dups, doc_all = NS.extract_known_issue_doc_ids(known_doc)
    @test isempty(doc_dups)
    @test length(root_ids) >= 59
    @test doc_declared == root_ids
    @test issubset(doc_all, root_ids)
    @test "K36" in root_ids && "K36" in doc_declared
    @test !("K35" in root_ids) && !("K35" in doc_all)

    make_text = replace(read(MAKE_JL, String), "\r\n" => "\n")
    @test occursin("\"Known issues\" => \"verification/known_issues.md\"", make_text)
    verif_idx = findfirst("\"Verification\" => [", make_text)
    lib_idx = findfirst("\"Library\" => [", make_text)
    ki_idx = findfirst("\"Known issues\" => \"verification/known_issues.md\"", make_text)
    @test verif_idx !== nothing && lib_idx !== nothing && ki_idx !== nothing
    @test first(verif_idx) < first(ki_idx) < first(lib_idx)
end

@testset "scripts/check_notes_sync.jl CLI guards and --docs-only on the repository" begin
    @test_throws r"^ArgumentError: unknown option: --bogus$" NS.parse_cli_args(["--bogus"])
    @test_throws r"^ArgumentError: unknown option: extra$" NS.parse_cli_args(["extra"])
    @test_throws r"^ArgumentError: unknown --note value: bogus" NS.parse_cli_args(["--note=bogus"])
    @test_throws r"^ArgumentError: --note requires a non-empty value$" NS.parse_cli_args(["--note="])
    @test_throws r"^ArgumentError: --docs-dir requires a non-empty value$" NS.parse_cli_args(["--docs-dir="])
    @test_throws r"^ArgumentError: --notes-dir requires a non-empty value$" NS.parse_cli_args(["--notes-dir="])
    @test_throws r"^ArgumentError: --scripts-dir requires a non-empty value$" NS.parse_cli_args(["--scripts-dir="])

    res = NS.run_sync_checks(["--docs-only"])
    @test res.status == 0
    @test isempty(res.mismatches)

    res_one = NS.run_sync_checks(["--docs-only", "--note=projection"])
    @test res_one.status == 0
    @test isempty(res_one.mismatches)

    # Real figure scripts produce expected PDFs (including nested & multiline helpers)
    proj_pdfs = NS.extract_produced_pdfs(
        read(joinpath(REPO_ROOT, "scripts", "projection", "make_figures.jl"), String))
    @test "projection-remap.pdf" in proj_pdfs && "projection-dlra.pdf" in proj_pdfs
    red_pdfs = NS.extract_produced_pdfs(
        read(joinpath(REPO_ROOT, "scripts", "redistribution", "make_figures.jl"), String))
    @test "redistribution-remap.pdf" in red_pdfs &&
          "redistribution-closed-loop.pdf" in red_pdfs
    rem_pdfs = NS.extract_produced_pdfs(
        read(joinpath(REPO_ROOT, "scripts", "remapping", "make_figures.jl"), String))
    @test "remapping-gauge-remap.pdf" in rem_pdfs && "remapping-ex3.pdf" in rem_pdfs
    sl_pdfs = NS.extract_produced_pdfs(
        read(joinpath(REPO_ROOT, "scripts", "sliced", "make_figures.jl"), String))
    @test "sliced-remap.pdf" in sl_pdfs && "cell-count-history.pdf" in sl_pdfs

    # main() returns 0 on --docs-only and 1 on unknown option
    io_ok = IOBuffer()
    @test NS.main(["--docs-only"]; io = io_ok) == 0
    @test occursin("OK (0 mismatches)", String(take!(io_ok)))
    @test NS.main(["--bogus"]; io = IOBuffer()) == 1
end

@testset "scripts/check_notes_sync.jl parser and numeric edge cases" begin
    # DocumenterCitations link forms: notes, direct links, case-insensitive, starred, code spans, ~~~~ fences
    @test NS.extract_docs_citations("See [Low:1958; Section 2](@cite).") == ["Low:1958"]
    @test NS.extract_docs_citations("See [Low:1958; Section 2, p. 3](@cite).") ==
          ["Low:1958"]
    @test NS.extract_docs_citations("See [Low:1958, Moser:1965; Ch. 1](@cite).") ==
          ["Low:1958", "Moser:1965"]
    @test NS.extract_docs_citations("See [Low paper](@cite Low:1958).") == ["Low:1958"]
    @test NS.extract_docs_citations("See [two papers](@cite Low:1958, Moser:1965).") ==
          ["Low:1958", "Moser:1965"]
    @test NS.extract_docs_citations("See [Bogus:2099](@Citet*) and [Low:1958](@Citep*) and [Moser:1965](@Citealt) and [Faghihi:2020](@citenum).") ==
          ["Bogus:2099", "Low:1958", "Moser:1965", "Faghihi:2020"]
    @test NS.extract_docs_citations("Code `[Ghost:2099](@cite)` and ``[Ghost2:2099](@cite)``.") ==
          String[]
    @test NS.extract_docs_citations("Code label [`Low`](@cite Bogus:2099).") ==
          ["Bogus:2099"]
    @test NS.extract_docs_citations("~~~~\n[Ghost:2099](@cite)\n~~~\nstill fenced [Ghost2:2099](@cite)\n~~~~\n[Low:1958](@cite)\n") ==
          ["Low:1958"]
    @test NS.extract_docs_citations("```\n[Ghost:2099](@cite)\n```\n[Low:1958](@cite)\n") ==
          ["Low:1958"]

    # LaTeX citations: capitalized, citeyearpar, and % comments vs escaped \%
    @test NS.extract_tex_citations("\\Citet{Low:1958}, \\Citep*[p. 2]{Moser:1965}, \\citeyearpar{Faghihi:2020}") ==
          ["Low:1958", "Moser:1965", "Faghihi:2020"]
    @test NS.extract_tex_citations("% \\cite{Commented:2099}\n50\\% \\cite{Low:1958}") ==
          ["Low:1958"]

    # BibTeX parser: parenthesis-delimited entries and same-line % inside braced values
    paren_bib = """
    @article(Paren:2020,
        author = {Author, A.},
        title  = {An identity (1970)},
        doi    = {10.1016/0021-9045(70)90058-4},
        year   = {2020},
    )
    """
    p_entries, p_errs = NS.parse_bib_text(paren_bib)
    @test isempty(p_errs)
    @test haskey(p_entries, "Paren:2020")
    @test p_entries["Paren:2020"]["title"] == "An identity (1970)"
    @test p_entries["Paren:2020"]["doi"] == "10.1016/0021-9045(70)90058-4"

    bad_paren_entries, bad_paren_errs = NS.parse_bib_text(
        "@article(Broken:2020, author={A}, title={B}, year={2020}")
    @test isempty(bad_paren_entries)
    @test !isempty(bad_paren_errs)

    same_line_bib = """
    @article{First:2020, author={A}, title={50\\% gain}, year={2020}} @article{Second:2021, author={B}, title={Next}, year={2021}} % @article{Ignored:2022, author={C}, title={No}, year={2022}}
    % @article{CommentLine:2023, author={D}, title={No}, year={2023}}
    """
    sl_entries, sl_errs = NS.parse_bib_text(same_line_bib)
    @test isempty(sl_errs)
    @test Set(keys(sl_entries)) == Set(["First:2020", "Second:2021"])

    # strip_julia_comments: nested #= ... =# block comments and """...""" triple-quoted strings
    jl_src = """
    #= outer comment
       #= nested comment =#
       save("hidden.pdf", fig)
    =#
    doc = \"\"\"
    quote " inside triple-quoted string
    # not a comment
    #= also not a comment
    \"\"\"
    save("visible.pdf", fig) # trailing "also-hidden.pdf"
    """
    pdfs = NS.extract_produced_pdfs(jl_src)
    @test "visible.pdf" in pdfs
    @test !("hidden.pdf" in pdfs)
    @test !("also-hidden.pdf" in pdfs)

    # _quoted_unit: uppercase E, optional + sign, overflow returns nothing
    @test NS._quoted_unit("1.0E+03") == 100.0
    @test NS._quoted_unit("1.0e+03") == 100.0
    @test NS._quoted_unit("1.0E-5") == 1e-6
    @test NS._quoted_unit("1e99999999999999999999999999999") === nothing
    @test NS._quoted_unit("1e400") === nothing
    @test NS._quoted_unit("1e-400") === nothing

    # _value_agrees: finite guard prevents ("1e400", "1e400") and ("Inf", "Inf") false pass
    @test NS._value_agrees("1000.0", "1.0E+03")
    @test NS._value_agrees("1.04e-5", "1.0E-5")
    @test !NS._value_agrees("1.06e-5", "1.0E-5")
    @test !NS._value_agrees("1e400", "1e400")
    @test !NS._value_agrees("Inf", "Inf")
    @test !NS._value_agrees("NaN", "NaN")
    @test !NS._value_agrees("1e400", "<1e500")
    @test NS._value_agrees("pass", "pass")

    # _range_agrees: negative ranges without eating upper-bound minus sign
    @test NS._range_agrees("-5.0", "1.0", "-5--1")
    @test !NS._range_agrees("-5.0", "-1.0", "-5--1")
    @test NS._range_agrees("-5.0", "-1.0", "-5---1")
    @test !NS._range_agrees("-5.0", "1.0", "-5---1")
    @test NS._range_agrees("-0.036", "-0.005", "-0.036-- -0.005")
    @test !NS._range_agrees("-0.036", "0.005", "-0.036-- -0.005")
    @test NS._range_agrees("-5.0", "-1.0", "-5–-1")
    @test !NS._range_agrees("-5.0", "1.0", "-5–-1")
    @test !NS._range_agrees("1.0", "2.0", "1--2--3")

    # _body_contains_quoted: numeric boundaries and LaTeX scientific notation
    @test !NS._body_contains_quoted("N = 25", "5")
    @test NS._body_contains_quoted("N = 5", "5")
    @test !NS._body_contains_quoted("x = 5.2", "5")
    @test !NS._body_contains_quoted("x = 0.5", "5")
    @test !NS._body_contains_quoted("value 12.885", "2.88")
    @test !NS._body_contains_quoted("value 12.88", "2.88")
    @test !NS._body_contains_quoted("value 2.885", "2.88")
    @test NS._body_contains_quoted("value 2.88.", "2.88")
    @test !NS._body_contains_quoted("value 2.88", "")
    @test NS._body_contains_quoted(raw"error $2.5 \cdot 10^{-4}$.", "2.5e-4")
    @test NS._body_contains_quoted(raw"error $2.5 \times 10^{-4}$.", "2.5e-4")
    @test NS._body_contains_quoted(raw"error $2.5\times 10^{-4}$.", "2.5E-4")
    @test NS._body_contains_quoted(raw"scale $1.0 \cdot 10^{3}$.", "1.0E+03")
    @test !NS._body_contains_quoted(raw"error $12.5 \cdot 10^{-4}$.", "2.5e-4")
    @test !NS._body_contains_quoted(raw"error $2.5 \cdot 10^{-40}$.", "2.5e-4")
    @test NS._body_contains_quoted(raw"bound $< 10^{-10}$.", "<1e-10")
    @test !NS._body_contains_quoted(raw"bound $< 10^{-100}$.", "<1e-10")
    @test NS._body_contains_quoted("range -5-- -1.", "-5---1")
    @test NS._body_contains_quoted("range -5–-1.", "-5---1")
    @test !NS._body_contains_quoted("range -5---1.", "-5--1")
end

@testset "scripts/check_notes_sync.jl synthetic in-sync and single-defect drift fixtures" begin
    mktempdir() do tmp
        # 1. Clean in-sync fixture (LF)
        f_lf = make_sync_fixture(joinpath(tmp, "clean_lf"))
        r_lf = NS.run_sync_checks([
            "--docs-dir=$(f_lf.docs_dir)",
            "--scripts-dir=$(f_lf.scripts_dir)",
            "--notes-dir=$(f_lf.notes_dir)"
        ])
        @test r_lf.status == 0
        @test isempty(r_lf.mismatches)

        # Single --note selection passes
        r_note = NS.run_sync_checks([
            "--docs-dir=$(f_lf.docs_dir)",
            "--scripts-dir=$(f_lf.scripts_dir)",
            "--notes-dir=$(f_lf.notes_dir)",
            "--note=projection"
        ])
        @test r_note.status == 0
        @test isempty(r_note.mismatches)

        # 2. Clean in-sync fixture (CRLF)
        f_crlf = make_sync_fixture(joinpath(tmp, "clean_crlf"); crlf = true)
        r_crlf = NS.run_sync_checks([
            "--docs-dir=$(f_crlf.docs_dir)",
            "--scripts-dir=$(f_crlf.scripts_dir)",
            "--notes-dir=$(f_crlf.notes_dir)"
        ])
        @test r_crlf.status == 0
        @test isempty(r_crlf.mismatches)

        # 2b. Clean fixture with DocumenterCitations note, direct link, capitalized/starred,
        # inline code & ~~~~ fenced fake citations, and LaTeX non-breaking space in run date
        f_rich = make_sync_fixture(joinpath(tmp, "clean_rich");
            docs_cite = "[Low:1958; Section 2](@cite), [Low paper](@cite Low:1958), [Moser:1965](@Citet*), `[Ghost:2099](@cite)`\n~~~~\n[GhostFence:2099](@cite)\n~~~~",
            proj_tex_date = "run of~2026-12-04")
        r_rich = NS.run_sync_checks([
            "--docs-dir=$(f_rich.docs_dir)",
            "--scripts-dir=$(f_rich.scripts_dir)",
            "--notes-dir=$(f_rich.notes_dir)"
        ])
        @test r_rich.status == 0
        @test isempty(r_rich.mismatches)

        # 2c. Drifted benchmark run date with LaTeX non-breaking space ~
        f_tdate = make_sync_fixture(joinpath(tmp, "bad_tilde_date");
            proj_tex_date = "run of~2026-11-29")
        r_tdate = NS.run_sync_checks([
            "--docs-dir=$(f_tdate.docs_dir)",
            "--scripts-dir=$(f_tdate.scripts_dir)",
            "--notes-dir=$(f_tdate.notes_dir)"
        ])
        @test r_tdate.status == 1
        @test any(m -> occursin("2026-11-29", m) && occursin("2026-12-04", m),
            r_tdate.mismatches)

        # 3. Unknown \cite key in .tex (including multi-key with optional [p. 12] & newline)
        f_cite = make_sync_fixture(joinpath(tmp, "bad_cite");
            proj_tex_cite = "\\citep[p. 12]{Low:1958,\n  UnknownKey:2099}")
        r_cite = NS.run_sync_checks([
            "--docs-dir=$(f_cite.docs_dir)",
            "--scripts-dir=$(f_cite.scripts_dir)",
            "--notes-dir=$(f_cite.notes_dir)"
        ])
        @test r_cite.status == 1
        @test any(m -> occursin("UnknownKey:2099", m), r_cite.mismatches)

        # 4. Unknown @cite key in docs .md (plain, direct link, capitalized starred)
        f_dcite = make_sync_fixture(joinpath(tmp, "bad_dcite");
            docs_cite = "[Low:1958, GhostDocKey:2099](@cite)")
        r_dcite = NS.run_sync_checks([
            "--docs-dir=$(f_dcite.docs_dir)",
            "--scripts-dir=$(f_dcite.scripts_dir)",
            "--docs-only"
        ])
        @test r_dcite.status == 1
        @test any(m -> occursin("GhostDocKey:2099", m), r_dcite.mismatches)

        f_ddirect = make_sync_fixture(joinpath(tmp, "bad_ddirect");
            docs_cite = "[Low paper](@cite BogusDirect:2099)")
        r_ddirect = NS.run_sync_checks([
            "--docs-dir=$(f_ddirect.docs_dir)",
            "--scripts-dir=$(f_ddirect.scripts_dir)",
            "--docs-only"
        ])
        @test r_ddirect.status == 1
        @test any(m -> occursin("BogusDirect:2099", m), r_ddirect.mismatches)

        f_dcap = make_sync_fixture(joinpath(tmp, "bad_dcap");
            docs_cite = "[BogusCap:2099](@Citet*)")
        r_dcap = NS.run_sync_checks([
            "--docs-dir=$(f_dcap.docs_dir)",
            "--scripts-dir=$(f_dcap.scripts_dir)",
            "--docs-only"
        ])
        @test r_dcap.status == 1
        @test any(m -> occursin("BogusCap:2099", m), r_dcap.mismatches)

        # 5. Duplicate BibTeX key
        f_dupbib = make_sync_fixture(joinpath(tmp, "dup_bib");
            bib_extra = "@article{Low:1958, author={Dup}, title={Dup}, year={1958}}")
        r_dupbib = NS.run_sync_checks([
            "--docs-dir=$(f_dupbib.docs_dir)",
            "--scripts-dir=$(f_dupbib.scripts_dir)",
            "--notes-dir=$(f_dupbib.notes_dir)"
        ])
        @test r_dupbib.status == 1
        @test any(m -> occursin("duplicate", lowercase(m)) && occursin("Low:1958", m),
            r_dupbib.mismatches)

        # 6. Missing required field (year) in refs.bib
        f_noyear = make_sync_fixture(joinpath(tmp, "no_year"); bib_drop_year = true)
        r_noyear = NS.run_sync_checks([
            "--docs-dir=$(f_noyear.docs_dir)",
            "--scripts-dir=$(f_noyear.scripts_dir)",
            "--docs-only"
        ])
        @test r_noyear.status == 1
        @test any(m -> occursin("Faghihi:2020", m) && occursin("year", m),
            r_noyear.mismatches)

        # 7. Unproduced \includegraphics PDF
        f_fig = make_sync_fixture(joinpath(tmp, "bad_fig");
            proj_tex_fig = "projection-nonexistent.pdf")
        r_fig = NS.run_sync_checks([
            "--docs-dir=$(f_fig.docs_dir)",
            "--scripts-dir=$(f_fig.scripts_dir)",
            "--notes-dir=$(f_fig.notes_dir)"
        ])
        @test r_fig.status == 1
        @test any(m -> occursin("projection-nonexistent.pdf", m), r_fig.mismatches)

        # 8. Commented-out figure call in make_figures.jl is not treated as produced
        f_cfig = make_sync_fixture(joinpath(tmp, "commented_fig");
            proj_script_comment_out = true)
        r_cfig = NS.run_sync_checks([
            "--docs-dir=$(f_cfig.docs_dir)",
            "--scripts-dir=$(f_cfig.scripts_dir)",
            "--notes-dir=$(f_cfig.notes_dir)"
        ])
        @test r_cfig.status == 1
        @test any(m -> occursin("projection-remap.pdf", m), r_cfig.mismatches)

        # 9. Undefined \eqref
        f_eqref = make_sync_fixture(joinpath(tmp, "bad_eqref");
            proj_tex_ref = "\\eqref{eq:does-not-exist}")
        r_eqref = NS.run_sync_checks([
            "--docs-dir=$(f_eqref.docs_dir)",
            "--scripts-dir=$(f_eqref.scripts_dir)",
            "--notes-dir=$(f_eqref.notes_dir)"
        ])
        @test r_eqref.status == 1
        @test any(m -> occursin("eq:does-not-exist", m), r_eqref.mismatches)

        # 10. Undefined \ref
        f_ref = make_sync_fixture(joinpath(tmp, "bad_ref");
            proj_tex_ref = "\\ref{sec:missing-section}")
        r_ref = NS.run_sync_checks([
            "--docs-dir=$(f_ref.docs_dir)",
            "--scripts-dir=$(f_ref.scripts_dir)",
            "--notes-dir=$(f_ref.notes_dir)"
        ])
        @test r_ref.status == 1
        @test any(m -> occursin("sec:missing-section", m), r_ref.mismatches)

        # 11. Duplicate \label
        f_duplbl = make_sync_fixture(joinpath(tmp, "dup_label");
            proj_tex_extra_label = "\\begin{equation}\\label{eq:proj} y = 1 \\end{equation}")
        r_duplbl = NS.run_sync_checks([
            "--docs-dir=$(f_duplbl.docs_dir)",
            "--scripts-dir=$(f_duplbl.scripts_dir)",
            "--notes-dir=$(f_duplbl.notes_dir)"
        ])
        @test r_duplbl.status == 1
        @test any(m -> occursin("duplicate", lowercase(m)) && occursin("eq:proj", m),
            r_duplbl.mismatches)

        # 12. Duplicate (@id ...) in docs
        f_dupid = make_sync_fixture(joinpath(tmp, "dup_id");
            docs_extra_id = "\n## [Again](@id home)\n")
        r_dupid = NS.run_sync_checks([
            "--docs-dir=$(f_dupid.docs_dir)",
            "--scripts-dir=$(f_dupid.scripts_dir)",
            "--docs-only"
        ])
        @test r_dupid.status == 1
        @test any(m -> occursin("duplicate", lowercase(m)) && occursin("home", m),
            r_dupid.mismatches)

        # 13. Drifted benchmark run date
        f_date = make_sync_fixture(joinpath(tmp, "bad_date");
            proj_tex_date = "run of 2026-11-29")
        r_date = NS.run_sync_checks([
            "--docs-dir=$(f_date.docs_dir)",
            "--scripts-dir=$(f_date.scripts_dir)",
            "--notes-dir=$(f_date.notes_dir)"
        ])
        @test r_date.status == 1
        @test any(m -> occursin("2026-11-29", m) && occursin("2026-12-04", m),
            r_date.mismatches)

        # 14. Missing benchmark run date
        f_nodate = make_sync_fixture(joinpath(tmp, "no_date"); proj_tex_date = "undated")
        r_nodate = NS.run_sync_checks([
            "--docs-dir=$(f_nodate.docs_dir)",
            "--scripts-dir=$(f_nodate.scripts_dir)",
            "--notes-dir=$(f_nodate.notes_dir)"
        ])
        @test r_nodate.status == 1
        @test any(m -> occursin("run date", lowercase(m)), r_nodate.mismatches)

        # 15. Drifted benchmark number (directive vs CSV)
        f_num = make_sync_fixture(joinpath(tmp, "bad_num");
            proj_tex_sync_line = "% sync-check: W900/summary.csv key=sliced variant=positive T=25.0 V=3.0 col=max_v quoted=3.50",
            proj_tex_body_num = "3.50")
        r_num = NS.run_sync_checks([
            "--docs-dir=$(f_num.docs_dir)",
            "--scripts-dir=$(f_num.scripts_dir)",
            "--notes-dir=$(f_num.notes_dir)"
        ])
        @test r_num.status == 1
        @test any(m -> occursin("3.50", m) && occursin("max_v", m), r_num.mismatches)

        # 16. Drifted benchmark number (body vs directive)
        f_bnum = make_sync_fixture(joinpath(tmp, "bad_body_num");
            proj_tex_body_num = "9.99")
        r_bnum = NS.run_sync_checks([
            "--docs-dir=$(f_bnum.docs_dir)",
            "--scripts-dir=$(f_bnum.scripts_dir)",
            "--notes-dir=$(f_bnum.notes_dir)"
        ])
        @test r_bnum.status == 1
        @test any(m -> occursin("2.88", m), r_bnum.mismatches)

        # 17. Missing K-ID in docs/src/verification/known_issues.md
        f_missk = make_sync_fixture(joinpath(tmp, "missing_k");
            known_issues_doc_override = """
            # [Known issues](@id verification-known-issues)

            ## Upstream

            | ID | Location | Kind | Summary |
            |:--|:--|:--|:--|
            | `K1` | `src/a.jl:1` | `upstream` | Example upstream issue. |
            """)
        r_missk = NS.run_sync_checks([
            "--docs-dir=$(f_missk.docs_dir)",
            "--scripts-dir=$(f_missk.scripts_dir)",
            "--docs-only"
        ])
        @test r_missk.status == 1
        @test any(m -> occursin("K36", m), r_missk.mismatches)

        # 18. Closed/unlisted K-ID (K35) in known_issues.md
        f_extrak = make_sync_fixture(joinpath(tmp, "extra_k");
            known_issues_doc_override = """
            # [Known issues](@id verification-known-issues)

            ## Upstream

            | ID | Location | Kind | Summary |
            |:--|:--|:--|:--|
            | `K1` | `src/a.jl:1` | `upstream` | Example upstream issue (see K35). |

            ## Redistribution

            | ID | Location | Kind | Summary |
            |:--|:--|:--|:--|
            | `K36` | `src/b.jl:2` | `defect` | Example redistribution issue. |
            """)
        r_extrak = NS.run_sync_checks([
            "--docs-dir=$(f_extrak.docs_dir)",
            "--scripts-dir=$(f_extrak.scripts_dir)",
            "--docs-only"
        ])
        @test r_extrak.status == 1
        @test any(m -> occursin("K35", m), r_extrak.mismatches)

        # 18b. Local filesystem path in known_issues.md
        f_localpath = make_sync_fixture(joinpath(tmp, "local_path");
            known_issues_doc_override = """
            # [Known issues](@id verification-known-issues)

            See ~/Research/local/path.

            | ID | Location | Kind | Summary |
            |:--|:--|:--|:--|
            | `K1` | `src/a.jl:1` | `upstream` | Example. |
            | `K36` | `src/b.jl:2` | `defect` | Example. |
            """)
        r_localpath = NS.run_sync_checks([
            "--docs-dir=$(f_localpath.docs_dir)",
            "--scripts-dir=$(f_localpath.scripts_dir)",
            "--docs-only"
        ])
        @test r_localpath.status == 1
        @test any(m -> occursin("local filesystem path", lowercase(m)),
            r_localpath.mismatches)

        # 19. Missing --notes-dir without --docs-only (omitted and nonexistent)
        r_omit = NS.run_sync_checks([
            "--docs-dir=$(f_lf.docs_dir)",
            "--scripts-dir=$(f_lf.scripts_dir)"
        ])
        @test r_omit.status == 1
        @test any(m -> occursin("--notes-dir", m), r_omit.mismatches)

        missing_dir = joinpath(tmp, "does_not_exist")
        r_nonexist = NS.run_sync_checks([
            "--docs-dir=$(f_lf.docs_dir)",
            "--scripts-dir=$(f_lf.scripts_dir)",
            "--notes-dir=$missing_dir"
        ])
        @test r_nonexist.status == 1
        @test any(m -> occursin(missing_dir, m), r_nonexist.mismatches)
    end
end
