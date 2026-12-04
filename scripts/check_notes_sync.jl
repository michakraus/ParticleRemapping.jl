# Consistency checker between ParticleRemapping documentation (`docs/src/`), figure scripts
# (`scripts/<slug>/make_figures.jl`), `KNOWN_ISSUES.md`, and the four standalone LaTeX notes.
#
# Usage:
#   julia --startup-file=no scripts/check_notes_sync.jl --docs-only [--docs-dir=DIR] [--scripts-dir=DIR] [--note=SLUG]
#   julia --startup-file=no scripts/check_notes_sync.jl --notes-dir=DIR [--docs-dir=DIR] [--scripts-dir=DIR] [--note=SLUG]
#
# Stdlib-only: requires no packages beyond Julia's Base/stdlib.

const NOTE_SLUGS = ("projection", "redistribution", "remapping", "sliced")
const NOTE_DIRS = Dict(
    "projection" => "Hamiltonian-Particle-Projection",
    "redistribution" => "Symplectic-Particle-Redistribution",
    "remapping" => "Hamiltonian-Particle-Remapping",
    "sliced" => "Sliced-Symplectic-Particle-Redistribution"
)
const DIR_TO_SLUG = Dict(v => k for (k, v) in NOTE_DIRS)

normalize_lf(s::AbstractString) = replace(s, "\r\n" => "\n")

function parse_cli_args(args)
    repo_root = normpath(joinpath(@__DIR__, ".."))
    docs_dir = joinpath(repo_root, "docs", "src")
    scripts_dir = joinpath(repo_root, "scripts")
    notes_dir = nothing
    note = nothing
    docs_only = false

    for arg in args
        if arg == "--docs-only"
            docs_only = true
        elseif startswith(arg, "--docs-dir=")
            val = arg[(length("--docs-dir=") + 1):end]
            isempty(val) && throw(ArgumentError("--docs-dir requires a non-empty value"))
            docs_dir = val
        elseif startswith(arg, "--notes-dir=")
            val = arg[(length("--notes-dir=") + 1):end]
            isempty(val) && throw(ArgumentError("--notes-dir requires a non-empty value"))
            notes_dir = val
        elseif startswith(arg, "--scripts-dir=")
            val = arg[(length("--scripts-dir=") + 1):end]
            isempty(val) && throw(ArgumentError("--scripts-dir requires a non-empty value"))
            scripts_dir = val
        elseif startswith(arg, "--note=")
            val = arg[(length("--note=") + 1):end]
            isempty(val) && throw(ArgumentError("--note requires a non-empty value"))
            if val in NOTE_SLUGS
                note = val
            elseif haskey(DIR_TO_SLUG, val)
                note = DIR_TO_SLUG[val]
            else
                throw(ArgumentError(
                    "unknown --note value: $val; expected one of $(join(NOTE_SLUGS, ", "))"))
            end
        else
            throw(ArgumentError("unknown option: $arg"))
        end
    end

    return (; docs_dir, notes_dir, scripts_dir, note, docs_only)
end

# ---------------------------------------------------------------------------
# 1. Bibliography parsing and citation extraction
# ---------------------------------------------------------------------------

function _parse_bib_fields(body::AbstractString)
    fields = Dict{String, String}()
    n = lastindex(body)
    i = firstindex(body)

    while i <= n
        while i <= n
            if isspace(body[i]) || body[i] == ','
                i = nextind(body, i)
            elseif body[i] == '%'
                while i <= n && body[i] != '\n'
                    i = nextind(body, i)
                end
            else
                break
            end
        end
        i > n && break

        name_start = i
        while i <= n && (isletter(body[i]) || isdigit(body[i]) || body[i] in ('_', '-'))
            i = nextind(body, i)
        end
        i == name_start && break
        field_name = lowercase(strip(body[name_start:prevind(body, i)]))

        while i <= n && isspace(body[i])
            i = nextind(body, i)
        end
        (i <= n && body[i] == '=') || break
        i = nextind(body, i)
        while i <= n && isspace(body[i])
            i = nextind(body, i)
        end
        i > n && break

        val = ""
        if body[i] == '{'
            depth = 1
            i = nextind(body, i)
            val_start = i
            while i <= n && depth > 0
                c = body[i]
                if c == '{'
                    depth += 1
                elseif c == '}'
                    depth -= 1
                    depth == 0 && break
                end
                i = nextind(body, i)
            end
            val = i > val_start ? strip(body[val_start:prevind(body, i)]) : ""
            i <= n && (i = nextind(body, i))
        elseif body[i] == '"'
            i = nextind(body, i)
            val_start = i
            while i <= n && body[i] != '"'
                if body[i] == '\\' && nextind(body, i) <= n
                    i = nextind(body, i)
                end
                i = nextind(body, i)
            end
            val = i > val_start ? strip(body[val_start:prevind(body, i)]) : ""
            i <= n && (i = nextind(body, i))
        else
            val_start = i
            while i <= n && body[i] != ',' && !isspace(body[i])
                i = nextind(body, i)
            end
            val = i > val_start ? strip(body[val_start:prevind(body, i)]) : ""
        end

        fields[field_name] = replace(val, r"\s+" => " ")
    end

    return fields
end

function parse_bib_text(raw::AbstractString)
    text = normalize_lf(raw)
    entries = Dict{String, Dict{String, String}}()
    errors = String[]

    n = lastindex(text)
    i = firstindex(text)
    while i <= n
        c = text[i]
        if c == '%'
            nl = findnext('\n', text, i)
            i = nl === nothing ? n + 1 : nextind(text, nl)
            continue
        elseif c != '@'
            i = nextind(text, i)
            continue
        end

        at = i
        j = nextind(text, at)
        type_start = j
        while j <= n && isletter(text[j])
            j = nextind(text, j)
        end
        entry_type = j > type_start ? lowercase(text[type_start:prevind(text, j)]) : ""
        while j <= n && isspace(text[j])
            j = nextind(text, j)
        end
        if j > n || !(text[j] == '{' || text[j] == '(')
            i = j
            continue
        end

        open_delim = j
        open_char = text[j]
        j = nextind(text, j)
        closed = false
        if open_char == '{'
            depth = 1
            while j <= n && depth > 0
                ch = text[j]
                if ch == '{'
                    depth += 1
                elseif ch == '}'
                    depth -= 1
                    if depth == 0
                        closed = true
                        break
                    end
                end
                j = nextind(text, j)
            end
        else
            paren_depth = 1
            brace_depth = 0
            in_quote = false
            while j <= n && paren_depth > 0
                ch = text[j]
                if brace_depth > 0
                    if ch == '{'
                        brace_depth += 1
                    elseif ch == '}'
                        brace_depth -= 1
                    end
                elseif in_quote
                    if ch == '\\' && nextind(text, j) <= n
                        j = nextind(text, j)
                    elseif ch == '"'
                        in_quote = false
                    end
                else
                    if ch == '{'
                        brace_depth += 1
                    elseif ch == '"'
                        in_quote = true
                    elseif ch == '('
                        paren_depth += 1
                    elseif ch == ')'
                        paren_depth -= 1
                        if paren_depth == 0
                            closed = true
                            break
                        end
                    end
                end
                j = nextind(text, j)
            end
        end

        if !closed
            delim_name = open_char == '{' ? "braces" : "parentheses"
            push!(errors, "refs.bib: unbalanced $delim_name in @$entry_type entry")
            break
        end

        inside = text[nextind(text, open_delim):prevind(text, j)]
        i = nextind(text, j)

        entry_type in ("comment", "preamble", "string") && continue

        comma = findfirst(',', inside)
        if comma === nothing
            push!(errors, "refs.bib: malformed @$entry_type entry without key separator")
            continue
        end

        key = strip(inside[firstindex(inside):prevind(inside, comma)])
        if isempty(key)
            push!(errors, "refs.bib: empty BibTeX key in @$entry_type entry")
            continue
        end

        if haskey(entries, key)
            push!(errors, "refs.bib: duplicate BibTeX key '$key'")
            continue
        end

        body = inside[nextind(inside, comma):end]
        fields = _parse_bib_fields(body)
        entries[key] = fields

        for req in ("author", "title", "year")
            if isempty(get(fields, req, ""))
                push!(errors, "refs.bib: entry '$key' is missing required field '$req'")
            end
        end
    end

    return entries, errors
end

function strip_fenced_code(md_text::AbstractString)
    out = String[]
    fence_char = nothing
    fence_len = 0
    for line in split(normalize_lf(md_text), '\n')
        s = lstrip(line)
        if fence_char === nothing
            m = match(r"^(`{3,}|~{3,})", s)
            if m !== nothing
                fence_char = s[firstindex(s)]
                fence_len = length(m[1])
                continue
            end
            push!(out, line)
        else
            if !isempty(s) && s[firstindex(s)] == fence_char
                k = 0
                idx = firstindex(s)
                while idx <= lastindex(s) && s[idx] == fence_char
                    k += 1
                    idx = nextind(s, idx)
                end
                rest = idx <= lastindex(s) ? s[idx:end] : ""
                if k >= fence_len && isempty(strip(rest))
                    fence_char = nothing
                    fence_len = 0
                    continue
                end
            end
        end
    end
    return join(out, "\n")
end

function strip_inline_code(text::AbstractString)
    buf = IOBuffer()
    n = lastindex(text)
    i = firstindex(text)
    while i <= n
        if text[i] == '`'
            tick_start = i
            ticks = 0
            while i <= n && text[i] == '`'
                ticks += 1
                i = nextind(text, i)
            end
            j = i
            found_end = 0
            while j <= n
                if text[j] == '`'
                    k = 0
                    while j <= n && text[j] == '`'
                        k += 1
                        j = nextind(text, j)
                    end
                    if k == ticks
                        found_end = j
                        break
                    end
                else
                    j = nextind(text, j)
                end
            end
            if found_end > 0
                print(buf, ' ')
                i = found_end
            else
                print(buf, text[tick_start:prevind(text, i)])
            end
        else
            print(buf, text[i])
            i = nextind(text, i)
        end
    end
    return String(take!(buf))
end

function extract_docs_citations(md_text::AbstractString)
    body = strip_inline_code(strip_fenced_code(md_text))
    cited = String[]
    pat = r"\[([^\[\]]+)\]\(\s*@[cC]ite(?:t|p|alt|alp|num)?\*?(?:\s+([^)\s][^)]*))?\s*\)"
    for m in eachmatch(pat, body)
        keys_raw = (m[2] !== nothing && !isempty(strip(m[2]))) ? m[2] : m[1]
        key_part = first(split(keys_raw, ';'))
        for part in split(key_part, ',')
            k = strip(part)
            isempty(k) || push!(cited, k)
        end
    end
    return cited
end

function strip_tex_comments(tex_text::AbstractString)
    out = String[]
    for line in split(normalize_lf(tex_text), '\n')
        buf = IOBuffer()
        escaped = false
        for c in line
            if escaped
                print(buf, c)
                escaped = false
            elseif c == '\\'
                print(buf, c)
                escaped = true
            elseif c == '%'
                break
            else
                print(buf, c)
            end
        end
        push!(out, String(take!(buf)))
    end
    return join(out, "\n")
end

function extract_tex_citations(tex_text::AbstractString)
    clean = strip_tex_comments(tex_text)
    cited = String[]
    pat = r"\\[cC]ite(?:t|p|author|yearpar|year|alp|alt|num)?\*?(?:\s*\[[^\]]*\]){0,2}\s*\{([^}]*)\}"
    for m in eachmatch(pat, clean)
        for part in split(m[1], ',')
            k = strip(part)
            isempty(k) || push!(cited, k)
        end
    end
    return cited
end

# ---------------------------------------------------------------------------
# 2. Figure-script correspondence
# ---------------------------------------------------------------------------

function strip_julia_comments(code::AbstractString)
    text = normalize_lf(code)
    buf = IOBuffer()
    n = lastindex(text)
    i = firstindex(text)
    block_depth = 0
    in_str = false
    in_triple = false

    while i <= n
        c = text[i]
        if block_depth > 0
            if c == '#' && i < n && text[nextind(text, i)] == '='
                block_depth += 1
                i = nextind(text, nextind(text, i))
            elseif c == '=' && i < n && text[nextind(text, i)] == '#'
                block_depth -= 1
                i = nextind(text, nextind(text, i))
            else
                c == '\n' && print(buf, '\n')
                i = nextind(text, i)
            end
        elseif in_triple
            if c == '\\' && i < n
                ni = nextind(text, i)
                print(buf, c, text[ni])
                i = nextind(text, ni)
            elseif c == '"' && startswith(SubString(text, i), "\"\"\"")
                if startswith(SubString(text, i), "\"\"\"\"")
                    print(buf, '"')
                    i = nextind(text, i)
                else
                    print(buf, "\"\"\"")
                    in_triple = false
                    i = nextind(text, i, 3)
                end
            else
                print(buf, c)
                i = nextind(text, i)
            end
        elseif in_str
            if c == '\\' && i < n
                ni = nextind(text, i)
                print(buf, c, text[ni])
                i = nextind(text, ni)
            elseif c == '"'
                print(buf, '"')
                in_str = false
                i = nextind(text, i)
            else
                print(buf, c)
                i = nextind(text, i)
            end
        else
            if c == '#'
                if i < n && text[nextind(text, i)] == '='
                    block_depth = 1
                    i = nextind(text, nextind(text, i))
                else
                    while i <= n && text[i] != '\n'
                        i = nextind(text, i)
                    end
                end
            elseif c == '"' && startswith(SubString(text, i), "\"\"\"")
                print(buf, "\"\"\"")
                in_triple = true
                i = nextind(text, i, 3)
            elseif c == '"'
                print(buf, '"')
                in_str = true
                i = nextind(text, i)
            else
                print(buf, c)
                i = nextind(text, i)
            end
        end
    end

    return String(take!(buf))
end

function extract_produced_pdfs(script_text::AbstractString)
    code = strip_julia_comments(script_text)
    pdfs = Set{String}()

    # Literal ".pdf" filenames (without interpolation)
    for m in eachmatch(r"\"([^\$\"\r\n]+\.pdf)\"", code)
        push!(pdfs, basename(m[1]))
    end

    # Prefix-interpolating helper definitions, e.g.:
    #   savefig(name, fig) = (path = joinpath(dir, "projection-$name.pdf"); ...)
    #   function savefig(name, f) ... "remapping-$name.pdf" ... end
    helper_prefixes = Tuple{String, String}[]
    code_lines = split(code, '\n')
    for (idx, line) in enumerate(code_lines)
        m_short = match(r"\b(\w+)\s*\(\s*(\w+)\b[^)]*\)\s*=", line)
        m_long = match(r"\bfunction\s+(\w+)\s*\(\s*(\w+)\b[^)]*\)", line)
        m = m_short !== nothing ? m_short : m_long
        m === nothing && continue
        fn_name, param_name = String(m[1]), String(m[2])
        window_end = min(length(code_lines), idx + (m_long !== nothing ? 12 : 3))
        snippet = join(code_lines[idx:window_end], "\n")
        prefix_pat = Regex(
            raw"\"([A-Za-z0-9_.-]+)-\$(?:" * param_name * raw"|\(" * param_name *
            raw"\))\.pdf\"")
        pm = match(prefix_pat, snippet)
        pm === nothing || push!(helper_prefixes, (fn_name, String(pm[1])))
    end

    for (fn_name, prefix) in unique(helper_prefixes)
        call_pat = Regex(raw"\b" * fn_name * raw"\s*\(\s*\"([^\$\"\r\n]+)\"")
        for m in eachmatch(call_pat, code)
            stem = m[1]
            push!(pdfs, endswith(stem, ".pdf") ? basename(stem) : "$(prefix)-$(stem).pdf")
        end
    end

    return pdfs
end

function extract_tex_figures(tex_text::AbstractString)
    clean = strip_tex_comments(tex_text)
    figs = String[]
    for m in eachmatch(r"\\includegraphics(?:\s*\[[^\]]*\])?\s*\{([^}]+)\}", clean)
        name = basename(strip(m[1]))
        isempty(name) && continue
        push!(figs, occursin('.', name) ? name : "$name.pdf")
    end
    return figs
end

# ---------------------------------------------------------------------------
# 3. Labels, cross-references, and docs (@id ...) anchors
# ---------------------------------------------------------------------------

function check_tex_labels_and_refs(tex_text::AbstractString, note_name::AbstractString)
    clean = strip_tex_comments(tex_text)
    mismatches = String[]
    labels = Set{String}()
    duplicates = Set{String}()

    for m in eachmatch(r"\\label\s*\{([^}]+)\}", clean)
        lbl = strip(m[1])
        isempty(lbl) && continue
        if lbl in labels
            lbl in duplicates || push!(mismatches, "$note_name: duplicate \\label{$lbl}")
            push!(duplicates, lbl)
        else
            push!(labels, lbl)
        end
    end

    for m in eachmatch(r"\\(?:eq)?ref\s*\{([^}]+)\}", clean)
        lbl = strip(m[1])
        isempty(lbl) && continue
        if !(lbl in labels)
            push!(mismatches, "$note_name: undefined \\ref/\\eqref{$lbl}")
        end
    end

    return mismatches
end

function extract_docs_anchors(md_text::AbstractString)
    body = strip_inline_code(strip_fenced_code(md_text))
    return [String(m[1]) for m in eachmatch(r"\(@id\s+([^\s)]+)\)", body)]
end

# ---------------------------------------------------------------------------
# 4. Benchmark CSV dates/numbers and Known Issues parity
# ---------------------------------------------------------------------------

function _csv_fields(line::AbstractString)
    fields, field, quoted = String[], IOBuffer(), false
    chars = collect(line)
    i = 1
    while i <= length(chars)
        c = chars[i]
        if quoted && c == '"' && i < length(chars) && chars[i + 1] == '"'
            print(field, '"')
            i += 1
        elseif c == '"'
            quoted = !quoted
        elseif c == ',' && !quoted
            push!(fields, String(take!(field)))
        else
            print(field, c)
        end
        i += 1
    end
    push!(fields, String(take!(field)))
    return fields
end

function _read_benchmark_csv(path::AbstractString)
    lines = split(normalize_lf(read(path, String)), '\n'; keepempty = false)
    isempty(lines) && error("empty benchmark CSV: $path")
    m = match(r"^#\s*benchmark\s+(\d{4}-\d{2}-\d{2})\b", lines[1])
    date = m === nothing ? nothing : String(m[1])
    length(lines) < 2 && return (; date, rows = Dict{String, String}[])
    cols = _csv_fields(lines[2])
    rows = [Dict(zip(cols, _csv_fields(l))) for l in lines[3:end]]
    return (; date, rows)
end

const _NUMERIC_PAT = r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$"
const _RANGE_PAT = r"^\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*(?:–|--)\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*$"

function _escape_regex(s::AbstractString)
    return replace(s, r"([.^$*+?()\[\]{}|\\])" => s"\\\1")
end

function _contains_token(text::AbstractString, tok::AbstractString)
    isempty(tok) && return false
    pat = Regex("(?<![\\w.])" * _escape_regex(tok) * "(?![\\w]|\\.\\d)")
    return occursin(pat, text)
end

function _quoted_unit(quoted::AbstractString)
    m = match(r"^[+-]?(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$", quoted)
    m === nothing && return nothing
    decimals = m.captures[2] === nothing ? 0 : length(m.captures[2])
    exponent = if m.captures[3] === nothing
        0
    else
        e = tryparse(Int, m.captures[3])
        e === nothing && return nothing
        e
    end
    (exponent < -400 || exponent > 400) && return nothing
    u = 10.0^(exponent - decimals)
    return isfinite(u) && u > 0 ? u : nothing
end

function _value_agrees(val_str::AbstractString, quoted::AbstractString)
    if startswith(quoted, "<")
        x = tryparse(Float64, val_str)
        bound = tryparse(Float64, quoted[2:end])
        return x !== nothing && bound !== nothing && isfinite(x) && isfinite(bound) &&
               abs(x) < bound
    end
    x = tryparse(Float64, val_str)
    q = tryparse(Float64, quoted)
    if x !== nothing || q !== nothing ||
       occursin(_NUMERIC_PAT, strip(val_str)) || occursin(_NUMERIC_PAT, strip(quoted))
        (x !== nothing && q !== nothing && isfinite(x) && isfinite(q)) || return false
        u = _quoted_unit(quoted)
        u === nothing && return false
        return abs(x - q) <= 0.5 * u * (1 + 1e-9)
    end
    return strip(val_str) == strip(quoted)
end

function _range_agrees(lo_str::AbstractString, hi_str::AbstractString, quoted::AbstractString)
    m = match(_RANGE_PAT, quoted)
    m === nothing && return false
    return _value_agrees(lo_str, m[1]) && _value_agrees(hi_str, m[2])
end

function _body_contains_quoted(clean_tex::AbstractString, quoted::AbstractString)
    isempty(strip(quoted)) && return false
    _contains_token(clean_tex, quoted) && return true
    # Allow en-dash/double-hyphen and spacing equivalence for numeric ranges
    rm = match(_RANGE_PAT, quoted)
    if rm !== nothing
        rpat = Regex("(?<![\\w.])" * _escape_regex(rm[1]) * "\\s*(?:–|--)\\s*" *
                     _escape_regex(rm[2]) * "(?![\\w]|\\.\\d)")
        occursin(rpat, clean_tex) && return true
    elseif occursin("--", quoted) &&
           _contains_token(clean_tex, replace(quoted, "--" => "–"))
        return true
    elseif occursin('–', quoted) &&
           _contains_token(clean_tex, replace(quoted, "–" => "--"))
        return true
    end
    # Allow scientific notation `<a>e<b>` / `<a>E<b>` to match LaTeX `<a> \cdot 10^{<b>}`
    # and `<a> \times 10^{<b>}`, and `<1e<b>` to match `10^{<b>}`
    sm = match(r"^(<)?([+-]?\d+(?:\.\d+)?)[eE]([+-]?\d+)$", quoted)
    if sm !== nothing
        has_lt = sm[1] !== nothing
        mant = String(sm[2])
        exp_raw = String(sm[3])
        exp_int = tryparse(Int, exp_raw)
        exp_strs = exp_int === nothing ? [exp_raw] : unique([exp_raw, string(exp_int)])
        exp_alt = join(_escape_regex.(exp_strs), "|")
        sci_pat = Regex("(?<![\\w.])" * _escape_regex(mant) *
                        "\\s*\\\\(?:cdot|times)\\s*10\\s*\\^\\s*\\{\\s*(?:" *
                        exp_alt * ")\\s*\\}(?![\\w]|\\.\\d)")
        occursin(sci_pat, clean_tex) && return true
        if has_lt && mant in ("1", "1.0")
            pow_pat = Regex("(?<![\\w.])10\\s*\\^\\s*\\{\\s*(?:" * exp_alt *
                            ")\\s*\\}(?![\\w]|\\.\\d)")
            occursin(pow_pat, clean_tex) && return true
        end
    end
    return false
end

function check_tex_benchmark_sync(raw_tex::AbstractString, note_name::AbstractString,
        assets_dir::AbstractString, canonical_date::Union{String, Nothing})
    mismatches = String[]
    raw = normalize_lf(raw_tex)
    clean = strip_tex_comments(raw)

    # Check benchmark run dates
    dates = String[]
    for m in eachmatch(
        r"(?:run(?:\s+|~)of|benchmark(?:(?:\s+|~)run)?(?:(?:\s+|~)of)?)(?:\s+|~)(\d{4}-\d{2}-\d{2})"i,
        clean)
        push!(dates, String(m[1]))
    end
    for m in eachmatch(r"%\s*sync-date:\s*(\d{4}-\d{2}-\d{2})\b", raw)
        push!(dates, String(m[1]))
    end

    if canonical_date !== nothing
        if isempty(dates)
            push!(mismatches,
                "$note_name: missing benchmark run date (expected $canonical_date)")
        else
            for d in unique(dates)
                if d != canonical_date
                    push!(mismatches,
                        "$note_name: benchmark run date drift: found $d, expected $canonical_date")
                end
            end
        end
    end

    # Check `% sync-check: <table> k=v ... col=<col> quoted=<val>` directives
    csv_cache = Dict{String, Vector{Dict{String, String}}}()
    for line in split(raw, '\n')
        m = match(r"%\s*sync-check:\s*(.+)$", line)
        m === nothing && continue
        tokens = split(strip(m[1]))
        if length(tokens) < 3
            push!(mismatches, "$note_name: malformed % sync-check directive: $(strip(m[1]))")
            continue
        end
        table_rel = tokens[1]
        selector = Pair{String, String}[]
        col = nothing
        quoted = nothing
        bad_tok = false
        for tok in tokens[2:end]
            eq = findfirst('=', tok)
            if eq === nothing
                push!(mismatches,
                    "$note_name: invalid token '$tok' in % sync-check directive")
                bad_tok = true
                break
            end
            k = tok[firstindex(tok):prevind(tok, eq)]
            v = tok[nextind(tok, eq):end]
            if k == "col"
                col = v
            elseif k == "quoted"
                quoted = v
            else
                push!(selector, k => v)
            end
        end
        bad_tok && continue
        if col === nothing || quoted === nothing
            push!(mismatches,
                "$note_name: % sync-check directive requires col=... and quoted=...: $(strip(m[1]))")
            continue
        end

        csv_path = joinpath(assets_dir, table_rel)
        if !isfile(csv_path)
            push!(mismatches,
                "$note_name: % sync-check references missing CSV '$table_rel'")
            continue
        end
        rows = get!(csv_cache, table_rel) do
            _read_benchmark_csv(csv_path).rows
        end
        matched = filter(r -> all(get(r, k, nothing) == v for (k, v) in selector), rows)
        if length(matched) != 1
            push!(mismatches,
                "$note_name: % sync-check selector for '$table_rel' matched $(length(matched)) rows (expected 1)")
            continue
        end
        row = matched[1]

        if occursin("..", col) || occursin(',', col)
            sep = occursin("..", col) ? ".." : ","
            cparts = split(col, sep)
            if length(cparts) != 2 || !haskey(row, cparts[1]) || !haskey(row, cparts[2])
                push!(mismatches,
                    "$note_name: % sync-check unknown range column '$col' in '$table_rel'")
                continue
            end
            if !_range_agrees(row[cparts[1]], row[cparts[2]], quoted)
                push!(mismatches,
                    "$note_name: benchmark number drift for $table_rel $col: quoted $quoted, CSV has $(row[cparts[1]])..$(row[cparts[2]])")
            end
        else
            if !haskey(row, col)
                push!(mismatches,
                    "$note_name: % sync-check unknown column '$col' in '$table_rel'")
                continue
            end
            if !_value_agrees(row[col], quoted)
                push!(mismatches,
                    "$note_name: benchmark number drift for $table_rel $col: quoted $quoted, CSV has $(row[col])")
            end
        end

        if !_body_contains_quoted(clean, quoted)
            push!(mismatches,
                "$note_name: % sync-check value '$quoted' ($table_rel $col) does not appear in .tex body")
        end
    end

    return mismatches
end

function extract_known_issue_root_ids(known_md_text::AbstractString)
    text = normalize_lf(known_md_text)
    return Set(String(m[1]) for m in eachmatch(r"^###\s+(K\d+)\s+·\s+"m, text))
end

function extract_known_issue_doc_ids(doc_text::AbstractString)
    text = normalize_lf(doc_text)
    declared = Set{String}()
    duplicates = Set{String}()
    for line in split(text, '\n')
        m = match(r"^(?:###\s+(K\d+)\b|\|\s*`?(K\d+)`?\s*\|)", line)
        m === nothing && continue
        id = String(something(m.captures[1], m.captures[2]))
        if id in declared
            push!(duplicates, id)
        else
            push!(declared, id)
        end
    end
    all_mentions = Set(String(m[1]) for m in eachmatch(r"\b(K\d+)\b", text))
    return declared, duplicates, all_mentions
end

# ---------------------------------------------------------------------------
# Main runner
# ---------------------------------------------------------------------------

function _walk_files(dir::AbstractString, ext::AbstractString)
    files = String[]
    isdir(dir) || return files
    for (root, _, names) in walkdir(dir)
        for name in names
            endswith(name, ext) && push!(files, joinpath(root, name))
        end
    end
    return sort!(files)
end

function run_sync_checks(args)
    opts = parse_cli_args(args)
    mismatches = String[]

    if !isdir(opts.docs_dir)
        push!(mismatches, "docs directory does not exist: $(opts.docs_dir)")
        return (; status = 1, mismatches)
    end

    # Check 1a: Parse refs.bib
    bib_path = joinpath(opts.docs_dir, "refs.bib")
    bib_entries = Dict{String, Dict{String, String}}()
    if !isfile(bib_path)
        push!(mismatches, "bibliography file does not exist: $bib_path")
    else
        bib_entries, bib_errors = parse_bib_text(read(bib_path, String))
        append!(mismatches, bib_errors)
    end

    # Check 1b & 3b: Docs @cite keys, (@id ...) uniqueness, and benchmark dates in docs
    md_files = _walk_files(opts.docs_dir, ".md")
    anchor_owners = Dict{String, String}()

    # Read canonical benchmark run date from committed CSVs in assets/standard/
    assets_dir = joinpath(opts.docs_dir, "assets", "standard")
    canonical_date = nothing
    if isdir(assets_dir)
        csv_files = _walk_files(assets_dir, ".csv")
        csv_dates = Dict{String, String}()
        for f in csv_files
            rel = join(splitpath(relpath(f, assets_dir)), "/")
            startswith(rel, "P_long/") && continue
            tbl = _read_benchmark_csv(f)
            tbl.date === nothing && continue
            csv_dates[rel] = tbl.date
        end
        unique_dates = sort!(unique(values(csv_dates)))
        if length(unique_dates) == 1
            canonical_date = only(unique_dates)
        elseif length(unique_dates) > 1
            push!(mismatches,
                "assets/standard: committed CSVs disagree on benchmark run date: $(join(unique_dates, ", "))")
            canonical_date = first(unique_dates)
        end
    end

    for md_path in md_files
        rel = join(splitpath(relpath(md_path, opts.docs_dir)), "/")
        text = read(md_path, String)
        for k in extract_docs_citations(text)
            if !haskey(bib_entries, k)
                push!(mismatches, "docs/$rel: unknown @cite key '$k'")
            end
        end
        for anchor in extract_docs_anchors(text)
            if haskey(anchor_owners, anchor)
                push!(mismatches,
                    "docs/$rel: duplicate (@id $anchor) (already defined in docs/$(anchor_owners[anchor]))")
            else
                anchor_owners[anchor] = rel
            end
        end
        if canonical_date !== nothing
            flat = replace(normalize_lf(text), r"\s+" => " ")
            for m in eachmatch(r"the run of (\d{4}-\d{2}-\d{2})", flat)
                if m[1] != canonical_date
                    push!(mismatches,
                        "docs/$rel: benchmark run date drift: found $(m[1]), expected $canonical_date")
                end
            end
        end
    end

    # Check 4c: KNOWN_ISSUES.md <-> docs/src/verification/known_issues.md parity
    known_root_path = normpath(joinpath(opts.docs_dir, "..", "..", "KNOWN_ISSUES.md"))
    known_doc_path = joinpath(opts.docs_dir, "verification", "known_issues.md")
    if !isfile(known_root_path)
        push!(mismatches, "KNOWN_ISSUES.md does not exist: $known_root_path")
    elseif !isfile(known_doc_path)
        push!(mismatches, "docs/src/verification/known_issues.md does not exist: $known_doc_path")
    else
        root_ids = extract_known_issue_root_ids(read(known_root_path, String))
        doc_text = normalize_lf(read(known_doc_path, String))
        if !occursin("(@id verification-known-issues)", doc_text)
            push!(mismatches,
                "docs/verification/known_issues.md: missing anchor (@id verification-known-issues)")
        end
        if occursin("~/", doc_text) || occursin("/Users/", doc_text)
            push!(mismatches,
                "docs/verification/known_issues.md: contains local filesystem path (~ or /Users/)")
        end
        doc_declared, doc_dups, doc_all = extract_known_issue_doc_ids(doc_text)
        for id in sort!(collect(doc_dups))
            push!(mismatches, "docs/verification/known_issues.md: duplicate entry '$id'")
        end
        for id in sort!(collect(setdiff(root_ids, doc_declared)))
            push!(mismatches,
                "docs/verification/known_issues.md: missing active KNOWN_ISSUES.md entry '$id'")
        end
        for id in sort!(collect(setdiff(doc_declared, root_ids)))
            push!(mismatches,
                "docs/verification/known_issues.md: unlisted or closed entry '$id'")
        end
        for id in sort!(collect(setdiff(doc_all, root_ids)))
            id in doc_declared && continue
            push!(mismatches,
                "docs/verification/known_issues.md: mentions unlisted or closed ID '$id'")
        end
    end

    # Check 2a: Presence of make_figures.jl scripts
    slugs = opts.note === nothing ? collect(NOTE_SLUGS) : [opts.note]
    produced_by_slug = Dict{String, Set{String}}()
    for slug in slugs
        script_path = joinpath(opts.scripts_dir, slug, "make_figures.jl")
        if !isfile(script_path)
            push!(mismatches, "missing figure script: $script_path")
        else
            produced_by_slug[slug] = extract_produced_pdfs(read(script_path, String))
        end
    end

    if opts.docs_only
        return (; status = isempty(mismatches) ? 0 : 1, mismatches)
    end

    # Full mode: require --notes-dir and verify all selected .tex notes
    if opts.notes_dir === nothing
        push!(mismatches, "missing --notes-dir (required unless --docs-only is set)")
        return (; status = 1, mismatches)
    end
    if !isdir(opts.notes_dir)
        push!(mismatches, "notes directory does not exist: $(opts.notes_dir)")
        return (; status = 1, mismatches)
    end

    for slug in slugs
        dir_name = NOTE_DIRS[slug]
        tex_path = joinpath(opts.notes_dir, dir_name, "$dir_name.tex")
        if !isfile(tex_path)
            push!(mismatches, "missing LaTeX note: $tex_path")
            continue
        end
        raw_tex = read(tex_path, String)

        # Check 1c: \cite* keys against refs.bib
        for k in extract_tex_citations(raw_tex)
            if !haskey(bib_entries, k)
                push!(mismatches, "$dir_name.tex: unknown \\cite key '$k'")
            end
        end

        # Check 2b: \includegraphics PDFs against scripts/<slug>/make_figures.jl
        produced = get(produced_by_slug, slug, Set{String}())
        for fig in extract_tex_figures(raw_tex)
            if endswith(fig, ".pdf") && !(fig in produced)
                push!(mismatches,
                    "$dir_name.tex: figure '$fig' is not produced by scripts/$slug/make_figures.jl")
            end
        end

        # Check 3a: \label / \eqref / \ref
        append!(mismatches, check_tex_labels_and_refs(raw_tex, "$dir_name.tex"))

        # Check 4a & 4b: Benchmark run date and sync-checked numbers
        append!(mismatches,
            check_tex_benchmark_sync(raw_tex, "$dir_name.tex", assets_dir, canonical_date))
    end

    return (; status = isempty(mismatches) ? 0 : 1, mismatches)
end

function main(args = ARGS; io::IO = stdout)
    res = try
        run_sync_checks(args)
    catch e
        if e isa ArgumentError
            println(stderr, "error: ", e.msg)
            return 1
        end
        rethrow()
    end

    if isempty(res.mismatches)
        println(io, "check_notes_sync: OK (0 mismatches)")
    else
        println(io, "check_notes_sync: FAILED ($(length(res.mismatches)) mismatches)")
        for m in res.mismatches
            println(io, "  - ", m)
        end
    end
    return res.status
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
