"""
Batch combined THEMIS + ELFIN plots from conjunction_candidates.csv.

Layout follows Shen 2023 Figure 1:
  - THEMIS multi-panel overview on the left (padded ±pad_minutes around ELFIN passes)
  - One ELFIN column per spacecraft pass on the right (ELFIN native time)

Pairing (D-03/D-05): ELFIN-A and ELFIN-B passes that start within `pair_gap_min`
of each other (same orbit) are combined into a single figure. Remaining
unpaired passes get their own figure. All passes associated with a THEMIS
event are plotted — first/closest pass is the main figure, others are aux.

Usage:
  include("overview_plot.jl")
  include("elfin_plot.jl")
  include("batch_plot.jl")
  plot_all_candidates("conjunction_candidates.csv"; outdir="plots/")
"""

# SSCWeb ID → CDAWeb two-letter suffix
_sc_to_cdaweb(sc) = get(
    Dict("themisa" => "tha", "themisd" => "thd", "themise" => "the"),
    sc, nothing)

# SSCWeb ELFIN ID → single-letter probe
_elfin_probe(elfin) = elfin == "elfina" ? "a" : "b"

# ---------------------------------------------------------------------------
# CSV reader
# ---------------------------------------------------------------------------

function _read_conjunction_csv(path)
    lines = readlines(path)
    isempty(lines) && return []
    header = split(lines[1], ",")
    fmt    = dateformat"yyyy-mm-ddTHH:MM:SS"
    i_t1   = findfirst(==("t_start"), header)
    i_t2   = findfirst(==("t_end"),   header)
    i_el   = findfirst(==("elfin"),   header)
    i_sc   = findfirst(==("sc"),      header)

    rows = NamedTuple[]
    for line in lines[2:end]
        isempty(strip(line)) && continue
        cols = split(line, ",")
        push!(rows, (
            t_start = DateTime(cols[i_t1], fmt),
            t_end   = DateTime(cols[i_t2], fmt),
            elfin   = cols[i_el],
            sc      = cols[i_sc],
        ))
    end
    return rows
end

# ---------------------------------------------------------------------------
# Pass grouping
# ---------------------------------------------------------------------------

"""
Group conjunction rows into figures. Each figure contains:
  - one THEMIS SC
  - 1–2 ELFIN passes (A and B if they start within `pair_gap_min`)

Returns a vector of groups; each group is a NamedTuple:
  (sc, passes::Vector{(probe, t1, t2)}, themis_t1, themis_t2)
"""
function _group_passes(rows; pad_minutes=30, pair_gap_min=60)
    sort!(rows, by = r -> r.t_start)
    used = falses(length(rows))
    groups = []

    for i in eachindex(rows)
        used[i] && continue
        used[i] = true
        ri = rows[i]

        sc_cdaweb = _sc_to_cdaweb(ri.sc)
        sc_cdaweb === nothing && continue

        passes = [(probe=_elfin_probe(ri.elfin), t1=ri.t_start, t2=ri.t_end)]

        # Pair with the other ELFIN probe if close in time and same THEMIS SC
        for j in (i+1):length(rows)
            used[j] && continue
            rj = rows[j]
            rj.sc != ri.sc && continue          # different THEMIS SC — skip
            rj.elfin == ri.elfin && continue    # same probe — skip
            rj.t_start - ri.t_start > Minute(pair_gap_min) && break
            push!(passes, (probe=_elfin_probe(rj.elfin), t1=rj.t_start, t2=rj.t_end))
            used[j] = true
            break
        end

        sort!(passes, by = p -> p.t1)
        t1_all = passes[1].t1   - Minute(pad_minutes)
        t2_all = passes[end].t2 + Minute(pad_minutes)

        push!(groups, (sc=sc_cdaweb, passes=passes, themis_t1=t1_all, themis_t2=t2_all))
    end
    return groups
end

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

"""
    plot_all_candidates(csvfile; outdir, pad_minutes, pair_gap_min)

Read `conjunction_candidates.csv` and generate one combined THEMIS + ELFIN
figure per event group.  ELFIN-A and ELFIN-B passes within `pair_gap_min`
of each other are shown side by side in the same figure.
"""
function plot_all_candidates(csvfile="conjunction_candidates.csv";
                              outdir="plots",
                              pad_minutes=30,
                              pair_gap_min=60)
    mkpath(outdir)
    rows   = _read_conjunction_csv(csvfile)
    groups = _group_passes(rows; pad_minutes, pair_gap_min)

    println("$(length(groups)) figures to generate → $outdir/")

    for g in groups
        probe_str = join([uppercase(p.probe) for p in g.passes], "_EL")
        tag       = Dates.format(g.passes[1].t1, "yyyymmdd_HHMM")
        fname     = joinpath(outdir, "combined_$(g.sc)_EL$(probe_str)_$(tag).png")

        try
            plot_combined(g.sc, g.passes, g.themis_t1, g.themis_t2; outfile=fname)
        catch e
            @warn "Failed $(g.sc) $tag: $e"
        end
    end
    println("Done.")
end
