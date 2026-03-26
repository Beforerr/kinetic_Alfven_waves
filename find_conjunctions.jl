"""
Find ELFIN + MMS/THEMIS nightside conjunction windows for KAW event search.

Criteria:
  - Both ELFIN and a THEMIS spacecraft are in the nightside MLT sector [21, 3]h
  - MLT separation ≤ ΔMLT_MAX (default 2 h)

Consecutive qualifying minutes (gap ≤ 5 min) are collapsed into a single
event window. Output: conjunction_candidates.csv, one row per window.

Reference events:
  - Shen et al. (2022) JGR: ELFIN + MMS
  - Shen et al. (2023) JGR: ELFIN + THEMIS-D, 10 July 2021 01:00–02:10 UT

Usage:
  julia --project find_conjunctions.jl
"""

using Speasy: get_data, times
using Dates
using Printf
using Statistics: median

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

const ELFIN_START = DateTime(2019, 1, 1)
const ELFIN_END   = DateTime(2022, 9, 17)   # ELFIN-A re-entry

const MLT_MIN  = 21.0   # nightside window start
const MLT_MAX  =  3.0   # nightside window end (wraps through midnight)
const ΔMLT_MAX =  2.0   # max MLT separation for conjunction [hours]

const MERGE_GAP_MIN  = 5   # merge windows separated by ≤ this many minutes
const ΔT_MAX_MIN     = 30  # max time separation between ELFIN and THEMIS samples [min]
const RE_KM          = 6371.0

# ---------------------------------------------------------------------------
# Speasy helpers
# ---------------------------------------------------------------------------

function fetch_sm_position(sc_id, t1, t2)
    var = get_data("ssc/$sc_id/sm",
                   Dates.format(t1, "yyyy-mm-dd"),
                   Dates.format(t2 + Day(1), "yyyy-mm-dd"))
    var === nothing && return nothing
    ts  = DateTime.(times(var))
    xyz = Matrix{Float64}(var.data)   # Nx3 [km]
    return ts, xyz
end

# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------

# MLT [0–24 h] from SM (x, y)
sm_to_mlt(x, y) = mod(12.0 + atan(y, x) * (12.0 / π), 24.0)

# True if MLT is within the nightside window [21, 3]h (wraps midnight)
is_nightside(mlt) = mlt ≥ MLT_MIN || mlt ≤ MLT_MAX

# MLT separation [0–12 h]
mlt_sep(a, b) = min(abs(a - b), 24.0 - abs(a - b))

# ---------------------------------------------------------------------------
# Event window collapsing
# ---------------------------------------------------------------------------

struct Window
    t_start   ::DateTime
    t_end     ::DateTime
    elfin     ::String
    sc        ::String
    mlts_elfin::Vector{Float64}
    mlts_sc   ::Vector{Float64}
    rs_sc     ::Vector{Float64}   # radial distance of eq. SC [RE]
end

summary_row(w) = (
    t_start    = w.t_start,
    t_end      = w.t_end,
    duration_m = round(Int, (w.t_end - w.t_start) / Minute(1)) + 1,
    elfin      = w.elfin,
    sc         = w.sc,
    MLT_elfin  = round(median(w.mlts_elfin), digits=2),
    MLT_sc     = round(median(w.mlts_sc),    digits=2),
    ΔMLT       = round(median(mlt_sep.(w.mlts_elfin, w.mlts_sc)), digits=2),
    R_sc       = round(median(w.rs_sc), digits=1),
)

"""Merge raw (time, elfin, sc, mlt_e, mlt_sc) hits into event windows."""
function collapse_hits(hits)
    isempty(hits) && return Window[]
    # Sort by time within each (elfin, sc) pair
    sort!(hits, by = h -> (h.elfin, h.sc, h.t))

    windows = Window[]
    cur = nothing

    for h in hits
        if cur === nothing ||
           h.elfin != cur.elfin || h.sc != cur.sc ||
           h.t - cur.t_end > Minute(MERGE_GAP_MIN)
            cur !== nothing && push!(windows, cur)
            cur = Window(h.t, h.t, h.elfin, h.sc,
                         [h.mlt_e], [h.mlt_sc], [h.r_sc])
        else
            cur = Window(cur.t_start, h.t, cur.elfin, cur.sc,
                         push!(copy(cur.mlts_elfin), h.mlt_e),
                         push!(copy(cur.mlts_sc),    h.mlt_sc),
                         push!(copy(cur.rs_sc),      h.r_sc))
        end
    end
    cur !== nothing && push!(windows, cur)
    return windows
end

# ---------------------------------------------------------------------------
# Main search
# ---------------------------------------------------------------------------

function find_conjunctions(;
    t_start    = ELFIN_START,
    t_end      = ELFIN_END,
    chunk_days = 7,
    verbose    = true,
)
    elfin_ids = ["elfina", "elfinb"]
    eq_ids    = ["themisd", "themise", "themisa"]

    hits = NamedTuple{(:t, :elfin, :sc, :mlt_e, :mlt_sc, :r_sc), NTuple{6,Any}}[]
    t = t_start

    while t < t_end
        t_chunk = min(t + Day(chunk_days) - Second(1), t_end)
        verbose && @printf("  %s → %s\n", Date(t), Date(t_chunk))


        eq_pos = Dict{String,Any}()
        for sc in eq_ids
            r = fetch_sm_position(sc, t, t_chunk)
            r !== nothing && (eq_pos[sc] = r)
        end

        for elfin in elfin_ids
            res = fetch_sm_position(elfin, t, t_chunk)
            res === nothing && continue
            times_e, pos_e = res

            for i in eachindex(times_e)
                ti     = times_e[i]
                mlt_e  = sm_to_mlt(pos_e[i,1], pos_e[i,2])
                is_nightside(mlt_e) || continue

                for (sc, (ts_sc, pos_sc)) in eq_pos
                    j = searchsortedlast(ts_sc, ti)
                    (j == 0 || j > size(pos_sc, 1)) && continue

                    abs(ts_sc[j] - ti) ≤ Minute(ΔT_MAX_MIN) || continue
                    mlt_sc = sm_to_mlt(pos_sc[j,1], pos_sc[j,2])
                    is_nightside(mlt_sc) || continue
                    mlt_sep(mlt_e, mlt_sc) ≤ ΔMLT_MAX || continue
                    r_sc = sqrt(pos_sc[j,1]^2 + pos_sc[j,2]^2 + pos_sc[j,3]^2) / RE_KM

                    push!(hits, (t=ti, elfin=elfin, sc=sc,
                                 mlt_e=mlt_e, mlt_sc=mlt_sc, r_sc=r_sc))
                end
            end
        end

        t = t_chunk + Second(1)
    end

    return collapse_hits(hits)
end

# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

function write_csv(windows, path="conjunction_candidates.csv")
    isempty(windows) && (@warn "No candidates found."; return)
    open(path, "w") do io
        println(io, "t_start,t_end,duration_min,elfin,sc,MLT_elfin,MLT_sc,dMLT,R_sc")
        for w in windows
            s = summary_row(w)
            @printf(io, "%s,%s,%d,%s,%s,%.2f,%.2f,%.2f,%.1f\n",
                s.t_start, s.t_end, s.duration_m,
                s.elfin, s.sc,
                s.MLT_elfin, s.MLT_sc, s.ΔMLT, s.R_sc)
        end
    end
    println("Wrote $(length(windows)) event windows → $path")
end

function print_summary(windows; top=30)
    isempty(windows) && (@warn "No candidates found."; return)
    sorted = sort(windows, by = w -> summary_row(w).ΔMLT)
    n = min(top, length(sorted))
    println("\n$(length(windows)) event windows (top $n by ΔMLT):\n")
    @printf("%-22s %-22s %5s %-8s %-10s %7s %7s %6s %6s\n",
            "t_start", "t_end", "dur", "ELFIN", "SC",
            "MLT_fp", "MLT_sc", "ΔMLT", "R_sc")
    println("─"^110)
    for w in first(sorted, n)
        s = summary_row(w)
        @printf("%-22s %-22s %5d %-8s %-10s %7.2f %7.2f %6.2f %6.1f\n",
                s.t_start, s.t_end, s.duration_m,
                s.elfin, s.sc, s.MLT_elfin, s.MLT_sc, s.ΔMLT, s.R_sc)
    end
end

# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if abspath(PROGRAM_FILE) == @__FILE__
    println("="^60)
    println("ELFIN–THEMIS Nightside Conjunction Scanner")
    println("="^60)
    @printf("Mission  : %s → %s\n", ELFIN_START, ELFIN_END)
    @printf("MLT window: [%.0fh, %.0fh] (nightside)\n", MLT_MIN, MLT_MAX)
    @printf("ΔMLT ≤ %.1fh\n\n", ΔMLT_MAX)

    windows = find_conjunctions(verbose=true)
    print_summary(windows)
    write_csv(windows)
end
