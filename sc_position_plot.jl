"""
THEMIS-ELFIN conjugate spacecraft position plot.

Reproduces the panel (a) style from Shen et al. (2023) Figure 1, showing
spacecraft positions in GSM coordinates with T01 magnetic field line traces.

Panels (left to right):
  1. GSM X-Z projection  (noon-midnight meridian plane)
  2. GSM X-Y projection  (equatorial plane)

Data sources:
  Positions : SSCWeb via Speasy (`ssc/<id>/gsm`)
  T01 params: OMNI 1-min via CDAWeb (Pressure, SYM_H, BY/BZ_GSM)

Usage:
  julia --project sc_position_plot.jl
  # → produces sc_positions_thd_20210710.png

  # Standalone / embedded:
  include("sc_position_plot.jl")
  fig = plot_sc_positions("thd", DateTime(2021,7,10,1,0), DateTime(2021,7,10,2,10))
"""

using Speasy
using TsyganenkoModels
using GeoCotrans
using OrdinaryDiffEqTsit5
using CairoMakie
using CDAWeb
using Dates
using Printf
using Statistics
using LinearAlgebra

const RE_KM = 6371.0   # Earth radius [km]

# ---------------------------------------------------------------------------
# Data helpers
# ---------------------------------------------------------------------------

"""
    fetch_positions(t1, t2) -> NamedTuple

Fetch GSM positions [RE] and timestamps for THEMIS-D/A/E and ELFIN-A/B.
Missing spacecraft silently return `nothing`.
"""
function fetch_positions(t1, t2)
    function _pos(id)
        v = Speasy.get_data("ssc/$(id)/gsm", t1, t2)
        ts = DateTime.(v.dims[1])
        xyz = v.data ./ RE_KM    # km → RE
        return (; ts, xyz)
    end
    return (;
        thd = _pos("themisd"),
        tha = _pos("themisa"),
        the = _pos("themise"),
        ela = _pos("elfina"),
        elb = _pos("elfinb"),
    )
end

"""
    fetch_t01_params(t1, t2) -> NamedTuple

Fetch median T01 solar wind input parameters from OMNI 1-min data.
Returns `(; pdyn, dst, byimf, bzimf)` with clipped values within T01 valid range.
"""
function fetch_t01_params(t1, t2)
    function _median_omni(var, valid_range)
        v = CDAWeb.get_data("OMNI_HRO_1MIN/$var", t1, t2)
        ts = DateTime.(Array(v.dim[1]))
        arr = vec(Array(v))[t1 .≤ ts .≤ t2]
        lo, hi = valid_range
        vals = filter(x -> isfinite(x) && lo ≤ x ≤ hi, arr)
        isempty(vals) && return (lo + hi) / 2
        return median(vals)
    end
    pdyn = clamp(_median_omni("Pressure", (0.01, 20.0)), 0.5, 10.0)
    dst = clamp(_median_omni("SYM_H", (-500.0, 50.0)), -100.0, 20.0)
    byimf = clamp(_median_omni("BY_GSM", (-100.0, 100.0)), -10.0, 10.0)
    bzimf = clamp(_median_omni("BZ_GSM", (-100.0, 100.0)), -10.0, 10.0)
    return (; pdyn, dst, byimf, bzimf)
end

# Trace both legs of a magnetic field line through `r0` [RE, GSM]
function trace_fieldline(model, t, r0; r_inner = 1.02, r_outer = 30.0)
    pos = GSM(r0...)
    sol_p = GeoCotrans.trace(pos, t, Tsit5(); model, dir = 1, r0 = r_inner, rlim = r_outer)
    sol_m = GeoCotrans.trace(pos, t, Tsit5(); model, dir = -1, r0 = r_inner, rlim = r_outer)
    return sol_p, sol_m
end

# ---------------------------------------------------------------------------
# Drawing helpers
# ---------------------------------------------------------------------------

"""Draw a filled circle representing Earth with day/night shading."""
function draw_earth!(ax; n = 200)
    θ = range(0, 2π, length = n)
    # Night side (x < 0): dark gray
    θnight = range(π / 2, 3π / 2, length = n ÷ 2)
    xs_n = cos.(θnight)
    ys_n = sin.(θnight)
    poly!(ax, Point2f.(vcat(xs_n, [0.0]), vcat(ys_n, [0.0])), color = (:gray30, 1.0), strokewidth = 0)
    # Day side (x > 0): light yellow
    θday = vcat(range(-π / 2, π / 2, length = n ÷ 2))
    xs_d = cos.(θday)
    ys_d = sin.(θday)
    poly!(ax, Point2f.(vcat(xs_d, [0.0]), vcat(ys_d, [0.0])), color = (:lightyellow, 1.0), strokewidth = 0)
    # Outline
    return lines!(ax, cos.(θ), sin.(θ), color = :black, linewidth = 1.2)
end

# ---------------------------------------------------------------------------
# Core plot
# ---------------------------------------------------------------------------

# Spacecraft display metadata (label, color, marker)
const SC_META = (;
    thd = (label = "THD", color = :royalblue, marker = :circle),
    tha = (label = "THA", color = :crimson, marker = :utriangle),
    the = (label = "THE", color = :darkorange, marker = :dtriangle),
    ela = (label = "ELA", color = :forestgreen, marker = :star5),
    elb = (label = "ELB", color = :purple, marker = :diamond),
)

# Return the index in `ts` closest to `t_ref`.
_nearest_idx(ts, t_ref) = argmin(abs.(ts .- t_ref))

"""
    _draw_position_panels!(gl, pos, t01_model, t_ref; xrange, zrange, yrange)

Draw the X-Z and X-Y GSM position panels into GridLayout `gl`.
"""
function _draw_position_panels!(gl, pos, t01_model, t_ref; xrange = (-15, 5), zrange = (-5, 10), yrange = (-10, 10))
    ax_xz = Axis(
        gl[1, 1],
        xlabel = "GSM X [Rₑ]", ylabel = "GSM Z [Rₑ]",
        title = "GSM X-Z (noon-midnight)"
    )
    ax_xy = Axis(
        gl[1, 2],
        xlabel = "GSM X [Rₑ]", ylabel = "GSM Y [Rₑ]",
        title = "GSM X-Y (equatorial)"
    )

    for ax in (ax_xz, ax_xy)
        draw_earth!(ax)
        ax.aspect = DataAspect()
    end

    xlims!(ax_xz, xrange...)
    ylims!(ax_xz, zrange...)
    xlims!(ax_xy, xrange...)
    ylims!(ax_xy, yrange...)

    t = t_ref
    for sc in (:thd, :tha, :the, :ela, :elb)
        d = getfield(pos, sc)
        d === nothing && continue
        meta = getfield(SC_META, sc)

        ts = d.ts
        xyz = d.xyz    # (n, 3) in RE

        # Orbit traces
        lines!(ax_xz, xyz[:, 1], xyz[:, 3], color = (meta.color, 0.4), linewidth = 1.0)
        lines!(ax_xy, xyz[:, 1], xyz[:, 2], color = (meta.color, 0.4), linewidth = 1.0)

        # Representative position
        i = _nearest_idx(ts, t)
        r = xyz[i, :]
        scatter!(
            ax_xz, [r[1]], [r[3]], color = meta.color, marker = meta.marker,
            markersize = 12, label = meta.label
        )
        scatter!(
            ax_xy, [r[1]], [r[2]], color = meta.color, marker = meta.marker,
            markersize = 12, label = meta.label
        )

        # Field line trace for THEMIS
        if sc in (:thd, :tha, :the)
            sol_p, sol_m = trace_fieldline(t01_model, t, r)
            kw = (color = (meta.color, 0.7), linewidth = 0.8, linestyle = :dash, label = nothing)
            lines!(ax_xz, sol_p; idxs = (1, 3), kw...)
            lines!(ax_xz, sol_m; idxs = (1, 3), kw...)
            lines!(ax_xy, sol_p; idxs = (1, 2), kw...)
            lines!(ax_xy, sol_m; idxs = (1, 2), kw...)
        end
    end

    axislegend(ax_xz, position = :rt, labelsize = 9, framevisible = true)

    return ax_xz, ax_xy
end

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

"""
    plot_sc_positions(sc, t1, t2; outfile, t_ref, title_extra) -> Figure

Fetch spacecraft positions and produce a 2-panel GSM position figure saved to `outfile`.
`t_ref` is the representative time for position markers (default: midpoint of [t1,t2]).
Returns the `Figure`.

    plot_sc_positions(gp::GridPosition, sc, t1, t2; t_ref, title_extra) -> (ax_xz, ax_xy)

Embed the panels into an existing grid position `gp`. Returns the two `Axis` objects.
"""
function plot_sc_positions(t1, t2; outfile = nothing, t_ref = t1 + (t2 - t1) ÷ 2, title_extra = "")
    @printf("Fetching positions %s → %s ...\n", t1, t2)
    pos = fetch_positions(t1, t2)
    params = fetch_t01_params(t1, t2)
    @printf(
        "T01 params: pdyn=%.1f nPa  dst=%.0f nT  By=%.1f nT  Bz=%.1f nT\n",
        params.pdyn, params.dst, params.byimf, params.bzimf
    )
    model = TsyIGRF(T01(; params...))

    if outfile === nothing
        tag = Dates.format(t1, "yyyymmdd_HHMM")
        outfile = "sc_positions_$(tag).png"
    end

    fig = Figure(size = (900, 450), fontsize = 11)
    title_str = @sprintf(
        "Spacecraft Positions  %s  %s – %s UT%s",
        Dates.format(t1, "dd u yyyy"),
        Dates.format(t1, "HH:MM"),
        Dates.format(t2, "HH:MM"),
        title_extra == "" ? "" : "  ($title_extra)"
    )
    Label(fig[0, 1:2], title_str, fontsize = 12, font = :bold, tellwidth = false)

    gl = GridLayout(fig[1, 1:2])
    _draw_position_panels!(gl, pos, model, t_ref)
    colgap!(gl, 10)

    save(outfile, fig)
    println("Saved → $outfile")
    return fig
end

function plot_sc_positions(gp::GridPosition, t1, t2; t_ref = t1 + (t2 - t1) ÷ 2, title_extra = "")
    @printf("Fetching positions %s → %s ...\n", t1, t2)
    pos = fetch_positions(t1, t2)
    params = fetch_t01_params(t1, t2)
    model = TsyIGRF(T01(; params...))
    gl = GridLayout(gp)
    return _draw_position_panels!(gl, pos, model, t_ref)
end

# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if abspath(PROGRAM_FILE) == @__FILE__
    t1 = DateTime(2021, 7, 10, 1, 0)
    t2 = DateTime(2021, 7, 10, 2, 10)
    t_ref = DateTime(2021, 7, 10, 1, 35)
    outfile = "sc_positions_20210710.png"

    println("Generating spacecraft position plot for Shen et al. 2023 event...")
    println("  Interval : $t1 – $t2 UT")
    println("  Ref time : $t_ref UT")

    plot_sc_positions(t1, t2; t_ref, outfile)
end
