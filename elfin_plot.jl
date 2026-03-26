"""
ELFIN particle data panels for KAW event analysis.

Reproduces the ELFIN precipitation panels from Shen et al. (2023) Figure 1c/1d.
Three sub-panels per ELFIN spacecraft:
  1. Near-perpendicular electron energy flux spectrogram (50–300 keV vs time)
  2. Jprec/Jperp ratio spectrogram (energy vs time)
  3. Jprec/Jperp line plots at 63, 138, 183 keV; isotropy boundary marked

Usage:
  include("overview_plot.jl")
  include("elfin_plot.jl")

  # Standalone ELFIN figure:
  fig = plot_elfin_panels("a", DateTime(2021,7,10,1,31), DateTime(2021,7,10,1,35))

  # Combined THEMIS + ELFIN figure (Shen 2023 Fig 1 style):
  fig = plot_combined("thd",
        [(probe="b", t1=DateTime(2021,7,10,1,6),  t2=DateTime(2021,7,10,1,10)),
         (probe="a", t1=DateTime(2021,7,10,1,31), t2=DateTime(2021,7,10,1,35))],
        DateTime(2021,7,10,1,0), DateTime(2021,7,10,2,10);
        outfile="combined_thd_20210710.png")
"""

using ELFINData
using DimensionalData
using CairoMakie
using Dates
using Printf
using GeoAACGM
using GeoCotrans

const _IB_THRESHOLD   = 0.5
const _RATIO_ENERGIES = [63.0, 138.0, 183.0]   # keV
const _RATIO_COLORS   = [:dodgerblue, :darkorange, :crimson]

# ---------------------------------------------------------------------------
# Data fetching
# ---------------------------------------------------------------------------

function fetch_elfin_panels(probe, t1, t2)
    fmt    = dateformat"yyyy-mm-ddTHH:MM:SS"
    trange = (Dates.format(t1, fmt), Dates.format(t2, fmt))
    spectra  = epd_spectral(trange; probe)
    ratio    = ELFINData.flux_ratio(spectra)
    state_ds = probe == "a" ? ELA_L1_STATE(trange) : ELB_L1_STATE(trange)
    pos_data = Array(state_ds["el$(probe)_pos_gei"])          # (3, nT)
    pos_time = DateTime.(Array(state_ds["el$(probe)_state_time"]))  # plain Vector{DateTime}
    ts_check = DateTime.(Array(lookup(spectra.perp, Ti)))
    has_data = any(t1 .≤ ts_check .≤ t2)
    return (; spectra, ratio, pos_data, pos_time, has_data)
end

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Extract (ts, energy_keV, array[nE × nT]) from an Energy×Time DimArray,
# optionally trimmed to [t1, t2].
function _unpack_da(da, t1=nothing, t2=nothing)
    arr = parent(da)                                        # plain Matrix — no DimArray wrapping
    ts  = DateTime.(Array(lookup(da, Ti)))                  # plain Vector{DateTime}
    en  = Float64.(Array(lookup(da, 1)))                    # plain Vector{Float64}
    if t1 !== nothing && t2 !== nothing
        mask = BitVector(t1 .≤ ts .≤ t2)
        ts   = ts[mask]
        arr  = arr[:, mask]
    end
    return ts, en, arr
end

# Geographic latitude [deg] from plain (3, nT) position array and time vector,
# trimmed to [t1, t2].
function _gei_lat(pos_data, pos_time, t1, t2)
    mask = BitVector(t1 .≤ pos_time .≤ t2)
    ts   = pos_time[mask]
    pos  = pos_data[:, mask]   # (3, nT_trimmed)
    x, y, z = pos[1, :], pos[2, :], pos[3, :]
    r   = sqrt.(x .^ 2 .+ y .^ 2 .+ z .^ 2)
    lat = rad2deg.(asin.(clamp.(z ./ r, -1.0, 1.0)))
    return ts, lat
end

# Piecewise-linear interpolation (source times must be sorted ascending).
function _interp1(src_ts, src_val, dst_ts)
    n = length(src_ts)
    n < 2 && return fill(NaN, length(dst_ts))
    src_ms = Float64[Millisecond(t - src_ts[1]).value for t in src_ts]
    dst_ms = Float64[Millisecond(t - src_ts[1]).value for t in dst_ts]
    out = Vector{Float64}(undef, length(dst_ms))
    for (k, t) in enumerate(dst_ms)
        i  = clamp(searchsortedfirst(src_ms, t) - 1, 1, n - 1)
        j  = i + 1
        dv = src_ms[j] - src_ms[i]
        α  = dv > 0 ? (t - src_ms[i]) / dv : 0.0
        out[k] = src_val[i] * (1 - α) + src_val[j] * α
    end
    return out
end

# Index of the energy channel closest to target_keV.
function _nearest_ch(en, target_keV)
    _, i = findmin(x -> abs(x - target_keV), en)
    return i
end

# Isotropy boundary: equatorward-most time (scanning from high→low |lat|)
# where Jprec/Jperp at the lowest 50–300 keV channel drops below _IB_THRESHOLD.
# ts/en/arr are already trimmed to the pass window.
function _detect_ib(ts, en, arr, pos_ts, pos_lat)
    isempty(ts) && return nothing
    mask = 50 .≤ en .≤ 300
    any(mask) || return nothing

    ch   = findfirst(mask)
    r1d  = arr[ch, :]
    alat = abs.(_interp1(pos_ts, abs.(pos_lat), ts))

    for i in sortperm(alat, rev=true)
        isnan(r1d[i]) && continue
        r1d[i] < _IB_THRESHOLD && return ts[i]
    end
    return nothing
end

# ---------------------------------------------------------------------------
# MLAT / MLT footprint helpers
# ---------------------------------------------------------------------------

"""
Compute AACGM MLAT [°] and MLT [h] for ELFIN from its GEI state data, trimmed to [t1, t2].
Returns `(ts, mlat, mlt)`.
"""
function _mlat_mlt(pos_data, pos_time, t1, t2)
    mask = BitVector(t1 .≤ pos_time .≤ t2)
    ts   = pos_time[mask]
    pos  = pos_data[:, mask]
    isempty(ts) && return ts, Float64[], Float64[]

    mlat = Vector{Float64}(undef, length(ts))
    mlt  = Vector{Float64}(undef, length(ts))

    for i in eachindex(ts)
        t      = ts[i]
        x_geo  = gei2geo(pos[:, i], t)
        mlt[i] = get_mlt(x_geo, t)
        m_lat, _, _ = geo2aacgm(x_geo, t)
        mlat[i] = m_lat
    end
    return ts, mlat, mlt
end

# ---------------------------------------------------------------------------
# Spectrogram helper
# ---------------------------------------------------------------------------

# Plot an Energy×Time spectrogram on `ax`, filtering to 50–300 keV.
# arr has shape (nE, nT). Uses log10 if use_log=true.
function _elfin_spectrogram!(ax, gl, row, ts, en, arr, colorrange, colorlabel;
                              colormap=:inferno, use_log=true)
    nE, nT = length(en), length(ts)
    nT > 1 || return

    arr_f = Float64.(arr)
    arr_f[arr_f .== 0] .= NaN

    # (nT, nE) coordinate matrices: rows = time (→ x-axis), cols = energy (→ y-axis)
    ts_mat = repeat(ts,   1,  nE)   # (nT, nE)
    en_mat = repeat(en',  nT, 1)    # (nT, nE)
    z_mat  = use_log ? log10.(max.(arr_f', 1e-8)) : clamp.(arr_f', 0.0, Inf)
    z_mat[isnan.(arr_f')] .= NaN

    hm = surface!(ax, ts_mat, en_mat, z_mat; colormap, colorrange, shading=NoShading)
    Colorbar(gl[row, 2], hm; label=colorlabel, width=12)
    ax.yscale = log10
    ylims!(ax, extrema(en)...)
end

# ---------------------------------------------------------------------------
# Panel drawing
# ---------------------------------------------------------------------------

"""
Fill grid position `gp` with the 3-panel ELFIN layout.
`d` is the NamedTuple from `fetch_elfin_panels`.
"""
function _draw_elfin_panels!(gp, d, probe, t1, t2; title_extra="")
    gl          = GridLayout(gp)
    row_heights = [0.8, 2.0, 2.0, 1.5]

    axes = Axis[]
    for (k, h) in enumerate(row_heights)
        ax = Axis(gl[k, 1], dim1_conversion=Makie.DateTimeConversion())
        push!(axes, ax)
        rowsize!(gl, k, Relative(h / sum(row_heights)))
    end
    hidexdecorations!.(axes[1:end-1], grid=false)

    sc_label  = probe == "a" ? "ELFIN-A" : "ELFIN-B"
    title_str = isempty(title_extra) ?
        @sprintf("%s  %s – %s", sc_label, Dates.format(t1, "HH:MM"), Dates.format(t2, "HH:MM")) :
        @sprintf("%s  %s – %s  (%s)", sc_label, Dates.format(t1, "HH:MM"), Dates.format(t2, "HH:MM"), title_extra)
    Label(gl[0, 1:2], title_str, fontsize=13, font=:bold, tellwidth=false)

    # ---- Panel 1: MLT (left) + MLAT (right) timeseries --------------------
    axes[1].ylabel = "MLT [h]"
    ax_mlat = Axis(gl[1, 1], dim1_conversion=Makie.DateTimeConversion(),
                   yaxisposition=:right, ylabel="MLAT [°]",
                   ylabelcolor=:crimson, yticklabelcolor=:crimson)
    hidespines!(ax_mlat, :l, :t, :b)
    hidexdecorations!(ax_mlat, grid=false)
    ts_fp = mlat_fp = mlt_fp = nothing
    if d.pos_data !== nothing
        ts_fp, mlat_fp, mlt_fp = _mlat_mlt(d.pos_data, d.pos_time, t1, t2)
        if !isempty(ts_fp)
            lines!(axes[1], ts_fp, mlt_fp;  color=:dodgerblue, linewidth=1.2)
            lines!(ax_mlat, ts_fp, mlat_fp; color=:crimson,    linewidth=1.2)
        end
    end

    # ---- Panel 2: Near-perpendicular energy flux spectrogram ---------------
    axes[2].ylabel = "Energy [keV]"
    ts_perp = en_perp = perp = nothing
    if d.spectra !== nothing
        ts_perp, en_perp, perp = _unpack_da(d.spectra.perp, t1, t2)
        _elfin_spectrogram!(axes[2], gl, 2, ts_perp, en_perp, perp,
                            (3.0, 8.0), "log₁₀ eFlux\n[eV/(cm²·s·sr·eV)]")
    end

    # ---- Panel 3: Jprec/Jperp ratio spectrogram ----------------------------
    axes[3].ylabel = "Energy [keV]"
    ts_r = en_r = r_arr = nothing
    if d.ratio !== nothing
        ts_r, en_r, r_arr = _unpack_da(d.ratio, t1, t2)
        _elfin_spectrogram!(axes[3], gl, 3, ts_r, en_r, r_arr,
                            (-2.0, 0.0), "log₁₀ Jprec/Jperp"; colormap=:RdYlBu_10)
    end

    # ---- Panel 4: Jprec/Jperp line plots -----------------------------------
    axes[4].ylabel = "Jprec/Jperp"
    if ts_r !== nothing
        for (target, col) in zip(_RATIO_ENERGIES, _RATIO_COLORS)
            ch  = _nearest_ch(en_r, target)
            lbl = @sprintf("%.0f keV", en_r[ch])
            lines!(axes[4], ts_r, r_arr[ch, :]; color=col, linewidth=1.0, label=lbl)
        end
        hlines!(axes[4], [_IB_THRESHOLD]; color=(:gray, 0.5), linestyle=:dash, linewidth=0.8)
        axes[4].yscale = log10
        ylims!(axes[4], 1e-3, 10.0)
        axislegend(axes[4], position=:rt, labelsize=9, framevisible=false)
    end

    # ---- Isotropy boundary -------------------------------------------------
    ib_time = nothing
    if ts_r !== nothing && d.pos_data !== nothing
        pos_ts, pos_lat = _gei_lat(d.pos_data, d.pos_time, t1, t2)
        ib_time = _detect_ib(ts_r, en_r, r_arr, pos_ts, pos_lat)
    end

    if ib_time !== nothing
        ib_kw = (; color=(:gray, 0.7), linestyle=:dash, linewidth=1.2)
        tlines!(axes[2], [ib_time]; ib_kw...)
        tlines!(axes[3], [ib_time]; ib_kw...)
        tlines!(axes[4], [ib_time]; ib_kw...)
    end

    # ---- Finalize ----------------------------------------------------------
    ts_data = ts_perp !== nothing && !isempty(ts_perp) ? ts_perp :
              ts_r    !== nothing && !isempty(ts_r)    ? ts_r    : nothing
    linkxaxes!(axes..., ax_mlat)
    if ts_data !== nothing
        t_lo, t_hi = extrema(ts_data)
        xlims!(axes[1], t_lo, t_hi)
        if ts_fp !== nothing && !isempty(ts_fp)
            vis = t_lo .≤ ts_fp .≤ t_hi
            if any(vis)
                mlt_lo, mlt_hi   = extrema(mlt_fp[vis])
                mlt_pad          = max((mlt_hi - mlt_lo) * 0.1, 0.3)
                ylims!(axes[1], mlt_lo - mlt_pad, mlt_hi + mlt_pad)
                mlat_lo, mlat_hi = extrema(mlat_fp[vis])
                mlat_pad         = max((mlat_hi - mlat_lo) * 0.1, 1.0)
                ylims!(ax_mlat, mlat_lo - mlat_pad, mlat_hi + mlat_pad)
            end
        end
    else
        xlims!(axes[1], t1, t2)
    end
    colsize!(gl, 2, Fixed(35))
    colgap!(gl, 5)
    rowgap!(gl, 3)

    return axes
end

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

"""
    plot_elfin_panels(probe, t1, t2; outfile)

Fetch data and produce a standalone 3-panel figure saved to `outfile`.
Returns the `Figure`.

    plot_elfin_panels(gp::GridPosition, probe, t1, t2; title_extra)

Embed the 3-panel layout into an existing grid position `gp`.
Returns the vector of `Axis` objects.
"""
function plot_elfin_panels(probe, t1, t2; outfile=nothing)
    @printf("Fetching ELFIN-%s data %s → %s ...\n", uppercase(probe), t1, t2)
    d = fetch_elfin_panels(probe, t1, t2)
    isnothing(outfile) && (outfile = "elfin_$(probe)_$(Dates.format(t1, "yyyymmdd_HHMM")).png")
    fig = Figure(size=(600, 700))
    _draw_elfin_panels!(fig[1, 1], d, probe, t1, t2)
    save(outfile, fig)
    println("Saved → $outfile")
    return fig
end

function plot_elfin_panels(gp::GridPosition, probe, t1, t2; title_extra="")
    @printf("Fetching ELFIN-%s data %s → %s ...\n", uppercase(probe), t1, t2)
    d = fetch_elfin_panels(probe, t1, t2)
    return _draw_elfin_panels!(gp, d, probe, t1, t2; title_extra)
end

# ---------------------------------------------------------------------------
# Combined THEMIS + ELFIN figure
# ---------------------------------------------------------------------------

"""
    plot_combined(themis_sc, elfin_passes, t1, t2; outfile, title_extra)

Shen 2023 Figure 1-style combined plot: THEMIS panels on the left, one ELFIN
column per pass on the right.  ELFIN columns use ELFIN native time (zoomed to
the actual pass window).

`elfin_passes` is a vector of NamedTuples `(probe, t1, t2)`.
The closest-in-time pass should be listed first (it determines the main filename).
Returns the `Figure`.

# Example
```julia
include("overview_plot.jl")
include("elfin_plot.jl")
fig = plot_combined("thd",
      [(probe="b", t1=DateTime(2021,7,10,1,6),  t2=DateTime(2021,7,10,1,10)),
       (probe="a", t1=DateTime(2021,7,10,1,31), t2=DateTime(2021,7,10,1,35))],
      DateTime(2021,7,10,1,0), DateTime(2021,7,10,2,10);
      outfile="combined_thd_20210710.png")
```
"""
function plot_combined(themis_sc, elfin_passes, t1, t2;
                       outfile=nothing, title_extra="")
    n_elfin = length(elfin_passes)

    if outfile === nothing
        probes_str = join([uppercase(string(p.probe)) for p in elfin_passes], "_EL")
        tag        = Dates.format(t1, "yyyymmdd_HHMM")
        outfile    = "combined_$(themis_sc)_EL$(probes_str)_$(tag).png"
    end

    # --- Fetch all data upfront ---
    @printf("Fetching THEMIS-%s overview %s → %s ...\n", uppercase(themis_sc), t1, t2)
    d_them = fetch_themis_overview(themis_sc, t1, t2)

    elfin_data = []
    for p in elfin_passes
        @printf("Fetching ELFIN-%s %s → %s ...\n", uppercase(string(p.probe)), p.t1, p.t2)
        push!(elfin_data, fetch_elfin_panels(string(p.probe), p.t1, p.t2))
    end

    if !any(d.has_data for d in elfin_data)
        println("Skipping $outfile — no ELFIN EPD data in window")
        return nothing
    end

    # Keep only passes that have data
    passes_with_data = [p for (p, d) in zip(elfin_passes, elfin_data) if d.has_data]
    elfin_data       = [d for d in elfin_data if d.has_data]
    n_elfin          = length(passes_with_data)

    # --- Layout: THEMIS left column, all ELFIN passes stacked in right column ---
    fig_h = round(Int, 300 + 350 * max(n_elfin, 1))
    fig   = Figure(size=(1200, fig_h), fontsize=11)

    _draw_panels!(fig[1:n_elfin, 1], d_them, themis_sc, t1, t2; title_extra)
    colsize!(fig.layout, 1, Relative(0.60))

    for (k, (p, d_elf)) in enumerate(zip(passes_with_data, elfin_data))
        _draw_elfin_panels!(fig[k, 2], d_elf, string(p.probe), p.t1, p.t2)
    end
    colsize!(fig.layout, 2, Relative(0.40))

    save(outfile, fig)
    println("Saved → $outfile")
    return fig
end

# ---------------------------------------------------------------------------
# Entry point: reproduce Shen 2023 Figure 1 combined plot
# ---------------------------------------------------------------------------

if abspath(PROGRAM_FILE) == @__FILE__
    include("overview_plot.jl")

    println("Generating combined THEMIS-D + ELFIN-B/A plot for Shen 2023 reference event...")
    println("  THEMIS-D  : 2021-07-10 01:00 – 02:10 UT")
    println("  ELFIN-B   : 01:06 – 01:10 UT  (growth phase)")
    println("  ELFIN-A   : 01:31 – 01:35 UT  (expansion phase)")

    passes = [
        (probe="b", t1=DateTime(2021, 7, 10, 1, 6),  t2=DateTime(2021, 7, 10, 1, 10)),
        (probe="a", t1=DateTime(2021, 7, 10, 1, 31), t2=DateTime(2021, 7, 10, 1, 35)),
    ]

    plot_combined("thd", passes,
                  DateTime(2021, 7, 10, 1, 0), DateTime(2021, 7, 10, 2, 10);
                  outfile="combined_thd_20210710.png")
end
