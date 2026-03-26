"""
THEMIS Figure 1-style KAW overview plot.

Reproduces the multi-panel overview from Shen et al. (2023) Figure 1b for any
THEMIS spacecraft and time interval.  Panels (top to bottom):
  1. AL index [nT]  (substorm activity proxy)
  2. Bx, By, Bz GSM [nT]  (FGM spin-resolution ~3 s)
  3. θ_DF = arctan(Bz / √(Bx²+By²))  [deg]  (dipolarization angle)
  4. Ion earthward flow Vx [km/s]  (MOM)
  5. Energetic electron flux [eV/(cm²·s·sr·eV)]  (SST, one line per channel)
  6. FBK electric field spectrogram [Hz vs t]  (log power, mV/m)
  7. ∫|E| (all FBK channels)  [mV/m]  (KAW amplitude proxy)

Data sources (CDAWeb):
  FGM  : TH{SC}_L2_FGM/th{sc}_fgs_gsm
  MOM  : TH{SC}_L2_MOM/th{sc}_peim_velocity_gse
  SST  : TH{SC}_L2_SST/th{sc}_psef_en_eflux
  FBK  : TH{SC}_L2_FBK/th{sc}_fb_edc12   (6 channels, DC-coupled)
  AL   : OMNI_HRO_1MIN/AL_INDEX

Usage:
  julia --project overview_plot.jl
  # → produces test_overview_thd_20210710.png

  # standalone figure:
  include("overview_plot.jl")
  fig = plot_themis_overview("thd", DateTime(2021,7,10,1,0), DateTime(2021,7,10,2,10))

  # embedded in a larger figure:
  fig = Figure()
  plot_themis_overview(fig[1, 1], "thd", DateTime(2021,7,10,1,0), DateTime(2021,7,10,2,10))
"""

using CDAWeb
using CairoMakie
using Dates
using Printf

# `sc` is the two-letter suffix, e.g. "thd", "tha", "the".
function fetch_themis_overview(sc, t1, t2)
    SC = uppercase(sc)
    _get(path) = CDAWeb.get_data(path, t1, t2)
    return (;
        al  = _get("OMNI_HRO_1MIN/AL_INDEX"),
        fgm = _get("$(SC)_L2_FGM/$(sc)_fgs_gsm"),
        mom = _get("$(SC)_L2_MOM/$(sc)_peim_velocity_gse"),
        sst = _get("$(SC)_L2_SST/$(sc)_psef_en_eflux"),
        fbk = _get("$(SC)_L2_FBK/$(sc)_fb_edc12"),
    )
end

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# θ_DF: dipolarization angle [deg]. Bx, By, Bz in columns 1,2,3
θ_DF(B) = @. rad2deg(atan(B[:, 3], sqrt(B[:, 1]^2 + B[:, 2]^2)))

# Trim a (times, data) pair to [t1, t2].
function trim(ts, data, t1, t2)
    mask = t1 .≤ ts .≤ t2
    return ts[mask], ndims(data) == 1 ? data[mask] : data[mask, :]
end

# Extract times and data matrix from a 2-D CDAWeb variable (components × time).
_ts2D(v) = DateTime.(Array(v.dim[2]))
_mat(v)  = Array(v)'    # → (time, components)

# Extract times and values from a 1-D CDAWeb variable (time only).
_ts1D(v) = DateTime.(Array(v.dim[1]))
_vec(v)  = vec(Array(v))

# True if a CDAWeb variable has no time samples.
_isempty_var(v) = v === nothing || length(v.dim[end]) == 0

# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------

# vlines! rejects DateTime; convert to Makie's internal millisecond int first.
tlines!(ax, t; kwargs...) = vlines!(ax, Dates.value.(DateTime.(t)); kwargs...)

# ---------------------------------------------------------------------------
# DFB / BBF flag helpers
# ---------------------------------------------------------------------------

# Times where `values` crosses `threshold` from below (rising edge).
function _rising_crossings(ts, values, threshold)
    times = DateTime[]
    for i in 2:length(values)
        isfinite(values[i]) && isfinite(values[i-1]) || continue
        values[i-1] < threshold && values[i] ≥ threshold && push!(times, ts[i])
    end
    return times
end

# Times where `values` crosses `threshold` from above (falling edge).
function _falling_crossings(ts, values, threshold)
    times = DateTime[]
    for i in 2:length(values)
        isfinite(values[i]) && isfinite(values[i-1]) || continue
        values[i-1] ≥ threshold && values[i] < threshold && push!(times, ts[i])
    end
    return times
end

# Rolling maximum of |Bx| over a ±window centred on each point.
# B_lobe represents the lobe field strength at each time.
function _compute_b_lobe(ts, Bx, window=Minute(30))
    B_lobe = similar(Bx, Float64)
    for (i, t) in enumerate(ts)
        mask = (ts .≥ t - window) .& (ts .≤ t + window)
        B_lobe[i] = any(mask) ? maximum(abs.(Bx[mask])) : abs(Bx[i])
    end
    return B_lobe
end

# ---------------------------------------------------------------------------
# Core panel drawing
# ---------------------------------------------------------------------------

# Fill a grid position `gp` with the 7-panel overview layout. `d` is the NamedTuple returned by `fetch_themis_overview`.
function _draw_panels!(gp, d, sc, t1, t2; title_extra="")
    row_heights = [1, 2, 1, 1.5, 2, 2, 1.5]
    gl = GridLayout(gp)

    axes = Axis[]
    for (k, h) in enumerate(row_heights)
        ax = Axis(gl[k, 1], dim1_conversion=Makie.DateTimeConversion())
        push!(axes, ax)
        rowsize!(gl, k, Relative(h / sum(row_heights)))
    end

    for ax in axes[1:end-1]
        hidexdecorations!(ax, grid=false)
    end

    title_str = @sprintf("%s %s  %s – %s%s",
                         uppercase(sc),
                         Dates.format(t1, "dd u yyyy"),
                         Dates.format(t1, "HH:MM"),
                         Dates.format(t2, "HH:MM"),
                         title_extra == "" ? "" : "  ($title_extra)")
    Label(gl[0, 1:2], title_str, fontsize=13, font=:bold, tellwidth=false)

    # ---- Panel 1: AL index -------------------------------------------------
    ax = axes[1]; ax.ylabel = "AL [nT]"
    if !_isempty_var(d.al)
        ts, al = trim(_ts1D(d.al), _vec(d.al), t1, t2)
        lines!(ax, ts, al, color=:black, linewidth=0.8)
        hlines!(ax, [-200], color=(:red, 0.5), linestyle=:dash, linewidth=1)
    end

    # ---- Panel 2: B GSM ----------------------------------------------------
    ax = axes[2]; ax.ylabel = "B GSM [nT]"
    if !_isempty_var(d.fgm)
        ts, B = trim(_ts2D(d.fgm), _mat(d.fgm), t1, t2)
        lines!(ax, ts, B[:, 1], color=:blue,  linewidth=0.8, label="Bx")
        lines!(ax, ts, B[:, 2], color=:green, linewidth=0.8, label="By")
        lines!(ax, ts, B[:, 3], color=:red,   linewidth=0.8, label="Bz")
        hlines!(ax, [0], color=(:gray, 0.4), linewidth=0.6)
        axislegend(ax, position=:rt, labelsize=9, framevisible=false)
    end

    # ---- Panel 3: θ_DF -----------------------------------------------------
    ax = axes[3]; ax.ylabel = "θ_DF [°]"
    if !_isempty_var(d.fgm)
        ts, B = trim(_ts2D(d.fgm), _mat(d.fgm), t1, t2)
        lines!(ax, ts, θ_DF(B), color=:black, linewidth=0.8)
        hlines!(ax, [0, 30], color=(:gray, 0.4), linestyle=:dash, linewidth=0.6)
    end

    # ---- Panel 4: Ion Vx ---------------------------------------------------
    ax = axes[4]; ax.ylabel = "Vx [km/s]"
    if !_isempty_var(d.mom)
        ts, V = trim(_ts2D(d.mom), _mat(d.mom), t1, t2)
        lines!(ax, ts, V[:, 1], color=:black, linewidth=0.8)
        hlines!(ax, [0], color=(:gray, 0.4), linewidth=0.6)
    end

    # ---- Panel 5: SST electron flux (one line per energy channel) ----------
    ax = axes[5]
    ax.ylabel = "eV/(cm²·s·sr·eV)"
    if !_isempty_var(d.sst)
        ts, flux = trim(_ts2D(d.sst), _mat(d.sst), t1, t2)
        # Energy axis: (16, n_times), take first time column for representative values
        energies = vec(Array(d.sst.dim[1])[:, 1]) ./ 1000.0   # keV
        valid    = isfinite.(energies)
        en_valid = energies[valid]
        n_ch     = length(en_valid)
        colors   = cgrad(:rainbow, n_ch, rev=true)
        for (i, ch) in enumerate(findall(valid))
            y = ifelse.(flux[:, ch] .> 0, flux[:, ch], NaN)
            lines!(ax, ts, y, color=colors[i], linewidth=0.7,
                   label=@sprintf("%.0f keV", en_valid[i]))
        end
        ax.yscale = log10
        axislegend(ax, position=:rb, labelsize=7, framevisible=false,
                   nbanks=2, patchsize=(10, 6))
    end

    # ---- Panel 6: FBK spectrogram ------------------------------------------
    # colorrange covers 0.01–10 mV/m → log₁₀ ∈ (−2, 1)
    ax = axes[6]; ax.ylabel = "f [Hz]"
    if !_isempty_var(d.fbk)
        ts, edc = trim(_ts2D(d.fbk), _mat(d.fbk), t1, t2)
        if size(edc, 1) > 0
            freqs  = vec(Array(d.fbk.dim[1]))
            ord    = sortperm(freqs)
            mask   = t1 .≤ _ts2D(d.fbk) .≤ t2
            f_mat  = repeat(freqs[ord]', sum(mask), 1)
            ts_mat = repeat(ts, 1, size(f_mat, 2))
            logE   = log10.(max.(edc[:, ord], 1e-10))
            hm     = surface!(ax, ts_mat, f_mat, logE,
                              colormap=:inferno, colorrange=(-2, 1), shading=NoShading)
            Colorbar(gl[6, 2], hm, label="log₁₀ |E| [mV/m]", width=12)
            ax.yscale = log10
        end
    end

    # ---- Panel 7: Integrated |E| -------------------------------------------
    ax = axes[7]; ax.ylabel = "|E| [mV/m]"
    if !_isempty_var(d.fbk)
        ts, edc = trim(_ts2D(d.fbk), _mat(d.fbk), t1, t2)
        if size(edc, 1) > 0
            Erms = sqrt.(sum(edc .^ 2, dims=2) |> vec)
            lines!(ax, ts, Erms, color=:black, linewidth=0.8)
            ax.yscale = log10
        end
    end

    # ---- DFB flags: θ_DF rising through 30° (magenta dashed) ---------------
    if !_isempty_var(d.fgm)
        ts_fgm, B_fgm = trim(_ts2D(d.fgm), _mat(d.fgm), t1, t2)
        if size(B_fgm, 1) > 1
            dfb_times = _rising_crossings(ts_fgm, θ_DF(B_fgm), 30.0)
            for t in dfb_times
                tlines!(axes[3], t; color=:magenta, linestyle=:dash, linewidth=1.2)
            end
        end
    end

    # ---- BBF flags: Vx rising through 200 km/s (green dashed) --------------
    if !_isempty_var(d.mom)
        ts_mom, V_mom = trim(_ts2D(d.mom), _mat(d.mom), t1, t2)
        if size(V_mom, 1) > 1
            bbf_times = _rising_crossings(ts_mom, V_mom[:, 1], 200.0)
            for t in bbf_times
                tlines!(axes[4], t; color=:green, linestyle=:dash, linewidth=1.2)
            end
        end
    end

    # ---- Plasma-sheet entry: |Bx|/B_lobe falling through 0.3 (blue dashed) -
    if !_isempty_var(d.fgm)
        ts_fgm, B_fgm = trim(_ts2D(d.fgm), _mat(d.fgm), t1, t2)
        if size(B_fgm, 1) > 1
            Bx     = B_fgm[:, 1]
            B_lobe = _compute_b_lobe(ts_fgm, Bx)
            ratio  = abs.(Bx) ./ max.(B_lobe, 1e-6)
            ps_times = _falling_crossings(ts_fgm, ratio, 0.3)
            for t in ps_times
                tlines!(axes[2], t; color=:royalblue, linestyle=:dash, linewidth=1.2)
            end
        end
    end

    # ---- Finalize ----------------------------------------------------------
    # Link and set x-limits AFTER all data is plotted — linkxaxes! before
    # plotting triggers a stack overflow with DateTimeConversion in Makie 0.24.
    linkxaxes!(axes...)
    xlims!(axes[1], t1, t2)
    colgap!(gl, 5)
    rowgap!(gl, 3)

    return axes
end

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

"""
    plot_themis_overview(sc, t1, t2; outfile, title_extra)

Fetch data and produce a standalone 7-panel figure saved to `outfile`.
Returns the `Figure`.

    plot_themis_overview(gp::GridPosition, sc, t1, t2; title_extra)

Embed the 7-panel layout into an existing grid position `gp`.
Returns the vector of `Axis` objects.
"""
function plot_themis_overview(sc, t1, t2; outfile=nothing, title_extra="")
    @printf("Fetching data for %s %s → %s ...\n", uppercase(sc), t1, t2)
    d = fetch_themis_overview(sc, t1, t2)

    if outfile === nothing
        tag = Dates.format(t1, "yyyymmdd_HHMM")
        outfile = "overview_$(sc)_$(tag).png"
    end

    fig = Figure(size=(1000, 1200), fontsize=11)
    _draw_panels!(fig[1, 1], d, sc, t1, t2; title_extra)

    save(outfile, fig)
    println("Saved → $outfile")
    return fig
end

function plot_themis_overview(gp::GridPosition, sc, t1, t2; title_extra="")
    @printf("Fetching data for %s %s → %s ...\n", uppercase(sc), t1, t2)
    d = fetch_themis_overview(sc, t1, t2)
    return _draw_panels!(gp, d, sc, t1, t2; title_extra)
end

# ---------------------------------------------------------------------------
# Entry point: test with the Shen 2023 reference event
# ---------------------------------------------------------------------------

if abspath(PROGRAM_FILE) == @__FILE__
    sc = "thd"
    t1 = DateTime(2021, 7, 10, 1, 0)
    t2 = DateTime(2021, 7, 10, 2, 10)
    outfile = "test_overview_thd_20210710.png"

    println("Generating test overview for Shen et al. 2023 event...")
    println("  Spacecraft : THEMIS-D")
    println("  Interval   : $t1 – $t2 UT")

    plot_themis_overview(sc, t1, t2; outfile)
end
