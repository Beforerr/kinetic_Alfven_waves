"""
Detailed plasma wave panel for KAW event analysis.

Reproduces Figure 4a from Shen et al. (2023): particle-burst magnetic and
electric field waveforms in field-aligned coordinates (FAC) with STFT
spectrograms.

Panels (top to bottom):
  1. B waveforms  [nT]   (B⊥1, B⊥2, B∥ overlaid, 1–60 Hz bandpass)
  2. E waveforms  [mV/m] (E⊥1, E⊥2, E∥ overlaid, 1–60 Hz bandpass)
  3. E⊥1 spectrogram  [mV²/m²/Hz]  (PSD, 1–60 Hz)
  4. B⊥1 spectrogram  [nT²/Hz]     (PSD, 1–60 Hz)
  5. B∥  spectrogram  [nT²/Hz]     (PSD, 1–60 Hz)

Data sources (CDAWeb):
  EFI  : TH{SC}_L2_EFP/th{sc}_efp_gsm  (particle burst, 128–512 sps)
  SCM  : TH{SC}_L2_SCM/th{sc}_scp_gsm  (particle burst, ~500 sps)
  FGM  : TH{SC}_L2_FGM/th{sc}_fgs_gsm  (spin-resolution, ~3 s)

Requires: `overview_plot.jl` must be loaded first (for shared helpers).

Usage:
  include("overview_plot.jl")
  include("wave_plot.jl")
  fig = plot_wave_detail("thd", DateTime(2021,7,10,1,26), DateTime(2021,7,10,1,27,20))
"""

using CDAWeb
using CairoMakie
using FFTW
using Dates
using Printf
using Statistics
using LinearAlgebra

# ---------------------------------------------------------------------------
# Data fetching
# ---------------------------------------------------------------------------

function fetch_wave_detail(sc, t1, t2)
    SC = uppercase(sc)
    _get(path) = CDAWeb.get_data(path, t1, t2)
    return (;
        efi = _get("$(SC)_L2_EFP/$(sc)_efp_gsm"),
        scm = _get("$(SC)_L2_SCM/$(sc)_scp_gsm"),
        fgm = _get("$(SC)_L2_FGM/$(sc)_fgs_gsm"),
    )
end

# ---------------------------------------------------------------------------
# Signal processing helpers
# ---------------------------------------------------------------------------

"""Smooth FGM data with a running mean and interpolate to target times."""
function _smooth_fgm(fgm_ts, fgm_B, target_ts; window=Minute(1))
    n = size(fgm_B, 1)
    smoothed = similar(fgm_B, Float64)
    hw = window ÷ 2

    for i in 1:n
        mask = (fgm_ts .≥ fgm_ts[i] - hw) .& (fgm_ts .≤ fgm_ts[i] + hw)
        for c in 1:3
            smoothed[i, c] = mean(fgm_B[mask, c])
        end
    end

    bg = Matrix{Float64}(undef, length(target_ts), 3)
    for c in 1:3
        bg[:, c] = _interp_linear(fgm_ts, smoothed[:, c], target_ts)
    end
    return bg
end

"""Simple linear interpolation of a 1-D signal onto new time grid."""
function _interp_linear(ts_src, vals, ts_dst)
    result = Vector{Float64}(undef, length(ts_dst))
    src_ms = Dates.value.(ts_src)
    dst_ms = Dates.value.(ts_dst)
    j = 1
    for (i, t) in enumerate(dst_ms)
        while j < length(src_ms) && src_ms[j+1] < t
            j += 1
        end
        if j ≥ length(src_ms)
            result[i] = vals[end]
        elseif j < 1 || src_ms[j] > t
            result[i] = vals[1]
        else
            dt = src_ms[j+1] - src_ms[j]
            w = dt == 0 ? 0.0 : (t - src_ms[j]) / dt
            result[i] = vals[j] * (1 - w) + vals[j+1] * w
        end
    end
    return result
end

"""Interpolate a 3-component matrix onto a new time grid."""
function _interp_to_grid(src_ts, src_mat, dst_ts)
    out = Matrix{Float64}(undef, length(dst_ts), 3)
    for c in 1:3
        out[:, c] = _interp_linear(src_ts, src_mat[:, c], dst_ts)
    end
    return out
end

"""Transform 3-component waveforms from GSM to field-aligned coordinates.

Returns `(perp1, perp2, par)` arrays.
"""
function _to_fac(scm_B, bg_B)
    n = size(scm_B, 1)
    B_perp1 = Vector{Float64}(undef, n)
    B_perp2 = Vector{Float64}(undef, n)
    B_par   = Vector{Float64}(undef, n)

    z_gsm = [0.0, 0.0, 1.0]
    x_gsm = [1.0, 0.0, 0.0]

    for i in 1:n
        b0 = @view bg_B[i, :]
        e_par = b0 / norm(b0)

        ref = abs(dot(e_par, z_gsm)) < 0.9 ? z_gsm : x_gsm
        e_p2 = cross(e_par, ref)
        e_p2 = e_p2 / norm(e_p2)
        e_p1 = cross(e_p2, e_par)

        s = @view scm_B[i, :]
        B_perp1[i] = dot(s, e_p1)
        B_perp2[i] = dot(s, e_p2)
        B_par[i]   = dot(s, e_par)
    end
    return B_perp1, B_perp2, B_par
end

"""In-place FFT bandpass filter between `flo` and `fhi` Hz with cosine taper."""
function _bandpass!(signal, fs; flo=1.0, fhi=60.0, taper_width=0.5)
    n = length(signal)
    F = rfft(signal)
    freqs = rfftfreq(n, fs)

    for (i, f) in enumerate(freqs)
        if f < flo - taper_width || f > fhi + taper_width
            F[i] = 0.0
        elseif f < flo
            F[i] *= 0.5 * (1 + cos(π * (flo - f) / taper_width))
        elseif f > fhi
            F[i] *= 0.5 * (1 + cos(π * (f - fhi) / taper_width))
        end
    end

    signal .= irfft(F, n)
    return signal
end

"""Continuous wavelet transform (Morlet) spectrogram via FFT convolution.

Returns `(freqs, ts_dec, psd)` where `freqs` are log-spaced target
frequencies, `ts_dec` are decimated DateTime values, and `psd` is power
spectral density [units²/Hz] with shape `(nfreq, ntime)`.
"""
function _cwt_spectrogram(signal, fs, ts; flo=1.0, fhi=100.0, nfreqs=60, ω₀=6.0, decimate=4)
    n = length(signal)
    n < 16 && return Float64[], DateTime[], Matrix{Float64}(undef, 0, 0)

    freqs = exp.(range(log(flo), log(fhi), length=nfreqs))
    S = rfft(signal)
    ξ = rfftfreq(n, fs)

    coeff = Matrix{ComplexF64}(undef, length(ξ), nfreqs)
    for (j, fc) in enumerate(freqs)
        s = ω₀ / (2π * fc)
        norm = (2π * s / (fs))^0.5 * π^(-0.25)
        @. coeff[:, j] = S * norm * exp(-0.5 * (2π * ξ * s - ω₀)^2)
    end

    full_W = irfft(coeff, n, 1)  # (n, nfreqs)

    # Decimate in time for manageable plot size
    idx = 1:decimate:n
    ts_dec = ts[idx]
    psd = Matrix{Float64}(undef, nfreqs, length(idx))
    for (i, k) in enumerate(idx)
        for j in 1:nfreqs
            s = ω₀ / (2π * freqs[j])
            psd[j, i] = abs2(full_W[k, j]) / s
        end
    end

    return freqs, ts_dec, psd
end

# ---------------------------------------------------------------------------
# Panel drawing
# ---------------------------------------------------------------------------

function _draw_wave_panels!(gp, d, sc, t1, t2; title_extra="")
    if _isempty_var(d.scm)
        gl = GridLayout(gp)
        Label(gl[1, 1], "No SCM burst data in window", fontsize=14, color=:gray)
        return Axis[]
    end

    scm_ts_full, scm_B_full = _ts2D(d.scm), _mat(d.scm)
    scm_ts, scm_B = trim(scm_ts_full, scm_B_full, t1, t2)
    replace!(x -> isnan(x) ? 0.0 : x, scm_B)

    if size(scm_B, 1) < 100
        gl = GridLayout(gp)
        Label(gl[1, 1], "Insufficient SCM burst data (<100 samples)", fontsize=14, color=:gray)
        return Axis[]
    end

    fgm_ts, fgm_B = _ts2D(d.fgm), _mat(d.fgm)

    # Detect sample rate from SCM
    dt_ms = Dates.value(scm_ts[2] - scm_ts[1])
    fs = 1000.0 / dt_ms

    flo, fhi = 1.0, 100.0

    # Compute background B and transform B-field to FAC
    bg_B = _smooth_fgm(fgm_ts, fgm_B, scm_ts)
    B_p1, B_p2, B_par = _to_fac(scm_B, bg_B)
    _bandpass!(B_p1, fs; flo, fhi)
    _bandpass!(B_p2, fs; flo, fhi)
    _bandpass!(B_par, fs; flo, fhi)

    # E-field: interpolate onto SCM time grid, transform to FAC, bandpass
    has_efi = !_isempty_var(d.efi)
    local E_p1, E_p2, E_par
    if has_efi
        efi_ts_full, efi_E_full = _ts2D(d.efi), _mat(d.efi)
        efi_ts, efi_E = trim(efi_ts_full, efi_E_full, t1, t2)
        replace!(x -> isnan(x) ? 0.0 : x, efi_E)
        if size(efi_E, 1) ≥ 100
            efi_on_scm = _interp_to_grid(efi_ts, efi_E, scm_ts)
            E_p1, E_p2, E_par = _to_fac(efi_on_scm, bg_B)
            _bandpass!(E_p1, fs; flo, fhi)
            _bandpass!(E_p2, fs; flo, fhi)
            _bandpass!(E_par, fs; flo, fhi)
        else
            has_efi = false
        end
    end

    # Compute wavelet spectrograms (1–100 Hz)
    f_Bp1, t_Bp1, psd_Bp1 = _cwt_spectrogram(B_p1, fs, scm_ts; flo, fhi)
    f_Bpar, t_Bpar, psd_Bpar = _cwt_spectrogram(B_par, fs, scm_ts; flo, fhi)

    local f_Ep1, t_Ep1, psd_Ep1
    if has_efi
        f_Ep1, t_Ep1, psd_Ep1 = _cwt_spectrogram(E_p1, fs, scm_ts; flo, fhi)
    end

    # ---- Layout: 5 panels (B waveforms, E waveforms, E⊥1 spec, B⊥1 spec, B∥ spec) ----
    row_heights = [1, 1, 1.5, 1.5, 1.5]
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

    title_str = @sprintf("%s Wave Detail  %s  %s – %s%s",
                         uppercase(sc),
                         Dates.format(t1, "dd u yyyy"),
                         Dates.format(t1, "HH:MM:SS"),
                         Dates.format(t2, "HH:MM:SS"),
                         title_extra == "" ? "" : "  ($title_extra)")
    Label(gl[0, 1:2], title_str, fontsize=13, font=:bold, tellwidth=false)

    comp_colors = (:royalblue, :crimson, :forestgreen)
    comp_labels = ["⊥1", "⊥2", "∥"]

    # ---- Panel 1: B waveforms (overlaid) ----
    ax = axes[1]; ax.ylabel = "B [nT]"
    for (sig, col, lbl) in zip([B_p1, B_p2, B_par], comp_colors, comp_labels)
        lines!(ax, scm_ts, sig, color=col, linewidth=0.5, label="B"*lbl)
    end
    hlines!(ax, [0], color=(:gray, 0.3), linewidth=0.5)
    axislegend(ax, position=:rt, framevisible=false, labelsize=9, patchsize=(12, 2), rowgap=0, padding=(0,0,0,0))

    # ---- Panel 2: E waveforms (overlaid) ----
    ax = axes[2]; ax.ylabel = "E [mV/m]"
    if has_efi
        for (sig, col, lbl) in zip([E_p1, E_p2, E_par], comp_colors, comp_labels)
            lines!(ax, scm_ts, sig, color=col, linewidth=0.5, label="E"*lbl)
        end
        hlines!(ax, [0], color=(:gray, 0.3), linewidth=0.5)
        axislegend(ax, position=:rt, framevisible=false, labelsize=9, patchsize=(12, 2), rowgap=0, padding=(0,0,0,0))
    else
        Label(gl[2, 1], "No EFI burst data", fontsize=12, color=:gray)
    end

    _spec_yticks = [1, 2, 5, 10, 20, 50, 100]
    _spec_ytickformat = values -> ["$(Int(v))" for v in values]

    # ---- Panel 3: E⊥1 spectrogram ----
    ax = axes[3]; ax.ylabel = "f [Hz]"
    if has_efi && length(t_Ep1) > 1 && length(f_Ep1) > 1
        ts_mat = repeat(reshape(t_Ep1, 1, :), length(f_Ep1), 1)
        f_mat  = repeat(f_Ep1, 1, length(t_Ep1))
        log_psd = log10.(max.(psd_Ep1, 1e-15))
        cr = _auto_colorrange(log_psd)
        hm = surface!(ax, ts_mat, f_mat, log_psd,
                       colormap=:inferno, colorrange=cr, shading=NoShading)
        Colorbar(gl[3, 2], hm, label="log₁₀ E⊥1² [mV²/m²/Hz]", width=10, labelsize=9)
        ax.yscale = log10
        ylims!(ax, flo, fhi)
        ax.yticks = _spec_yticks
        ax.ytickformat = _spec_ytickformat
    end

    # ---- Panel 4: B⊥1 spectrogram ----
    ax = axes[4]; ax.ylabel = "f [Hz]"
    if length(t_Bp1) > 1 && length(f_Bp1) > 1
        ts_mat = repeat(reshape(t_Bp1, 1, :), length(f_Bp1), 1)
        f_mat  = repeat(f_Bp1, 1, length(t_Bp1))
        log_psd = log10.(max.(psd_Bp1, 1e-15))
        cr = _auto_colorrange(log_psd)
        hm = surface!(ax, ts_mat, f_mat, log_psd,
                       colormap=:inferno, colorrange=cr, shading=NoShading)
        Colorbar(gl[4, 2], hm, label="log₁₀ B⊥1² [nT²/Hz]", width=10, labelsize=9)
        ax.yscale = log10
        ylims!(ax, flo, fhi)
        ax.yticks = _spec_yticks
        ax.ytickformat = _spec_ytickformat
    end

    # ---- Panel 5: B∥ spectrogram ----
    ax = axes[5]; ax.ylabel = "f [Hz]"
    if length(t_Bpar) > 1 && length(f_Bpar) > 1
        ts_mat = repeat(reshape(t_Bpar, 1, :), length(f_Bpar), 1)
        f_mat  = repeat(f_Bpar, 1, length(t_Bpar))
        log_psd = log10.(max.(psd_Bpar, 1e-15))
        cr = _auto_colorrange(log_psd)
        hm = surface!(ax, ts_mat, f_mat, log_psd,
                       colormap=:inferno, colorrange=cr, shading=NoShading)
        Colorbar(gl[5, 2], hm, label="log₁₀ B∥² [nT²/Hz]", width=10, labelsize=9)
        ax.yscale = log10
        ylims!(ax, flo, fhi)
        ax.yticks = _spec_yticks
        ax.ytickformat = _spec_ytickformat
    end

    linkxaxes!(axes...)
    xlims!(axes[1], t1, t2)
    colgap!(gl, 5)
    rowgap!(gl, 3)

    return axes
end

"""Compute a sensible colorrange from log-scale data, clipping outliers."""
function _auto_colorrange(log_data)
    valid = filter(isfinite, vec(log_data))
    isempty(valid) && return (-10.0, 0.0)
    lo = quantile(valid, 0.02)
    hi = quantile(valid, 0.98)
    return (lo, hi)
end

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

"""
    plot_wave_detail(sc, t1, t2; outfile, title_extra)

Fetch SCM particle-burst and FGM data, produce a standalone 5-panel wave
detail figure. Returns the `Figure`.

    plot_wave_detail(gp::GridPosition, sc, t1, t2; title_extra)

Embed the wave detail panels into an existing grid position.
"""
function plot_wave_detail(sc, t1, t2; outfile=nothing, title_extra="")
    @printf("Fetching wave data for %s %s → %s ...\n", uppercase(sc), t1, t2)
    d = fetch_wave_detail(sc, t1, t2)

    if outfile === nothing
        tag = Dates.format(t1, "yyyymmdd_HHMMSS")
        outfile = "wave_detail_$(sc)_$(tag).png"
    end

    fig = Figure(size=(900, 900), fontsize=11)
    _draw_wave_panels!(fig[1, 1], d, sc, t1, t2; title_extra)

    save(outfile, fig)
    println("Saved → $outfile")
    return fig
end

function plot_wave_detail(gp::GridPosition, sc, t1, t2; title_extra="")
    @printf("Fetching wave data for %s %s → %s ...\n", uppercase(sc), t1, t2)
    d = fetch_wave_detail(sc, t1, t2)
    return _draw_wave_panels!(gp, d, sc, t1, t2; title_extra)
end

# ---------------------------------------------------------------------------
# Entry point: test with Shen 2023 reference event (Figure 4a window)
# ---------------------------------------------------------------------------

if abspath(PROGRAM_FILE) == @__FILE__
    include("overview_plot.jl")

    sc = "thd"
    t1 = DateTime(2021, 7, 10, 1, 26, 0)
    t2 = DateTime(2021, 7, 10, 1, 27, 20)
    outfile = "wave_detail_thd_20210710.png"

    println("Generating wave detail for Shen et al. 2023 Figure 4a window...")
    println("  Spacecraft : THEMIS-D")
    println("  Interval   : $t1 – $t2 UT")

    plot_wave_detail(sc, t1, t2; outfile)
end
