# Project Notes

## Strategy

### Step 1 — Find candidate conjugacy windows (`find_conjunctions.jl`)

Criterion: ELFIN and a magnetospheric spacecraft (MMS1–4, THEMIS-A/D/E) are both in the **nightside MLT sector [21, 3]h** (within 1.5 h) at the same time (within 30 min).

### Step 2 — Screen candidates with THEMIS overview plots (`overview_plot.jl`)

For each candidate window, generate a Figure 1-style plot (mirroring Shen 2023
Figure 1b) to visually identify:

- **DFBs**: sharp Bz increase, θ_DF jump > 30°
- **BBFs**: earthward ion flow Vx > 200 km/s
- **KAW signature**: broadband E-field power in 1–60 Hz (FBK) correlated
  with fast flows; E/B ratio consistent with KAW dispersion relation

## Key Technical Concepts:

- **CDAWeb.jl API**: `get_data("DATASET/VAR", t1, t2)` returns a lazy CDAWeb variable; 2D vars have `dim[1]` (components), `dim[2]` (time); 1D vars have `dim[1]` (time)
- **Speasy.jl API**: `Speasy.get_data("ssc/<id>/gsm", t1, t2)` returns `SpeasyVariable` with `.data` (n×3 matrix in km), `.dims[1]` (time axis, convertible via `DateTime.(v.dims[1])`)
- **TsyganenkoModels.jl**: `T01(; pdyn, dst, byimf, bzimf, g1=0.0, g2=0.0)` creates the Tsyganenko 2001 model; `TsyIGRF(T01(...))` combines with IGRF; `model(GSM(x,y,z), t)` evaluates field
- **GeoCotrans.trace**: `GeoCotrans.trace(pos, t, Tsit5(); model, dir=±1, r0=1.02, rlim=30.0)` returns an `ODESolution`; `dir=1` traces parallel to B, `dir=-1` anti-parallel
- **ODE solution plotting in Makie**: `lines!(ax, sol; idxs=(i,j))` plots state variable `i` vs `j` using the dense interpolant (higher resolution than saved steps)
- **Makie `vlines!` + `DateTimeConversion` bug**: `vlines!` cannot convert DateTime to Float64 internally; workaround: `tlines!(ax, t; kw...) = vlines!(ax, Dates.value.(DateTime.(t)); kw...)` — passes the raw millisecond integer that Makie stores internally
- **ELFINData.jl**: `epd_spectral(trange; probe)` returns a `DimStack` (keys: omni/para/anti/perp/prec); each layer is `(Energy × Ti)`. `ELFINData.flux_ratio(spectra)` computes Jprec/Jperp. Daily CDFs are loaded for any trange — trim with `BitVector(t1 .≤ ts .≤ t2)` on a plain `Vector{DateTime}`. Use `lookup(da, Ti)` + `Array(...)` to materialise the time axis as a plain `Vector` (avoids DiskArray logical-index error). Position + time come from `ELA_L1_STATE(trange)["ela_pos_gei"]` / `["ela_state_time"]`

## Data Sources

ELFIN mission: Sep 2018 – Sep 2022 (ELFIN-A re-entered 17 Sep 2022); Science operations: Jan 2019 onwards.

### SSCWeb (spacecraft positions, via Speasy `ssc/`)

| Spacecraft | SSCWeb ID       |
| ---------- | --------------- |
| ELFIN-A    | `elfina`        |
| ELFIN-B    | `elfinb`        |
| MMS 1–4    | `mms1` … `mms4` |
| THEMIS-A   | `themisa`       |
| THEMIS-D   | `themisd`       |
| THEMIS-E   | `themise`       |

Coordinate system: SM (`ssc/<id>/sm`) — Z along dipole axis, so MLT = 12 + atan(y, x)·(12/π).

### CDAWeb (in-situ data)

**FBK frequency channels** (thd_fb_edc12, DC-coupled): ~2689, 572, 144, 36, 9 Hz (+ 1 lower)
— covers the 1–60 Hz KAW range used in the paper.

**FBK AC-coupled** (`thd_fb_eac12`) and **FFF** data are not consistently
available through Speasy CDAWeb for this dataset.

For GSM coordinates (needed for Bx/Bz plot), use `thd_fgl_gsm` (low-res)
or rotate `thd_fgs_gse` using `TsyganenkoModels.dipole_tilt` + GeoCotrans.

### Figure 1 panels (Shen 2023)

| Panel          | Data      | Derived quantity                |
| -------------- | --------- | ------------------------------- | --- | ----------------------- |
| SML index      | OMNI AL   | —                               |
| Bx, By, Bz GSM | FGM fgs   | —                               |
| θ_DF           | FGM       | arctan(Bz / √(Bx²+By²))         |
| Bx/Blobe       | FGM       | Blobe = max(                    | Bx  | ) over ±30 min window   |
| Ion Vx         | MOM/ESA   | —                               |
| SST flux       | SST psef  | spectrogram (keV vs t)          |
| FBK spectra    | FBK edc12 | spectrogram (Hz vs t, log mV/m) |
| ∫              | E         |                                 | FBK | √(Σ E²) across channels |

## To run

```bash
# generate overview plot for the known Shen 2023 event
julia --project overview_plot.jl
# → test_overview_thd_20210710.pdf
```

Summary: THEMIS KAW Analysis for Space Physics Data Project

---

TASK 1: Figure 1 Details from Shen et al. 2023

Figure 1 Panels and Datasets

Figure 1 Overview: THEMIS-ELFIN conjugate observations of a substorm injection and energetic
electron precipitation on 10 July 2021, time range 01:00–02:10 UT.

Panel (a): Spacecraft Positions

- THEMIS and ELFIN positions in GSM X-Z and X-Y projections
- Magnetic field line tracing using T01 model (Tsyganenko 2002)

Panel (b): THEMIS-D Equatorial Plasma Sheet Data (top to bottom):

1. SML index (absolute value) - substorm activity indicator
2. Magnetic field Bx (THEMIS A, D, E) - in GSM coordinates
3. Magnetic field Bz - vertical field component
4. Magnetic field elevation angle: θ_DF = arctan(Bz / √(Bx² + By²))
5. Bx/Blobe ratio - indicator of plasma sheet entry (< 0.3 = central plasma sheet)
6. Ion flow velocity Vx - in GSM coordinates (reached >500 km/s during injection)
7. SST electron energy flux - 50–500 keV energetic particles
8. FBK (Filter-Bank) electric field spectra - wave power spectral density
9. Integrated FBK wave electric field - within 1–60 Hz frequency range, calculated as |E| = √(Σ|E_w(f)|²) / (π/8)

Panel (c): ELFIN-B Data (Substorm Growth Phase ~01:06 UT)

- Near-perpendicular electron energy fluxes (spectrograms + line plots)
- Loss cone filling ratios (Jprec/Jperp) spectrogram and line plots at 63, 138, 183 keV
- Isotropy boundary marked with gray dashed lines

Panel (d): ELFIN-A Data (Substorm Expansion Phase ~01:31–01:32 UT)

- Same format as panel (c)
- Two wave-driven precipitation regions identified in rectangular boxes
- Wave signatures identified:
  - 01:26:46–01:27:01 UT: KAWs + Time Domain Structures (TDSs)
  - After 01:40 UT: Lower-Hybrid (LH) waves, Whistler-mode waves, Electron Cyclotron Harmonic
    (ECH) waves

THEMIS Data Products Used (from Section 2)

Spacecraft: THEMIS-A, THEMIS-D, THEMIS-E (at ~11 RE in magnetotail)

Instruments and Variables:

1. SST (Solid State Telescope)

- Electron energy flux: 25–900 keV
- Variable name pattern: tha/thd/the_l2_sst or similar

2. FGM (Fluxgate Magnetometer)

- DC vector magnetic field: Bx, By, Bz in GSM
- Spin resolution: ~3 s (fgs dataset)
- CDF variable names: tha_fgs_gse (or GSM variant)

3. EFI/DFB (Electric Field Instrument / Digital Fields Board)

- Particle burst waveforms: 512 samples/s (DC-coupled)
- Wave burst waveforms: 16,384 samples/s (AC-coupled, ~5 s duration)
- FFF spectra: Electric and magnetic field power spectra up to 4 kHz (~1 s cadence)
- Filter-bank (FBK) electric field spectra for frequency analysis

4. ESA (Electrostatic Analyzer)

- Thermal plasma electron/ion temperatures (≲30 keV)
- Ion flow velocities (Vx)

5. SCM (Search Coil Magnetometer)

- Magnetic field waveforms at AC-coupled high sample rates

KAW Signatures Identified

E/B Ratio Analysis (Figure 5):

- Measured E⊥y/B⊥x spectra compared against KAW dispersion relation
- Plasma parameters: Local Alfvén speed vA ∼1,400 km/s
- Ion flow velocities tested: 50, 150, 400 km/s
- Frequency range: 0.25–60 Hz (1–60 Hz primary)
- Threshold filters:
  - E⊥y amplitude > 10 mV/m
  - B⊥x amplitude > 0.1 nT
  - Spectral window: 4 s Hanning windows with 2 s overlap

Broadband Waves:

- Mean absolute electric field amplitude: >10 mV/m (1–60 Hz)
- Time Domain Structures (TDSs) with transient parallel field spikes
- Perpendicular electric fields reaching >200 mV/m with small-scale fluctuations

Wave Characteristics:

- KAWs are quasi-electrostatic waves with perpendicular wavelengths comparable to ion gyroradius
- Appear as broadband in spacecraft frame due to Doppler shift from ion flows
- Well correlated with dipolarizing flux bundles (DFBs) and bursty bulk flows (BBFs)

Key Derived Quantities for KAW Analysis

1. E/B ratio: E⊥y / B⊥x (in field-aligned coordinates)

- Requires rotation to field-aligned frame using background B-field
- Compare against KAW dispersion relation: ω/k = vA √(1 + (k*∥/k*⊥)²)

2. Wave power spectra: Power spectral density of E⊥ components (1–60 Hz primary, up to 4 kHz for
   full spectrum)
3. Spectral indices: Power-law fitting of E⊥ spectra to identify wave mode characteristics

## Roadmap: Phases

1. [ ] **ELFIN + THEMIS Panels** - Complete single-event visualization for THEMIS-conjunct events with ELFIN particle panels and DFB/BBF flags
2. [ ] **MMS + Position Panels** - Add MMS overview panels and spacecraft position/conjugacy panel to cover MMS-conjunct events
3. [ ] **Batch Pipeline** - Scale to all conjunction candidates with automated figure generation per event

## Phase 1: ELFIN + THEMIS Panels

### ELFIN Passes Per Event

- **D-03:** Include up to 2 ELFIN spacecraft per figure (one column per spacecraft that has a pass in the conjunction window). If only one spacecraft has data, one column. Follow the paper's convention (ELB growth phase / ELA expansion phase when both are present).
- **D-04:** ELFIN panels use **ELFIN native time** (zoomed to the actual pass window, not the THEMIS time range). This makes the ~3-minute passes legible.
- **D-05:** Multiple ELFIN passes may be associated with one THEMIS event window (before and after the injection, both growth and expansion phase passes). **Plot all passes**:
  - Closest-in-time pass → **main combined figure** (THEMIS + that ELFIN pass)
  - Other passes → **auxiliary combined figures** (same layout: THEMIS + that ELFIN pass), separate output files
  - Filename convention distinguishes main from auxiliary (e.g., `_main` vs `_aux_HHMMSS` suffix)

### ELFIN Panel Content

- **D-06:** Three sub-panels per ELFIN column (matching Shen 2023 Fig 1c/d):
  1. Near-perpendicular electron energy flux spectrogram (energy vs time, ~50–300 keV)
  2. Precipitating-to-perpendicular flux ratio spectrogram (Jprec/Jperp vs energy vs time)
  3. Jprec/Jperp line plots at 63 keV, 138 keV, and 183 keV (three colored lines)
- **D-07:** Atmospheric backscattered flux is excluded when computing Jprec (consistent with Shen 2023; see Mourenas et al. 2021 / Shen et al. 2022b cited in the paper).

### DFB/BBF Flags

- **D-08:** Implement as vertical dashed lines on the THEMIS panels at timestamps where: θ_DF crosses 30°, Vx crosses 200 km/s, or |Bx|/B_lobe drops below 0.3. Use a consistent color (e.g., magenta for DFB, green for BBF) with a small legend or annotation.

### Isotropy Boundary Detection

- **D-09:** Start with a **threshold method**: mark the IB at the equatorward-most latitude where Jprec/Jperp (at the most sensitive energy channel) first falls below a threshold (e.g., 0.5) going from high to low latitude. This is an initial implementation to inspect and iterate on. if the threshold crossing is not found (e.g., all Jprec/Jperp > threshold), skip the IB marker rather than crashing.
- **D-10:** The IB is marked as a gray dashed vertical line on the ELFIN panels, matching Shen 2023 Fig 1c/d.

</decisions>

- For the 10 Jul 2021 reference event: ELFIN-B pass ~01:06–01:10 UT (growth phase), ELFIN-A pass ~01:31–01:35 UT (expansion phase)
- The "main" pass is the one during the substorm expansion phase (closest to the DFB/BBF injection) — this is the scientifically interesting one

## Phase 2: MMS + Position Panels

**Goal**: A complete single-event overview figure for MMS-conjunct events, and any event figure includes a spacecraft position panel confirming magnetic conjugacy

1. MMS overview panels (FEEPS electron flux, FPI ion flow, FIELDS FFF spectrogram)
2. A position panel shows ELFIN footprint(s) and the equatorial spacecraft mapped to GSM X-Z and X-Y projections for the event window
3. The 29 Sep 2020 reference event (ELFIN + MMS-1) produces a complete overview figure including the position panel
