# Requirements: KAW Event Search

**Core Value:** A complete, screened catalog of candidate KAW-driven precipitation events across the full ELFIN mission, sufficient to support a statistical analysis for publication.

## v1 Requirements

### ELFIN Data

- [x] **ELFIN-01**: Pipeline can load ELFIN EPDE electron energy flux and pitch-angle distributions for a given spacecraft (A or B) and time interval using ELFINData.jl
- [x] **ELFIN-02**: Pipeline computes loss-cone filling ratio Jprec/Jperp at multiple energy channels (e.g. 63, 138, 183 keV)
- [ ] **ELFIN-03**: Pipeline identifies and marks the isotropy boundary (IB) — the latitude where precipitation transitions from anisotropic to isotropic — in the ELFIN panels

### THEMIS Wave & Particle

- [x] **THEM-01**: THEMIS overview plot includes all 7 panels: AL index, Bx/By/Bz GSM, θ_DF, ion Vx, SST electron flux, FBK spectrogram, ∫|E| (already implemented in `overview_plot.jl`)
- [x] **THEM-02**: DFB/BBF flags are comp

uted and marked on THEMIS panels: θ_DF jump > 30°, Vx > 200 km/s, |Bx|/B_lobe < 0.3 (plasma sheet entry)

### MMS Wave & Particle

- [ ] **MMS-01**: Pipeline can generate an MMS overview plot for a given event window with FEEPS energetic electron flux (25–650 keV), FPI ion flow velocity, and FIELDS FFF electric field spectrogram
- [ ] **MMS-02**: MMS overview includes the same DFB/BBF flags as THEMIS panels

### Spacecraft Position

- [ ] **POS-01**: Combined position panel shows ELFIN footprint(s) and equatorial spacecraft (THEMIS or MMS) mapped to GSM X-Z and X-Y projections using T01 field-line tracing, confirming magnetic conjugacy

### Batch Pipeline

- [ ] **BATCH-01**: Batch function reads `conjunction_candidates.csv` and generates one combined overview figure per event window (position panel + equatorial panels + ELFIN panels), saved to an output directory
- [ ] **BATCH-02**: Batch output figures include event metadata in the filename (date, ELFIN spacecraft, equatorial spacecraft)

## v2 Requirements

### KAW Confirmation

- **KAW-01**: E/B ratio (E⊥y/B⊥x) spectrum computed and compared to KAW dispersion relation (Equation 1 from Shen 2023) for candidate events
- **KAW-02**: Power-law fit to KAW E⊥ spectrum to extract amplitude E₀ and spectral index ν

### Quantitative Analysis

- **DIFF-01**: KAW-driven bounce-averaged pitch-angle diffusion coefficients D_αα computed from wave spectra and plasma parameters
- **DIFF-02**: Whistler-mode diffusion coefficients computed for comparison with KAW D_αα

## Out of Scope

| Feature | Reason |
|---------|--------|
| E/B ratio analysis per event | Deferred to v2; event identification does not require per-event KAW confirmation |
| Diffusion coefficient calculation | Post-identification analysis; requires confirmed event sample first |
| Test particle simulations | Publication-stage analysis; beyond catalog scope |
| DMSP auroral imagery integration | Mission-specific; too complex for automated batch pipeline |
| SuperMAG ground magnetometer panels | Not needed for event identification; Shen 2023 used it only for context |
