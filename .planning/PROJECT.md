# KAW Event Search

## What This Is

Identify and catalog events where kinetic Alfvén waves (KAWs) drive energetic electron precipitation from the magnetospheric plasma sheet to the ionosphere, extending the case studies of Shen et al. (2022, 2023) to the full ELFIN mission (Jan 2019 – Sep 2022). The pipeline finds nightside ELFIN + THEMIS/MMS conjunctions, generates multi-panel overview plots, and displays ELFIN particle data alongside equatorial wave observations so that KAW-driven events can be identified visually. The end goal is a publication quantifying the characteristics of KAW-driven precipitation.

## Core Value

A complete, screened catalog of candidate KAW-driven precipitation events across the full ELFIN mission, sufficient to support a statistical analysis for publication.

## Requirements

### Validated

- THEMIS multi-panel overview plot (AL, Bx/By/Bz GSM, θ_DF, ion Vx, SST flux, FBK spectrogram, ∫|E|) — `overview_plot.jl`, replicates Shen 2023 Figure 1b
- ELFIN particle panel: near-perpendicular energy flux spectrogram (50 keV–300 keV) and loss-cone filling ratio Jprec/Jperp at multiple energies (e.g. 63, 138, 183 keV), using ELFINData.jl — replicates Shen 2023 Figure 1c/1d
- Spacecraft position panel: ELFIN footprint + THEMIS/MMS mapped to GSM X-Z and X-Y planes using T01 field-line tracing, confirming magnetic conjugacy

### Active

- [ ] Isotropy boundary identification in ELFIN data (latitudinal boundary where loss cone filling becomes isotropic)
- [ ] MMS overview panels: energetic electron flux (FEEPS), ion flow (FPI), wave E and B waveforms + FFF spectra (FIELDS) — for events where MMS is the equatorial spacecraft
- [ ] Automated DFB/BBF detection flags on equatorial panels: θ_DF jump > 30°, Vx > 200 km/s, |Bx|/B_lobe < 0.3 (plasma sheet entry)
- [ ] Batch plot generation for all candidates from `conjunction_candidates.csv`, one combined figure (THEMIS/MMS + ELFIN panels) per event window

### Out of Scope

- E/B ratio vs KAW dispersion relation analysis — deferred; event identification does not require quantitative KAW confirmation for each event

## Context

**Reference events:**

- Shen et al. 2022 (JGR): 29 Sep 2020, ELFIN + MMS-1 at ~9 RE; KAWs confirmed via DC-coupled waveform analysis (MMS FIELDS), loss cone filling at 63–183 keV
- Shen et al. 2023 (JGR): 10 Jul 2021, 01:00–02:10 UT, ELFIN-A/B + THEMIS-A/D/E at ~11 RE; KAW D_αα ~10× larger than whistlers at 50–300 keV

**Previous KAW event identification criteria:**

- Equatorial: DFB (sharp Bz increase, θ_DF jump > 30°), BBF (Vx > 200 km/s), broadband wave power in 1–60 Hz (FBK for THEMIS, FFF for MMS)
- Ionospheric (ELFIN): anisotropic precipitation with _higher_ loss cone filling at _lower_ energies — the opposite of FLC scattering and the key diagnostic for wave-driven precipitation

**Data stack:**

- ELFIN EPDE: ELFINData.jl; 50 keV–6 MeV electrons, pitch-angle distributions in 16 sectors every ~3 s;
- THEMIS: CDAWeb via CDAWeb.jl — FGM (`fgs_gsm`), MOM (`peim_velocity_gse`), SST (`psef_en_eflux`), FBK (`fb_edc12`, 6 DC-coupled channels covering 1–60 Hz)
- MMS: CDAWeb — FEEPS (energetic electrons 25–650 keV), FPI (ion/electron moments), FIELDS (particle-burst 512 sps DC-coupled, wave-burst 16384 sps AC-coupled, FFF spectra ~1 s cadence)
- Spacecraft positions: Speasy SSCWeb (`ssc/<id>/x`); magnetic mapping via T01 + IGRF (TsyganenkoModels.jl + GeoCotrans.jl)

**ELFIN mission window:** Jan 2019 – Sep 2022 (ELFIN-A re-entry 17 Sep 2022)

## Key Decisions

| Decision                                            | Rationale                                                                                       | Outcome   |
| --------------------------------------------------- | ----------------------------------------------------------------------------------------------- | --------- |
| Focus on event identification only (no E/B or D_αα) | Build the event catalog first; quantitative KAW confirmation and scattering analysis come after | — Pending |
| Include both THEMIS and MMS equatorial spacecraft   | Shen 2022 used MMS; Shen 2023 used THEMIS; mission coverage requires both                       |
