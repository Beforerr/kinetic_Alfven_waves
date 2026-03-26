---
name: geoaacgm
description: >
  Reference for GeoAACGM.jl — AACGM magnetic coordinate transforms for low-Earth orbit spacecraft in Julia. Use this skill whenever computing magnetic latitude (MLAT), magnetic longitude (MLON), converting geographic positions to AACGM coordinates, or mapping ionospheric footprints.
---

# GeoAACGM.jl

AACGM transforms for magnetic latitude (MLAT) and longitude (MLON) from spacecraft positions in low-Earth orbit (0–2000 km altitude).

## Typical LEO workflow

Combine with GeoCotrans for a GEI → MLAT + MLT pipeline:

```julia
using GeoCotrans, GeoAACGM, Dates

t     = DateTime(2021, 7, 10, 1, 10)
x_gei = [4000.0, -3000.0, 5000.0]   # GEI [km], from spacecraft state

x_geo         = gei2geo(x_gei, t)
mlt           = get_mlt(x_geo, t)
mlat, mlon, r = geo2aacgm(x_geo, t)
```

## Entry points

### From GEO Cartesian (recommended)

```julia
mlat, mlon, r = geo2aacgm(x_geo, time)       # vector
mlat, mlon, r = geo2aacgm(x, y, z, time)     # scalars
```

Input: GEO Cartesian [km] (e.g. output of `gei2geo`). Output: MLAT [°], MLON [°], `r` [RE].

### From geocentric spherical

```julia
mlat, mlon, r = geoc2aacgm(lat, lon, height, time)
```

Inputs: `lat` [°], `lon` [°], `height` [km above surface].

### From geodetic (WGS84)

```julia
mlat, mlon, r = geod2aacgm(lat, lon, height, time)
```

### Inverse: AACGM → geocentric

```julia
lat, lon, height = aacgm2geoc(mlat, mlon, r, time)
```

### Batch from GEI DimArray

```julia
result = gei2aacgm(x)   # x: SpaceDataModel DimArray with time dimension
```

## Constraints

- **Forbidden zone**: Near the magnetic equator, field lines do not thread both hemispheres; returns `(NaN, NaN, NaN)`. Guard with `isnan(mlat)`.
