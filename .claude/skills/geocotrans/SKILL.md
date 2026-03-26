---
name: geocotrans
description: >
  Reference for GeoCotrans.jl — coordinate system transforms for space physics in Julia.
  Use this skill whenever working with spacecraft positions, rotating vectors between coordinate
  systems (GEI, GEO, GSM, GSE, SM, MAG), computing MLT from position data, converting between
  Cartesian and spherical coordinates, or computing IGRF magnetic field. Trigger on any mention
  of gei2geo, get_mlt, car2sphd, GeoCotrans, or coordinate frame transforms in Julia.
---

# GeoCotrans.jl

Julia package for geophysical coordinate transformations used in space physics.

## Coordinate systems

| Symbol | Full name |
| ------ | --------- |
| `GEI`  | Geocentric Equatorial Inertial |
| `GEO`  | Geographic / Earth-fixed |
| `GSM`  | Geocentric Solar Magnetospheric |
| `GSE`  | Geocentric Solar Ecliptic |
| `SM`   | Solar Magnetic |
| `MAG`  | Geomagnetic (dipole-aligned) |
| `GDZ`  | Geodetic |

## Transform functions

All follow `src2dst(vector, time)`. Accept a plain 3-vector or a (3×N matrix + times vector).

```julia
using GeoCotrans, Dates

t     = DateTime(2021, 7, 10, 1, 10)
x_gei = [4000.0, -3000.0, 5000.0]   # [km]

x_geo = gei2geo(x_gei, t)
x_gsm = gei2gsm(x_gei, t)
x_sm  = gei2sm(x_gei, t)
x_mag = gei2mag(x_gei, t)
```

Available pairs (all reversible): `gei↔geo`, `gei↔gsm`, `gei↔sm`, `gei↔mag`, `geo↔gsm`,
`geo↔sm`, `geo↔mag`, `gsm↔gse`, `gsm↔sm`, `sm↔mag`.

### Batch transform

```julia
# pos_gei: (3, N) matrix; times: length-N Vector{DateTime}
pos_geo = gei2geo(pos_gei, times; dims=2)
```

## MLT

```julia
x_geo = gei2geo(x_gei, t)
mlt   = get_mlt(x_geo, t)   # Float64, hours [0, 24)
```

Internally converts to MAG and measures the angle between the spacecraft and subsolar point.
Input must be in GEO frame (not GEI).

## Spherical ↔ Cartesian

```julia
# car2sphd → (r [km], colatitude [°], east longitude [°])
r, θ_colat, φ_lon = car2sphd(x_geo...)
lat = 90.0 - θ_colat           # geocentric latitude [°]

x = sphd2car(r, θ_colat, φ_lon)   # inverse
```

`car2sph` / `sph2car` are the radian equivalents. Note the second return value is
**colatitude** (0° = north pole), not latitude.

## IGRF magnetic field

```julia
B_geo = igrf_B(x_geo, t)   # SVector{3}, field [nT] in GEO
