# Matching to Gaia

## FITS input and header metadata

`using FITSIO` loads the package extension behind [`readfits`](@ref), which returns the first 2-D
image HDU (also tile-compressed files) and its header. The header helpers accept any Dict-like
header and return `nothing` for missing keywords instead of guessing:

| Function | Keywords (in order of preference) |
|---|---|
| [`frame_pointing`](@ref) | WCS `CRVAL1/2`; `RA`/`DEC` (numbers: degrees); `OBJCTRA`/`OBJCTDEC` (sexagesimal) |
| [`frame_scale`](@ref) | `CD` matrix or `CDELT`; else 206.265 × `XPIXSZ` [µm] / `FOCALLEN` [mm] (`XPIXSZ` including binning) |
| [`frame_time`](@ref) | `DATE-AVG`, `MJD-AVG`, else `DATE-OBS` (+`TIME-OBS`) or `MJD-OBS` + `EXPTIME`/2; optional correction ([Timing](timing.md)) |
| [`frame_site`](@ref) | `SITELONG/SITELAT/SITEELEV`, `OBSGEO-L/B/H`, `LONG-OBS/LAT-OBS/ALT-OBS` |
| [`frame_gain`](@ref) | `EGAIN` (N.I.N.A. writes the gain *setting* into `GAIN`) |
| [`frame_saturation`](@ref) | `SATURATE`, `DATAMAX` |

[`frame_info`](@ref) collects all of them.

## Tangent plane

[`tangent`](@ref) and [`untangent`](@ref) convert between RA/Dec and standard coordinates
(gnomonic projection, arcsec, ξ towards east, η towards north). For a [`StarPosition`](@ref) the
covariance is projected into the tangent plane with the Jacobian of the projection.

## Matching

[`match_gaia`](@ref) needs an approximate tangent point (the header pointing); the scale is
optional.

1. **Candidates.** Triangles of the brightest sources and the brightest stars are compared by their
   shape invariants (side ratios); each matching pair of triangles gives a similarity transform
   (with or without a flip), which is scored by the number of bright sources landing on a star.
   This works for unknown rotation, flip and scale. With a known scale, a brute-force search over
   rotation and flip with a 2-D histogram of translations is the fallback (`method=:vote`).
2. **Refinement.** Mutual nearest neighbours of *all* sources and stars, an affine fit, and a match
   radius shrinking to 3 × rms, iterated to convergence.

The result is a [`PlateMatch`](@ref) with the pairs and an affine plate
(`pixel_to_sky`, `sky_to_pixel`, see [`pixel_to_tangent`](@ref)); [`select_reference`](@ref) then picks isolated,
unflagged stars with 5- or 6-parameter Gaia solutions and RUWE < 1.4 as astrometric references.

On five GR40RC fields (0.48″/px, pointing errors 1–4′) matching took 0.01 s and found 157–437
pairs, with and without the header scale.
