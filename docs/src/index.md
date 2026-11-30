# Tycho.jl

High-accuracy astrometry of asteroids and comets from CCD/CMOS frames against Gaia DR3: the
plate solution is *fitted* to Gaia stars propagated to the epoch of the frame, with full error
propagation from the catalogue and the image measurements to the target position, instead of
relying on a generic WCS.

Named after Tycho Brahe. Not affiliated with the Tycho Tracker software.

## Pipeline

| Step | Functions | Page |
|---|---|---|
| Gaia DR3 query, epoch propagation with covariance, observed places | [`gaia_query`](@ref), [`propagate`](@ref), [`observed_place`](@ref) | [Gaia catalogue and epochs](@ref) |
| Background, detection, PSF and trail fits with position covariances | [`background`](@ref), [`detect`](@ref), [`fit_psf`](@ref), [`fit_trail`](@ref) | [Measuring positions](@ref) |
| FITS input and header metadata, tangent plane, matching | [`readfits`](@ref), [`frame_info`](@ref), [`tangent`](@ref), [`match_gaia`](@ref) | [Matching to Gaia](@ref) |
| Plate models, error floor, model selection, target position | [`fit_plate`](@ref), [`solve_target`](@ref) | [Plate reduction](@ref) |

ADES output (milestone M5) is not yet part of the package; the examples write ADES PSV and MPC
80-column records with [ADES.jl](https://github.com/mkretlow/ADES.jl).

## Quick start

```julia
using Tycho, FITSIO                                   # FITSIO loads the FITS extension

img, header = readfits("frame.fits")                  # img[x, y]
info = frame_info(header)                             # pointing, scale, mid-exposure time, site, …
nx, ny = size(img)

bkg = background(img; box=128)
dets = detect(img; bkg, fwhm=6.0, nsigma=8.0)
fits = filter(f -> f.status == :ok, [fit_psf(img, d.x, d.y; fwhm=6.0, bkg) for d in dets])

ra0, dec0 = info.pointing
stars = gaia_query(ra0, dec0, field_radius(nx, ny, info.scale); maglim=18.5)
pos = propagate(stars, info.time)                      # geocentric, at the epoch, with covariances

m = match_gaia(fits, pos, ra0, dec0; scale=info.scale)
sol = fit_plate(m, fits, pos; terms=(:radial, :mag, :color), radial_center=((nx + 1) / 2, (ny + 1) / 2))

target = fit_psf(img, 1234.5, 876.5; fwhm=6.0, bkg)   # the moving object
r = solve_target(sol, target)                          # r.ra, r.dec, r.rmsRA, r.rmsDec, r.rmsCorr
```

## Status

Milestones M1–M4 of the plan are implemented (catalogue, measurement, matching, plate
reduction); M5 (ADES output in the package) and M6 (astrometry.net extension) are open. On real
frames of a 0.4 m telescope the O−C against JPL Horizons is 0.02″ (across the motion) to 0.05″
(along the motion) for a G = 14 asteroid; see [Validation on real data](@ref).
