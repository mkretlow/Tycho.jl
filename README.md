# Tycho.jl

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://mkretlow.github.io/Tycho.jl/dev/)

Astrometric reduction of CCD images of asteroids and comets against Gaia DR3 or DR4: fitted
plate solutions from the linear six-constant model up to polynomial distortion and differential
colour refraction terms, with full error propagation and ADES output.

Status: early development; milestones M1–M6 implemented. Implemented: Gaia DR3 cone queries with local
cache (DR4 through TAP), rigorous epoch propagation with full covariance and annual parallax, observed places via
ERFA; background maps, detection (hot pixels rejected), PSF fitting (Gaussian, elliptical, Moffat)
and trailed-source fitting with position uncertainties; FITS input (FITSIO extension) and header
metadata; matching to Gaia (triangles, unknown scale/rotation/flip); plate reduction by
generalised least squares with Gaia + PSF covariances, an REML error floor, polynomial models of
degree 1–5 with radial-distortion, magnitude, colour and differential colour refraction terms (free
per frame or from a calibrated law, `DCRCalibration`), outlier rejection and BIC model selection;
target positions with ADES uncertainties (including timing and target-colour terms); ADES PSV/XML
and MPC 80-column output through an ADES.jl extension; TAN-SIP WCS and blind solving with
astrometry.net (local `solve-field` or the nova API).

Manual: <https://mkretlow.github.io/Tycho.jl/dev/> (local build: `julia --project=docs docs/make.jl`, output in `docs/build/`). Examples in
`examples/` (`julia --project=examples examples/synthetic_frame.jl`).

```julia
using Tycho, Dates
stars = gaia_query(56.75, 24.12, 0.3; maglim=17)            # degrees; Gaia DR3 at epoch 2016.0
pos = propagate(stars, DateTime(2026, 11, 30, 22, 15))     # geocentric positions + covariances

bkg = background(img)                                      # img[x, y], FITS pixel convention
dets = detect(img; bkg, fwhm=3.0, nsigma=5)
fits = measure(img, dets; bkg, gain=1.5, fwhm=3.0)         # PSFFit: x, y, covariance, flux, …
trail = fit_trail(img, 512.3, 488.9; length=14.0, angle=32.0, gain=1.5)
```

Differential colour refraction, best practice: always fit with a colour or DCR term
(`terms=(:radial, :mag, :color)` or `dcr=DCRCalibration(...)`) and give `solve_target` the target
colour. In a single frame the free colour term absorbs DCR (both are linear in BP−RP along a
direction that is nearly constant across the field), so in rich fields at moderate zenith distance
both give the same positions to a few mas. A calibrated law per telescope and filter
(`dcr_mode=:prior`) is the robust default: sparse fields, large zenith distances, clear filters
and targets with unusual colours need it. A plain six-constant plate leaves the DCR bias in the
target: up to ~0.1″ for a clear filter at z = 60°. See the manual, *Plate reduction → Free colour
term or DCR model?*

Tycho.jl is not affiliated with the Tycho Tracker software by Daniel Parrott.
