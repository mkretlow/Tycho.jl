# Tycho.jl

Astrometric reduction of CCD images of asteroids and comets against Gaia DR3 (later DR4): fitted
plate solutions from the linear six-constant model up to polynomial distortion and differential
colour refraction terms, with full error propagation and ADES output.

Status: early development. Implemented: Gaia DR3 cone queries with local cache, rigorous epoch
propagation with full covariance and annual parallax, observed places via ERFA; background maps,
source detection, PSF fitting (Gaussian, elliptical, Moffat) and trailed-source fitting with
position uncertainties.

```julia
using Tycho, Dates
stars = gaia_query(56.75, 24.12, 0.3; maglim=17)            # degrees; Gaia DR3 at epoch 2016.0
pos = propagate(stars, DateTime(2026, 11, 30, 22, 15))     # geocentric positions + covariances

bkg = background(img)                                      # img[x, y], FITS pixel convention
dets = detect(img; bkg, fwhm=3.0, nsigma=5)
fits = measure(img, dets; bkg, gain=1.5, fwhm=3.0)         # PSFFit: x, y, covariance, flux, …
trail = fit_trail(img, 512.3, 488.9; length=14.0, angle=32.0, gain=1.5)
```

Tycho.jl is not affiliated with the Tycho Tracker software by Daniel Parrott.
