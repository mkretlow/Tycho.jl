# Tycho.jl

Astrometric reduction of CCD images of asteroids and comets against Gaia DR3 (later DR4): fitted
plate solutions from the linear six-constant model up to polynomial distortion and differential
colour refraction terms, with full error propagation and ADES output.

Status: early development. Implemented: Gaia DR3 cone queries with local cache, rigorous epoch
propagation with full covariance and annual parallax, observed places via ERFA.

```julia
using Tycho, Dates
stars = gaia_query(56.75, 24.12, 0.3; maglim=17)            # degrees; Gaia DR3 at epoch 2016.0
pos = propagate(stars, DateTime(2026, 11, 30, 22, 15))     # geocentric positions + covariances
```

Tycho.jl is not affiliated with the Tycho Tracker software by Daniel Parrott.
