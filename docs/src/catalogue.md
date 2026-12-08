# Gaia catalogue and epochs

## Cone queries

[`gaia_query`](@ref) returns the Gaia DR3 sources of a cone as [`GaiaStar`](@ref) records (all
five astrometric parameters, their errors and ten correlations, radial velocity, G, BP−RP, RUWE),
sorted by G. Services: ARI Heidelberg TAP (default first), the ESA Gaia archive, and VizieR
mirrors; `service=:auto` tries them in turn. Results are cached as TSV files under
[`cachedir`](@ref) (`ENV["TYCHO_CACHE"]` or `~/.cache/Tycho.jl`), keyed by release, cone and
magnitude limit. A query that would exceed `maxrows` raises an error instead of truncating the
field silently.

```julia
stars = gaia_query(23.22, 29.82, 0.4; maglim=18.5)
write_catalog("field.tsv", stars); stars = read_catalog("field.tsv")
```

## Epoch propagation

[`propagate`](@ref) moves each star from the Gaia reference epoch (2016.0) to the observation
time by rigorous uniform space motion (Gaia DR3 documentation, Butkevich & Lindegren 2014),
including the radial proper motion where a radial velocity exists, and applies the annual
parallax for the observer (`:geocenter` by default, `:barycenter`, or a position vector in au).
The 6×6 covariance of the astrometric parameters ([`covariance`](@ref)) is propagated with the
Jacobian of the transformation, so the position uncertainty at the epoch, [`poscov`](@ref),
includes the proper-motion and parallax errors. Two-parameter solutions get an isotropic
proper-motion prior (`pm_prior`, default 10 mas/yr), so their uncertainty grows realistically
with time from 2016.

```julia
pos = propagate(stars, DateTime(2026, 10, 12, 21, 19, 5))   # Vector{StarPosition}
poscov(pos[1])                                             # 2×2 (α*, δ) covariance in mas²
```

Times are UTC `DateTime`s, converted to TT with ERFA's leap-second table; a number is taken as a
Julian epoch in TT.

## Observed places

[`observed_place`](@ref) computes azimuth, zenith distance, hour angle and observed RA/Dec of a
star or direction for a [`Site`](@ref) and [`Atmosphere`](@ref) with ERFA (`atco13`): light
deflection, aberration, diurnal parallax and refraction for the given wavelength.
[`astrometric_place`](@ref) is the inverse. The plate reduction uses them for the zenith geometry
of the differential-colour-refraction term (observed hour angle and declination of the field
centre, from which the zenith direction of every star and of the target follows).
