# Blind solving (astrometry.net)

[`match_gaia`](@ref) needs only an approximate pointing; for frames without usable header
coordinates (or with a wrong scale), a blind solution from [astrometry.net](https://astrometry.net)
[Lang2010](@citep) provides the start.

## World coordinate systems

[`TanWCS`](@ref) holds a gnomonic WCS [Greisen2002, Calabretta2002](@citep) with optional SIP
distortion [Shupe2005](@citep) (the form astrometry.net writes):
[`wcs_pixel_to_sky`](@ref) (and `wcs_sky_to_pixel`), [`wcs_scale`](@ref). [`read_wcs`](@ref)
builds it from any header (CD matrix, or CDELT with PC or CROTA2; SIP `A/B/AP/BP`), and
[`read_header_file`](@ref) reads the header-only `.wcs` files without FITSIO.

## Solvers

- [`solve_field`](@ref) runs a local `solve-field` (astrometry.net with index files for the field
  size) with optional scale and position hints and returns the WCS, or `nothing`. The image stays
  on the machine.
- [`nova_solve`](@ref) uses the nova.astrometry.net web API (`using JSON` loads it): login with the
  API key of the user's account (`apikey` or `ENV["ASTROMETRY_NET_API_KEY"]`), upload (marked not
  public, no commercial use), polling of the job, download of the WCS. The image is sent to the
  service.

## Matching from a WCS

`match_gaia(dets, stars, wcs)` skips the candidate search: the stars are projected about the
WCS reference point and the linearised WCS is the start of the same mutual-nearest-neighbour
refinement. The plate solution itself is then fitted by [`fit_plate`](@ref) against Gaia as
usual; the WCS serves only for the identification.

```julia
w = solve_field("frame.fits"; scale=0.48)              # or: using JSON; nova_solve("frame.fits"; scale=0.48)
ra0, dec0 = wcs_pixel_to_sky(w, nx / 2, ny / 2)
stars = gaia_query(ra0, dec0, field_radius(nx, ny, wcs_scale(w)); maglim=18.5)
m = match_gaia(fits, propagate(stars, info.time), w)
```

Tests use a mock `solve-field` program and a fake HTTP layer for the web API; neither solver has
been run against real astrometry.net here yet.
