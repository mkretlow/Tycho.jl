# Plate reduction

[`fit_plate`](@ref) models the standard coordinates (ξ, η) of the reference stars as functions
of their pixel positions and fits the model by generalised least squares; [`solve_target`](@ref)
applies it to the target with full covariance.

## Models

The pixel coordinates are normalised, `u = (x − x0)/norm`, `v = (y − y0)/norm` (|u|, |v| ≤ 1),
and ξ and η get separate coefficients:

| `models` entry | degree | plate constants |
|---|---|---|
| `:linear` (six-constant, Turner) | 1 | 6 |
| `:quadratic` | 2 | 12 |
| `:cubic` | 3 | 20 |
| `:quartic` | 4 | 30 |
| `:quintic` | 5 | 42 |

An integer degree 1–5 is accepted as well (`models=1:5`). The default is `(:linear, :quadratic,
:cubic)`. Optional `terms` add physically motivated parameters:

| term | parameters | model |
|---|---|---|
| `:radial` | 1 | k ρ² (ξ′, η′)/R²: third-order radial distortion about `radial_center` (the optical axis); linear and quadratic plates only, cubic and higher contain it |
| `:mag` | 2 | magnitude equation, (G − G_ref) per coordinate |
| `:color` | 2 | colour term, (BP−RP − c_ref) per coordinate |
| `:dcr` | 0–2 | differential colour refraction along the direction to the zenith, see below |

`c_ref` is solar BP−RP (0.82, [Casagrande2018](@cite)) by default (`color_ref`; `:median` uses the references' median).

## Differential colour refraction

Blue light is refracted more than red, so stars of different colour are displaced against each
other towards the zenith by an amount proportional to tan z. With Gaia BP−RP as the colour index
the displacement of a source is R(c) tan z along the zenith direction
[Monet1992, Lin2020, Lu2025](@citep). Tycho.jl evaluates the zenith direction per star as
(Z_X, Z_Y) = tan z (sin q, cos q), from the observed hour angle and declination of the field
centre (`time`, `site`, `atmosphere`).

Size: with a clear filter R changes by about 0.1–0.19″ per magnitude of BP−RP ([Guo2023](@citet):
−96 to −119 mas/mag; [Lu2025](@citet): R = −0.1893 c + 0.0215 c² for an 0.8 m telescope and CCD),
in Cousins I by only 5–9 mas/mag. Asteroids span BP−RP ≈ 0.8–1.4 [Jiang2026](@citep), so
assuming the solar colour can shift a target by several tens of mas at z = 45° with a clear
filter. SDSS found 10–20 mas systematics even through its filters when the colour term was left
out [SDSSDR9Astrometry, Pier2003](@citep).

The colour law can be fitted in each frame or taken from a calibration:

| call | parameters | colour law |
|---|---|---|
| `terms=(:dcr,)` | 1 | d (c − c_ref) Z, selected by BIC |
| `terms=(:dcr,), dcr_degree=2` | 2 | d (c − c_ref) Z + d₂ (c − c_ref)² Z |
| `dcr=cal` (`dcr_mode=:prior`) | 1 | −s R(c) Z with the scale s fitted under the prior N(1, σ), in every candidate |
| `dcr=cal, dcr_mode=:fixed` | 0 | −R(c) Z applied as known offsets |
| `dcr=cal, dcr_mode=:free` | 1 | −s R(c) Z, s without prior, selected by BIC |

A [`DCRCalibration`](@ref) holds the polynomial R(c) of one telescope, camera and filter, an
optional colour cut (R constant for redder sources, as SDSS uses in blue bands) and the relative
scale uncertainty σ (default 0.05; temperature and pressure alone change R by about ±4 %, [Monet1992](@cite)):

```julia
cal = DCRCalibration([-0.1893, 0.0215]; sigma=0.05, label="0.8 m, clear, CCD")
sol = fit_plate(match, fits, stars; time, site, dcr=cal)
```

A single frame constrains the colour law only through the colour spread of the references and
tan z. In a simulated frame at z = 50° with ~50 references the scale of the law was determined to
only ±0.11 (±0.02″ per mag), so near the meridian, at small zenith distances or with few
references a calibration is preferable. Calibrations come from sequences of the same field over a
range of hour angles [Lu2025](@citep); a routine for this is planned. The refraction itself can
be computed from the atmosphere and the passband [Stone1996](@citep); this is not used yet.

### Free colour term or DCR model?

DCR always has to be corrected; the question is whether the free `:color` term is enough. Over a
small field tan z and q are nearly constant, so in one frame the DCR of a star is, to first order,

    Δξ = d Z_X (c − c_ref),   Δη = d Z_Y (c − c_ref),   (Z_X, Z_Y) = tan z (sin q, cos q),

which is exactly the form of the `:color` term, Δξ = c_ξ (c − c_ref), Δη = c_η (c − c_ref), with
c_ξ = d Z_X and c_η = d Z_Y. A single frame cannot separate the two. The colour term absorbs DCR,
and [`solve_target`](@ref) removes the target's DCR when it is called with the target's `color`.

Over a sequence the two can be told apart: DCR follows the zenith direction, instrumental colour
effects (chromatic aberration, colour-dependent PSF) do not. Fit the per-frame colour coefficients
as (c_ξ, c_η) = a + d (Z_X, Z_Y): `a` is the instrumental part, d the DCR. On all real sequences
so far (see [Validation on real data](validation.md#Differential-colour-refraction)) d agreed with
the forced `:dcr` fit and a was small (≤ 0.02″/mag, mostly ≤ 0.006): the colour term that BIC keeps
is mainly refraction.

A free colour term (or free `:dcr`) is sufficient when all of these hold:

- many references with a wide colour range in each frame (otherwise the term is noisy, or BIC drops
  it and DCR stays uncorrected);
- moderate zenith distance (tan z ≲ 1; at large z the DCR varies across the field and becomes
  non-linear in colour);
- a moderately broad or filtered passband (a clear filter needs a c² term);
- a target colour within the colour range of the references (no extrapolation);
- the plate model has a colour or DCR term at all. A plain six-constant plate leaves the full bias
  d tan z (c_target − mean reference colour) in the target, e.g. 0.18 × 1.73 × 0.4 ≈ 0.12″ for a
  solar-coloured asteroid observed through a clear filter at z = 60°. It is systematic and changes
  with hour angle.

Recommended practice:

- always include `:color` or `:dcr` in `terms` (or pass `dcr=cal`) and call `solve_target` with the
  target colour and `sigma_color`;
- calibrate a [`DCRCalibration`](@ref) once per telescope, camera and filter, from sequences over
  a range of zenith directions, and use it with `dcr_mode=:prior` as the default. It costs no free
  parameter per frame, is constrained to the zenith direction, allows non-linear colour laws and is
  the robust choice for sparse fields, low altitudes and unusual target colours;
- in rich, high-altitude fields the free colour term and the calibrated law give the same target
  positions to a few mas. Use this as a check, together with the a + d Z test for instrumental
  colour terms.

## Weights and the error floor

Each reference star contributes a 2×2 covariance: its Gaia position covariance at the epoch,
projected into the tangent plane, plus its PSF position covariance mapped through the plate, plus
an additive *error floor* s² I. The floor absorbs scatter not described by the formal errors
(seeing, unresolved companions, PSF variations) and is estimated by restricted maximum likelihood
(REML, [Patterson1971](@cite)), which, unlike plain maximum likelihood, does not underestimate it by ignoring the
degrees of freedom used by the plate constants. `floor=0.02` fixes it instead.

## Outliers and model selection

Outliers are rejected one at a time while the largest Mahalanobis distance exceeds the 2-D
equivalent of `kappa` σ (default 3), at most `maxreject` of the stars. Every combination of
`models` and subsets of `terms` is fitted on the clean set and the model with the lowest BIC
[Schwarz1978](@citep) (−2 ln L + k ln N, k including the floor) is chosen; `sol.comparison` lists all candidates.
Candidates with fewer than `minratio` (3) equations per parameter are skipped. BIC is
conservative: with ~80 reference stars a 0.8″ quartic distortion was not selected, with ~75 stars
and 1.5″ it was; real frames with 300 references detect much smaller terms.

## Target position

[`solve_target`](@ref) evaluates the plate at the target's pixel position and returns RA/Dec with
the covariance from the plate constants, the target's pixel covariance and the floor, converted to
(α*, δ), as the ADES quantities `rmsRA`, `rmsDec`, `rmsCorr`. Colour terms use the target's colour
(`color`, default solar BP−RP = 0.82) and the DCR direction at the target's position; `sigma_color`
adds the colour uncertainty, σ_c² (∂ξη/∂c)(∂ξη/∂c)ᵀ, to the covariance. The magnitude term uses
the target's G magnitude (from its flux and the plate's zero point).

For a moving object `rate` (″/s in α*, δ) and `sigma_time` add the along-track variance
σ_t² v vᵀ, the uncertainty of the epoch the position refers to: clock and shutter timing, and the
difference between the light-weighted mean time and the mid-exposure time when transparency or
seeing change during the exposure. On real data this was the dominant error along the motion; see
[Validation on real data](@ref).

## Pixel ↔ sky and frame-to-frame maps

`pixel_to_sky`, `sky_to_pixel`, [`pixel_to_tangent`](@ref) and `tangent_to_pixel` also accept a [`PlateSolution`](@ref): the fitted plate is evaluated
for a source of given `mag` and `color` (defaults: no magnitude term, solar colour), and the
inverse is found by Newton iterations. They give the same position as [`solve_target`](@ref),
without the covariance.

[`pixel_map`](@ref) fits a polynomial map from the pixels of one frame to the pixels of another
through the sky (pixel → sky with the first plate, sky → pixel with the second), for
registering a frame series onto a reference frame; it accepts fitted plates, affine matches and
TAN-SIP WCS in any combination and reports its accuracy against the exact map:

```julia
pm = pixel_map(plate_ref, plate_k, (nx, ny))   # reference pixel → pixel of frame k
x′, y′ = pm(512.0, 300.0)                     # where to sample frame k
pm.maxerr                                      # pixels; raise `degree` if needed
```

## Validation with simulations

The test suite simulates fields from real Gaia stars with Gaia-error and floor realisations and
magnitude-dependent PSF noise. BIC recovers the simulated model (linear, linear+radial, cubic,
quartic, linear+colour, linear+DCR), a calibrated DCR law with a 15 % different scale is recovered
under the prior, the coefficients agree within their errors, outliers are
rejected, and the target covariance is calibrated: the mean of d² = eᵀC⁻¹e over Monte Carlo
realisations is 1.96–2.05 (expected 2).
