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

`c_ref` is solar BP−RP (0.82) by default (`color_ref`; `:median` uses the references' median).

## Differential colour refraction

Blue light is refracted more than red, so stars of different colour are displaced against each
other towards the zenith by an amount proportional to tan z. With Gaia BP−RP as the colour index
the displacement of a source is R(c) tan z along the zenith direction (Monet et al. 1992; Lin et
al. 2020; Lu et al. 2025). Tycho.jl evaluates the zenith direction per star as
(Z_X, Z_Y) = tan z (sin q, cos q), from the observed hour angle and declination of the field
centre (`time`, `site`, `atmosphere`).

Size: with a clear filter R changes by about 0.1–0.19″ per magnitude of BP−RP (Guo et al. 2023:
−96 to −119 mas/mag; Lu et al. 2025: R = −0.1893 c + 0.0215 c² for an 0.8 m telescope and CCD),
in Cousins I by only 5–9 mas/mag. Asteroids span BP−RP ≈ 0.8–1.4 (Jiang et al. 2026), so
assuming the solar colour can shift a target by several tens of mas at z = 45° with a clear
filter. SDSS found 10–20 mas systematics even through its filters when the colour term was left
out.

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
scale uncertainty σ (default 0.05; temperature and pressure alone change R by about ±4 %):

```julia
cal = DCRCalibration([-0.1893, 0.0215]; sigma=0.05, label="0.8 m, clear, CCD")
sol = fit_plate(match, fits, stars; time, site, dcr=cal)
```

A single frame constrains the colour law only through the colour spread of the references and
tan z. In a simulated frame at z = 50° with ~50 references the scale of the law was determined to
only ±0.11 (±0.02″ per mag), so near the meridian, at small zenith distances or with few
references a calibration is preferable. Calibrations come from sequences of the same field over a
range of hour angles (Lu et al. 2025); a routine for this is planned.

References: Monet et al. 1992, AJ 103, 638; Lin, Peng & Zheng 2020, MNRAS 498, 258; Guo et al.
2023, MNRAS 525, 4999; Lu et al. 2025, MNRAS 542, 1056; Jiang et al. 2026, ApJ 1000, 259; SDSS DR9
astrometry (https://www.sdss3.org/dr9/algorithms/astrometry.php).

## Weights and the error floor

Each reference star contributes a 2×2 covariance: its Gaia position covariance at the epoch,
projected into the tangent plane, plus its PSF position covariance mapped through the plate, plus
an additive *error floor* s² I. The floor absorbs scatter not described by the formal errors
(seeing, unresolved companions, PSF variations) and is estimated by restricted maximum likelihood
(REML), which, unlike plain maximum likelihood, does not underestimate it by ignoring the
degrees of freedom used by the plate constants. `floor=0.02` fixes it instead.

## Outliers and model selection

Outliers are rejected one at a time while the largest Mahalanobis distance exceeds the 2-D
equivalent of `kappa` σ (default 3), at most `maxreject` of the stars. Every combination of
`models` and subsets of `terms` is fitted on the clean set and the model with the lowest BIC
(−2 ln L + k ln N, k including the floor) is chosen; `sol.comparison` lists all candidates.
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

## Validation with simulations

The test suite simulates fields from real Gaia stars with Gaia-error and floor realisations and
magnitude-dependent PSF noise. BIC recovers the simulated model (linear, linear+radial, cubic,
quartic, linear+colour, linear+DCR), a calibrated DCR law with a 15 % different scale is recovered
under the prior, the coefficients agree within their errors, outliers are
rejected, and the target covariance is calibrated: the mean of d² = eᵀC⁻¹e over Monte Carlo
realisations is 1.96–2.05 (expected 2).
