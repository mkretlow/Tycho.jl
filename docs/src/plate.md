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
| `:radial` | 1 | k ρ² (ξ′, η′)/R²: third-order radial distortion about `radial_center` (the optical axis) |
| `:mag` | 2 | magnitude equation, (G − G_ref) per coordinate |
| `:color` | 2 | colour term, (BP−RP − c_ref) per coordinate |
| `:dcr` | 1 | differential colour refraction along the direction to the zenith, (BP−RP − c_ref) tan z |

In a single frame `:dcr` and `:color` are degenerate (constant zenith distance and parallactic
angle); `:dcr` is the one-parameter, physically constrained version.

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
(default solar BP−RP = 0.82), the magnitude term its G magnitude (from its flux and the plate's
zero point).

For a moving object `rate` (″/s in α*, δ) and `sigma_time` add the along-track variance
σ_t² v vᵀ, the uncertainty of the epoch the position refers to: clock and shutter timing, and the
difference between the light-weighted mean time and the mid-exposure time when transparency or
seeing change during the exposure. On real data this was the dominant error along the motion; see
[Validation on real data](@ref).

## Validation with simulations

The test suite simulates fields from real Gaia stars with Gaia-error and floor realisations and
magnitude-dependent PSF noise. BIC recovers the simulated model (linear, linear+radial, cubic,
quartic, linear+colour, linear+DCR), the coefficients agree within their errors, outliers are
rejected, and the target covariance is calibrated: the mean of d² = eᵀC⁻¹e over Monte Carlo
realisations is 1.96–2.05 (expected 2).
