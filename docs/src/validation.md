# Validation on real data

Frames of the GR40RC telescope (0.41 m f/8 Ritchey–Chrétien, QHY600M at 2×2 binning,
0.4776″/px, clear filter, no darks or flats) were reduced with the full pipeline (scripts in the
local `work/m4/`): Gaussian PSF fits, matching, `fit_plate` with
`terms=(:radial, :mag, :color)`, target positions with [`solve_target`](@ref). The positions are
compared with JPL Horizons ephemerides (geocentric query, topocentric parallax applied locally).

## (390) Alma, 2026-10-12

25 frames of 180 s, G = 14.0, motion 33″/h almost entirely in RA (3.5 px per exposure).

```
O−C α*: mean +0.015″ (weighted +0.017 ± 0.004), std 0.054″
O−C δ : mean -0.019″ (weighted -0.016 ± 0.004), std 0.018″
stated σ: median 0.022″ (α*), 0.022″ (δ)
plate models: quadratic+radial+mag+color ×17, quadratic+mag+color ×4, quadratic+radial+color ×3, cubic+mag+color ×1
plate rms per coordinate: median 0.091″, floor median 0.014″, refs median 331
reference stars (7948 residual pairs): std of normalised residuals 0.96 (ξ), 0.89 (η)
```

![O−C vs time](assets/real/390_Alma_2026-10-12/oc_time.png)

Across the motion (δ) the scatter, 0.018″, agrees with the stated 0.022″. Along the motion
(α*) it is 2.4 times larger. Gaussian, Moffat and trailed-source fits of the target give the same
along-track offsets, no Gaia star down to G = 21 lies within 8″ of the target, and the frame start
times are regular to 0.5 s; the excess corresponds to σ_t ≈ 5 s in the epoch of the light-weighted
position, which `solve_target(...; rate, sigma_time)` can include.

![O−C scatter](assets/real/390_Alma_2026-10-12/oc_scatter.png)

The reference-star residuals are consistent with their covariances and show no systematic
pattern over the field:

![normalised residuals](assets/real/390_Alma_2026-10-12/refs_normalised.png)
![residual field](assets/real/390_Alma_2026-10-12/refs_field.png)

## (136108) Haumea, 2026-04-22

12 frames of 360 s, G = 17.0, motion 2.7″/h; 11 reduced (in one frame the target was not found
near the prediction).

```
O−C α*: mean +0.044″ (weighted +0.042 ± 0.022), std 0.061″
O−C δ : mean +0.090″ (weighted +0.069 ± 0.022), std 0.121″
stated σ: median 0.091″ (α*), 0.091″ (δ)
Σd²/2N about the weighted mean: 1.29
```

![O−C vs time](assets/real/136108_Haumea_2026-04-22/oc_time.png)

## Focal length

The fitted plate scales of both nights (six months apart) agree: 0.47764 ± 0.00011″/px, i.e. a
focal length of 3247.5 ± 0.7 mm for 7.52 µm pixels (header value 3250 mm), including the
compression of the scale by refraction (1–2 × 10⁻⁴).
