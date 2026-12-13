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

## Differential colour refraction

Two longer GR40RC sequences through the clear filter were reduced again with free and calibrated
DCR terms (local scripts `work/dcr/`): (1669) Dagmar on 2026-04-21/22 (35 frames, z = 41–62°,
hour angle +2.0 to +4.4 h) and (390) Alma on 2026-12-01 (61 frames, z = 26–33°, across the
meridian).

- The colour term that BIC keeps in every frame is differential colour refraction: its
  per-coordinate coefficients follow the zenith direction, (c_ξ, c_η) = a + d (Z_X, Z_Y), with
  d = 0.167 ± 0.004″ (Dagmar) and 0.182 ± 0.007″ (Alma) per magnitude of BP−RP and unit tan z; an
  instrumental part a ≤ 0.02″/mag appeared in the April night only.
- A forced one-parameter `:dcr` term gives d = 0.184 ± 0.001 and 0.179 ± 0.002″/mag (weighted
  means; frame-to-frame scatter 0.008 and 0.021). With ~250 references a single frame determines d
  to 0.004–0.02″/mag.
- Calibrations over each night (per-star residual slopes against the zenith direction, after
  [Lu2025](@citet)): R(c) = −0.173 c + 0.007 c² (Dagmar) and −0.211 c + 0.014 c² (Alma), in arcsec
  per unit tan z. Lu et al. found −0.189 c + 0.022 c² for an 0.8 m telescope with a CCD and clear
  filter.
- Joint calibration over 16 GR40RC nights (482 frames, z = 24–64°, focuser temperature −2 to
  +15 °C), same method with a free constant per night; results in the table below. BIC prefers the quadratic law in every group; two nights could not decide. After the law the
  mean residual slopes are below 0.006″ for BP−RP 0.5–2.5; the few stars redder than BP−RP 3 deviate
  (a colour `cut` is advisable there). The scale varies by about 7 % from night to night, three
  times the formal errors and uncorrelated with temperature (correlation −0.03), so the relative
  uncertainty of a calibration is set from this scatter (σ ≈ 0.07) rather than from the formal error. The nights
  without a filter in the header show 9 % more
  refraction (2.7σ), perhaps an empty filter position instead of the clear glass; for a target
  0.3 mag off the mean reference colour at tan z = 1 that is about 5 mas.
- Target positions with the calibrated law (`dcr=cal`, prior mode, solar colour) differ from the
  production reduction with a free colour term by ≤ 6 mas; the O−C statistics are unchanged.
  With many references per frame the free colour term already corrects DCR for a solar-coloured
  target; the calibration matters for sparse fields and for targets of other colours.
- A target colour from the slope of its O−C against the zenith direction within one night is
  not reliable: Alma gave an unphysical BP−RP = 2.5 ± 0.3, because Z_X changes almost linearly
  with time and any O−C drift in time (timing along the motion, ephemeris rate) enters the slope.
  Several nights or two filters are needed [Guo2023, Jiang2026](@citep).
- Filtered CMOS camera on a 2 m telescope: (202421) 2005 UQ513 with TTT3 (Teide, Y68; QHY600 3×3, 0.192″/px,
  Lum filter), 2026-12-05, 10 × 300 s, z = 26° → 17°, ~90 references per frame (local script in
  the user's project). The forced `:dcr` fits give d = 0.092 ± 0.002″/mag (Gaia DR3) and
  0.088 ± 0.003 (DR4): about half the clear-filter value, as expected for a band without the blue
  end. The free colour coefficients follow the zenith direction: (c_ξ, c_η) = d (Z_X, Z_Y) with the
  same d (χ²/dof 0.97), and the instrumental part is a ≤ 0.006″/mag (marginal). Target positions
  with the calibrated law (prior mode, BP−RP 1.11 ± 0.10) differ from the reduction with a free
  colour term by ≤ 5 mas per frame and < 1.5 mas in the mean of 10 frames, against single-frame
  errors of 26 mas.

Joint DCR calibrations of GR40RC over 16 nights (R in arcsec per unit tan z, c = Gaia BP−RP):

| nights | linear R | quadratic R(c) | R(1) | night-to-night scatter |
|---|---|---|---|---|
| 10 with the clear filter | −0.168 c | −0.223 c + 0.020 c² | −0.203 | 7 % |
| 6 with no filter recorded | −0.187 c | −0.263 c + 0.029 c² | −0.234 | 6 % |
| all 16 | −0.179 c | −0.244 c + 0.024 c² | −0.219 | 7 % |

## Focal length

The fitted plate scales of both nights (six months apart) agree: 0.47764 ± 0.00011″/px, i.e. a
focal length of 3247.5 ± 0.7 mm for 7.52 µm pixels (header value 3250 mm), including the
compression of the scale by refraction (1–2 × 10⁻⁴).
