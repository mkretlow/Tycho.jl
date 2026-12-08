# References

## Bibliography

The works cited in this manual: the methods implemented in Tycho.jl (catalogue and epoch
propagation, PSF and trail fits, plate reduction and model selection, differential colour
refraction, WCS and blind solving, ADES) and the papers and data the validation is compared with.
The records are in [`docs/src/refs.bib`](https://github.com/mkretlow/Tycho.jl/blob/main/docs/src/refs.bib).

```@bibliography
*
```

## Where the references are used

| Topic | Implementation | References |
|---|---|---|
| Gaia catalogue, epoch propagation, covariance | `gaia_query`, `propagate`, `covariance` | [GaiaDR3, GaiaDR3Doc, GaiaDR4Doc, Lindegren2021, Butkevich2014](@cite) |
| Observed places, refraction geometry | `observed_place`, `astrometric_place` (ERFA) | [SOFA](@cite) |
| PSF and trail fits | `fit_psf`, `fit_trail`, `levmar` | [Moffat1969, Veres2012, Levenberg1944, Marquardt1963, Press1992](@cite) |
| Error floor, model selection | `fit_plate` (REML, BIC) | [Patterson1971, Schwarz1978](@cite) |
| Differential colour refraction | `fit_plate(...; dcr)`, `DCRCalibration`, `solve_target(...; sigma_color)` | [Monet1992, Lin2020, Guo2023, Lu2025, Jiang2026, Stone1996, Pier2003, SDSSDR9Astrometry](@cite) |
| Solar colour (default target colour) | `SOLAR_BP_RP` | [Casagrande2018](@cite) |
| WCS, SIP, blind solving | `TanWCS`, `read_wcs`, `solve_field`, `nova_solve` | [Greisen2002, Calabretta2002, Shupe2005, Lang2010](@cite) |
| ADES output | `ades_record`, `write_astrometry` | [ADES](@cite) |

The DCR papers [Guo2023, Lu2025, Jiang2026](@cite) are the basis of the plan for multi-frame
calibrations and target colours (local `PLAN.md`); their PDFs are not part of the repository.
