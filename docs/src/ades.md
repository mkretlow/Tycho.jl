# ADES output

## Records

[`ades_record`](@ref) turns a target position from [`solve_target`](@ref) into an
[`AstrometryRecord`](@ref): the elements of an ADES [ADES](@citep) optical observation as strings, because ADES
expresses precision by the number of digits.

```julia
r = solve_target(sol, target_fit; rate, sigma_time=5.0)
rec = ades_record(r, info.time; permID="390", stn="XXX", mode="CMO", sol,
                  mag=sol.zeropoint - 2.5log10(target_fit.flux), exp=180.0, rmsTime=5.0)
```

| Element | Source |
|---|---|
| `permID` / `provID` / `trkSub` | keywords (at least one) |
| `mode`, `stn` | keywords (`"CCD"`, `"CMO"` for CMOS, …; MPC observatory code) |
| `obsTime` | mid-exposure UTC, `time_digits` decimals (default 2; should reflect the timing accuracy) |
| `ra`, `dec` | degrees; decimals chosen so that the rounding step is ≤ 0.1 σ (`radec_digits=:auto`) |
| `rmsRA`, `rmsDec`, `rmsCorr` | from the target covariance (`rmsRA` refers to α cos δ) |
| `rmsTime` | keyword, e.g. the `sigma_time` given to `solve_target` |
| `astCat`, `photCat` | `"Gaia3"` (Gaia DR3) |
| `mag`, `rmsMag`, `band` | keywords; band `"G"`, since the plate zero point is in Gaia G |
| `rmsFit`, `nStars` | from the [`PlateSolution`](@ref) (`sol` keyword): plate rms per coordinate, number of reference stars |
| `exp`, `logSNR`, `seeing`, `notes`, `remarks` | keywords; `extra` for any other element |

## Files

With ADES.jl loaded (`using ADES`, package extension), [`write_astrometry`](@ref) writes ADES PSV
(`.psv`), ADES XML (`.xml`) or the MPC 80-column format (`.obs`); [`ades_data`](@ref) returns the
`ADES.ADESData` for further use. The observation context (observatory, submitter, measurers,
telescope, …) is given as `section => entries` pairs or as an `ADES.ObsContext`. The data are
validated with `ADES.validate`; problems are returned and warned about.

```julia
using ADES
context = ["observatory" => ["mpcCode" => "XXX"], "submitter" => ["name" => "A. Observer"],
           "measurers" => ["name" => "A. Observer"],
           "telescope" => ["design" => "Reflector", "aperture" => "0.41", "detector" => "CMO"]]
write_astrometry("batch.psv", records; context)
write_astrometry("batch.obs", records; context)       # MPC 80-column
```

Sample output of the synthetic example:

```
permID|provID  |mode|stn|obsTime                |rmsTime|ra        |dec        |rmsRA|rmsDec|rmsCorr|astCat|mag  |band|photCat|exp  |rmsFit|nStars
      |2026 XA1|CMO |XXX|2026-10-12T21:19:05.00Z|0.500  |23.1500279|+29.8588959|0.021|0.018 |-0.084 |Gaia3 |15.49|G   |Gaia3  |180.0|0.020 |50

     K26X01A  B2026 10 12.88825201 32 36.007+29 51 32.03         15.49GW     XXX
```
