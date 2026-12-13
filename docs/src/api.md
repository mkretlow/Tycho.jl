# API

```@docs
Tycho
```

```@index
```

## Catalogue, propagation, places

```@docs
GaiaStar
gaia_query
read_catalog
write_catalog
cachedir
nparams
covariance
StarPosition
propagate
propagate_astrometry
poscov
julian_epoch
Site
Atmosphere
observed_place
astrometric_place
```

## Measurement

```@docs
robust_stats
Background
background
Detection
detect
PSFFit
TrailFit
fit_psf
fit_trail
measure
subtract_psf
levmar
```

## FITS, headers, tangent plane

```@docs
readfits
header_value
frame_info
frame_pointing
frame_scale
frame_time
frame_site
frame_gain
frame_saturation
tangent
untangent
```

## Timing

```@docs
TimingCorrection
apply_timing
timing_offset
frame_time_from_mtime
timing_check
```

## Matching

```@docs
PlateMatch
match_gaia
nmatch
select_reference
field_radius
pixel_to_tangent
```

## Plate fit and targets

```@docs
PlateSolution
fit_plate
solve_target
DCRCalibration
plate_residuals
SOLAR_BP_RP
PixelMap
pixel_map
```

## ADES records and files

```@docs
AstrometryRecord
ades_record
ades_data
write_astrometry
```

## WCS and blind solvers

```@docs
TanWCS
read_wcs
read_header_file
wcs_pixel_to_sky
wcs_scale
solve_field
nova_solve
```
