"""
    Tycho

Astrometric reduction of CCD images of small bodies against Gaia: catalogue access and epoch
propagation, centroiding, star matching, plate-constant models (linear, polynomial distortion,
differential colour refraction) and ADES output. Blind plate solving through an optional
astrometry.net extension.

Implemented so far (milestone M1): Gaia DR3 cone queries with a local cache ([`gaia_query`](@ref)),
rigorous epoch propagation with full covariance propagation and annual parallax
([`propagate`](@ref)), observed places and their inversion through ERFA ([`observed_place`](@ref),
[`astrometric_place`](@ref)).

Milestone M2: background maps ([`background`](@ref)), matched-filter detection ([`detect`](@ref)),
PSF fitting with position covariances ([`fit_psf`](@ref): Gaussian, elliptical Gaussian, Moffat)
and trailed-source fitting ([`fit_trail`](@ref)).

Milestone M3: gnomonic projection ([`tangent`](@ref)), FITS input (extension, [`readfits`](@ref))
and header metadata ([`frame_info`](@ref)), matching to Gaia with an affine plate
([`match_gaia`](@ref)) and reference-star selection ([`select_reference`](@ref)).

Milestone M4: plate reduction by generalised least squares with Gaia and PSF covariances, a REML
error floor, polynomial models with radial, magnitude, colour and DCR terms, outlier rejection
and BIC model selection ([`fit_plate`](@ref)); target positions with ADES uncertainties
([`solve_target`](@ref)).

Milestone M5: ADES records ([`ades_record`](@ref)) and ADES PSV / XML / MPC 80-column files
through the ADES.jl extension ([`write_astrometry`](@ref)).

Milestone M6: TAN-SIP world coordinate systems ([`TanWCS`](@ref)), blind solutions with a local
astrometry.net ([`solve_field`](@ref)) or the nova.astrometry.net API (JSON extension,
[`nova_solve`](@ref)), and matching started from a WCS.

Timing: corrections of header epochs ([`TimingCorrection`](@ref), [`frame_time`](@ref) with
`correction`, [`frame_time_from_mtime`](@ref)) and the along-/cross-track check against an
ephemeris ([`timing_check`](@ref)).

Not affiliated with the Tycho Tracker software.
"""
module Tycho

using Dates
using Downloads
using LinearAlgebra
using Printf
using SHA
using Statistics
import ERFA

export GaiaStar, StarPosition, Site, Atmosphere
export gaia_query, read_catalog, write_catalog, cachedir
export propagate, propagate_astrometry, covariance, poscov, julian_epoch, nparams
export observed_place, astrometric_place
export robust_stats, Background, background, Detection, detect
export PSFFit, TrailFit, fit_psf, fit_trail, measure, subtract_psf, levmar
export tangent, untangent, readfits, header_value, frame_pointing, frame_scale, frame_time, frame_site,
       frame_gain, frame_saturation, frame_info
export PlateMatch, match_gaia, nmatch, select_reference, field_radius,
       pixel_to_tangent, tangent_to_pixel, pixel_to_sky, sky_to_pixel
export PlateSolution, fit_plate, solve_target, plate_residuals, SOLAR_BP_RP, DCRCalibration
export PixelMap, pixel_map
export TimingCorrection, apply_timing, timing_offset, frame_time_from_mtime, timing_check
export AstrometryRecord, ades_record, ades_data, write_astrometry
export TanWCS, read_wcs, read_header_file, wcs_pixel_to_sky, wcs_sky_to_pixel, wcs_scale, solve_field, nova_solve

include("constants.jl")
include("time.jl")
include("gaia.jl")
include("propagation.jl")
include("places.jl")
include("image.jl")
include("lm.jl")
include("psf.jl")
include("tangent.jl")
include("header.jl")
include("timing.jl")
include("match.jl")
include("plate.jl")
include("ades.jl")
include("wcs.jl")
include("pixelmap.jl")

end
