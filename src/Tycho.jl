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

include("constants.jl")
include("time.jl")
include("gaia.jl")
include("propagation.jl")
include("places.jl")
include("image.jl")
include("lm.jl")
include("psf.jl")

end
