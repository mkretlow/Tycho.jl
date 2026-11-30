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

Not affiliated with the Tycho Tracker software.
"""
module Tycho

using Dates
using Downloads
using LinearAlgebra
using Printf
using SHA
import ERFA

export GaiaStar, StarPosition, Site, Atmosphere
export gaia_query, read_catalog, write_catalog, cachedir
export propagate, propagate_astrometry, covariance, poscov, julian_epoch, nparams
export observed_place, astrometric_place

include("constants.jl")
include("time.jl")
include("gaia.jl")
include("propagation.jl")
include("places.jl")

end
