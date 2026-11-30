# PSF and trail fitting with position uncertainties.
#
# Models (normalised to total flux F, plus a constant local background b), integrated over each pixel
# by n×n sub-sampling:
#   :gaussian    circular Gaussian, parameters (x, y, F, σ, b)
#   :elliptical  elliptical Gaussian, (x, y, F, σ1, σ2, θ, b)
#   :moffat      circular Moffat (Moffat 1969), (x, y, F, α, β, b)
#   trail        circular Gaussian convolved with a line segment of length L and angle θ
#                (Vereš et al. 2012, PASP 124, 1197), (x, y, F, σ, L, θ, b); (x, y) is the
#                segment midpoint, i.e. the position at mid-exposure for uniform motion.
# Pixel noise: σᵢ² = σ_bg² + max(mᵢ − b, 0)/gain (model-based weights in the final pass, so that the
# fit is not biased by noise in the weights). Covariances from (JᵀWJ)⁻¹, scaled by χ²_red when it
# exceeds 1 (`scale_errors=true`).

const FWHM_GAUSS = 2 * sqrt(2 * log(2))

"""
    PSFFit

Result of [`fit_psf`](@ref): position `x`, `y` (pixels, FITS convention) with covariance
`var_x`, `cov_xy`, `var_y` (px²), `flux` ± `flux_err` (ADU), local background `bg`, `fwhm`
(pixels; geometric mean of the axes for elliptical models), `model`, full parameter vector
`params` (model order, widths as σ, α), `chi2red`, number of pixels used `npix`, `saturated`
(saturated pixels were excluded) and `status` (`:ok`, `:maxiter`, `:edge`, `:failed`, `:narrow`:
fitted FWHM below `minfwhm`, i.e. a hot pixel, cosmic-ray hit or other non-stellar spike).
"""
struct PSFFit
    x::Float64
    y::Float64
    var_x::Float64
    cov_xy::Float64
    var_y::Float64
    flux::Float64
    flux_err::Float64
    bg::Float64
    fwhm::Float64
    model::Symbol
    params::Vector{Float64}
    chi2red::Float64
    npix::Int
    saturated::Bool
    status::Symbol
end

"""
    TrailFit

Result of [`fit_trail`](@ref): midpoint `x`, `y` with covariance (px²), `length` ± `length_err`
(px), `angle` ± `angle_err` (degrees, from +x towards +y), `flux` ± `flux_err`, `bg`, `fwhm` of
the cross-trail profile, `chi2red`, `npix`, `saturated`, `status`.
"""
struct TrailFit
    x::Float64
    y::Float64
    var_x::Float64
    cov_xy::Float64
    var_y::Float64
    length::Float64
    length_err::Float64
    angle::Float64
    angle_err::Float64
    flux::Float64
    flux_err::Float64
    bg::Float64
    fwhm::Float64
    chi2red::Float64
    npix::Int
    saturated::Bool
    status::Symbol
end

"""
    poscov(f::Union{PSFFit,TrailFit}) -> Matrix{Float64}

2×2 position covariance (x, y) in px².
"""
poscov(f::Union{PSFFit,TrailFit}) = [f.var_x f.cov_xy; f.cov_xy f.var_y]

function Base.show(io::IO, f::PSFFit)
    @printf(io, "PSFFit(%s, x=%.3f±%.3f, y=%.3f±%.3f, flux=%.1f±%.1f, fwhm=%.2f, χ²r=%.2f, %s)",
            f.model, f.x, sqrt(f.var_x), f.y, sqrt(f.var_y), f.flux, f.flux_err, f.fwhm, f.chi2red, f.status)
end
function Base.show(io::IO, f::TrailFit)
    @printf(io, "TrailFit(x=%.3f±%.3f, y=%.3f±%.3f, L=%.2f±%.2f px, θ=%.2f±%.2f°, flux=%.1f, χ²r=%.2f, %s)",
            f.x, sqrt(f.var_x), f.y, sqrt(f.var_y), f.length, f.length_err, f.angle, f.angle_err, f.flux,
            f.chi2red, f.status)
end

# ------------------------------------------------------------------------------------------------ special functions

"""Error function, fractional error < 1.2e-7 (Numerical Recipes `erfcc`, Chebyshev fit)."""
function _erf(x::Float64)
    z = abs(x)
    t = 1 / (1 + 0.5z)
    c = t * exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
        t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 +
        t * (-0.82215223 + t * 0.17087277)))))))))
    x >= 0 ? 1 - c : c - 1
end

# ------------------------------------------------------------------------------------------------ models
# Internal parameter vectors use logarithms for positive widths (and log(β − 1) for Moffat β).

_npar(m::Symbol) = m === :gaussian ? 5 : m === :elliptical ? 7 : m === :moffat ? 6 : m === :trail ? 7 :
                   throw(ArgumentError("unknown PSF model $m (use :gaussian, :elliptical or :moffat)"))

"""Surface brightness of the source (without background) at offset (u, v) from the centre."""
@inline function _profile(m::Symbol, q, u, v)
    F = q[3]
    if m === :gaussian
        σ = exp(q[4])
        return F / (2π * σ^2) * exp(-(u^2 + v^2) / (2σ^2))
    elseif m === :elliptical
        σ1, σ2, θ = exp(q[4]), exp(q[5]), q[6]
        c, s = cos(θ), sin(θ)
        a = c * u + s * v
        b = -s * u + c * v
        return F / (2π * σ1 * σ2) * exp(-0.5 * ((a / σ1)^2 + (b / σ2)^2))
    elseif m === :moffat
        α, β = exp(q[4]), 1 + exp(q[5])
        return F * (β - 1) / (π * α^2) * (1 + (u^2 + v^2) / α^2)^(-β)
    else # :trail
        σ, L, θ = exp(q[4]), exp(q[5]), q[6]
        c, s = cos(θ), sin(θ)
        a = c * u + s * v                       # along the trail
        b = -s * u + c * v                      # across
        k = 1 / (σ * sqrt(2.0))
        return F / L * exp(-b^2 / (2σ^2)) / (σ * sqrt(2π)) * 0.5 * (_erf((a + L / 2) * k) - _erf((a - L / 2) * k))
    end
end

"""Model pixel values (n×n sub-sampling) at the pixel centres `xs`, `ys`."""
function _model!(out, m::Symbol, q, xs, ys, n)
    b = q[end]
    o = ((1:n) .- (n + 1) / 2) ./ n
    w = 1 / n^2
    @inbounds for k in eachindex(xs)
        u0, v0 = xs[k] - q[1], ys[k] - q[2]
        s = 0.0
        for dv in o, du in o
            s += _profile(m, q, u0 + du, v0 + dv)
        end
        out[k] = s * w + b
    end
    out
end

# ------------------------------------------------------------------------------------------------ fitting

"""Pixels of the box around (x, y): coordinates, values, saturation flag; `nothing` at the edge."""
function _box(img, x, y, rx, ry, saturation)
    nx, ny = size(img)
    i0, j0 = round(Int, x), round(Int, y)
    (i0 - rx < 1 || j0 - ry < 1 || i0 + rx > nx || j0 + ry > ny) && return nothing
    xs, ys, ds = Float64[], Float64[], Float64[]
    sat = false
    border = Float64[]
    for j in j0-ry:j0+ry, i in i0-rx:i0+rx
        v = img[i, j]
        isfinite(v) || continue
        if v >= saturation
            sat = true
            continue
        end
        push!(xs, i); push!(ys, j); push!(ds, v)
        (abs(i - i0) == rx || abs(j - j0) == ry) && push!(border, v)
    end
    (; xs, ys, ds, sat, border)
end

function _fit(img, m::Symbol, q0, x, y, rx, ry; bkg, gain, rms, saturation, oversample, scale_errors, maxiter)
    B = _box(img, x, y, rx, ry, saturation)
    B === nothing && return nothing, :edge, false, 0, NaN
    xs, ys, ds = B.xs, B.ys, B.ds
    n = length(ds)
    n > length(q0) + 2 || return nothing, :failed, B.sat, n, NaN
    i0, j0 = round(Int, x), round(Int, y)
    b0, σb = bkg === nothing ? robust_stats(B.border) : (bkg.level[i0, j0], bkg.rms[i0, j0])
    rms === nothing || (σb = Float64(rms))
    (isfinite(σb) && σb > 0) || (σb = max(std(ds), 1e-6))
    q = copy(q0)
    q[end] = b0
    if !isfinite(q[3])                                             # flux start: background-subtracted sum
        q[3] = max(sum(ds .- b0), 10σb)
    end
    mdl = similar(ds)
    w = similar(ds)
    local sol
    for pass in 1:2                                                  # 1: data weights, 2: model weights
        if pass == 1
            @. w = 1 / sqrt(σb^2 + max(ds - b0, 0) / gain)
        else
            _model!(mdl, m, sol.p, xs, ys, oversample)
            @. w = 1 / sqrt(σb^2 + max(mdl - sol.p[end], 0) / gain)
        end
        res = p -> (_model!(mdl, m, p, xs, ys, oversample); @. (ds - mdl) * w)
        sol = levmar(res, pass == 1 ? q : sol.p; maxiter=maxiter)
    end
    dof = n - length(q)
    χr = sol.chi2 / dof
    C = scale_errors && χr > 1 ? sol.cov .* χr : sol.cov
    p = sol.p
    status = !all(isfinite, p) || !all(isfinite, diag(C)) || any(<(0), diag(C)) ? :failed :
             hypot(p[1] - x, p[2] - y) > max(rx, ry) / 2 ? :failed :
             sol.converged ? :ok : :maxiter
    (; p, C), status, B.sat, n, χr
end

"""
    fit_psf(img, x, y; model=:gaussian, fwhm=3.0, r=nothing, bkg=nothing, gain=1.0, rms=nothing,
            saturation=Inf, oversample=3, scale_errors=true, maxiter=100, minfwhm=1.0) -> PSFFit

Fit a PSF `model` (`:gaussian`, `:elliptical`, `:moffat`) plus a constant background to the
pixels within a square box of half-size `r` (default `ceil(2 fwhm) + 1`) around the start position
(`x`, `y`), by weighted least squares (Levenberg–Marquardt, [`levmar`](@ref)).

Noise model per pixel: σ² = σ_bg² + (model − background)/`gain`, with `gain` in e⁻/ADU and σ_bg
from `rms` (ADU, read and sky noise), else from the [`Background`](@ref) map `bkg`, else from the
robust scatter of the box border. Pixels at or above `saturation` are excluded (the wings of
saturated stars are fitted; flag `saturated`). The position covariance is (JᵀWJ)⁻¹ scaled by
χ²_red if larger than 1 (`scale_errors`). The models are integrated over the pixels with
`oversample`² sub-samples. Fits whose FWHM collapses below `minfwhm` pixels get status `:narrow`
(non-stellar spikes; on real frames these are the fits that otherwise end with `:maxiter`).
"""
function fit_psf(img::AbstractMatrix, x::Real, y::Real; model::Symbol=:gaussian, fwhm::Real=3.0,
                 r::Union{Nothing,Integer}=nothing, bkg::Union{Nothing,Background}=nothing, gain::Real=1.0,
                 rms::Union{Nothing,Real}=nothing, saturation::Real=Inf, oversample::Integer=3,
                 scale_errors::Bool=true, maxiter::Integer=100, minfwhm::Real=1.0)
    np = _npar(model)
    model === :trail && throw(ArgumentError("use fit_trail for trailed sources"))
    R = r === nothing ? ceil(Int, 2fwhm) + 1 : r
    σ0 = fwhm / FWHM_GAUSS
    q0 = model === :gaussian ? [x, y, NaN, log(σ0), 0.0] :
         model === :elliptical ? [x, y, NaN, log(σ0), log(σ0 * 0.95), 0.1, 0.0] :
         [x, y, NaN, log(fwhm / (2 * sqrt(2^(1 / 2.5) - 1))), log(1.5), 0.0]   # Moffat β = 2.5
    sol, status, sat, n, χr = _fit(img, model, q0, x, y, R, R; bkg, gain, rms, saturation, oversample,
                                   scale_errors, maxiter)
    sol === nothing && return PSFFit(NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, model, fill(NaN, np), NaN, n, sat, status)
    p, C = sol.p, sol.C
    params = copy(p)
    if model === :gaussian
        params[4] = exp(p[4])
        fw = FWHM_GAUSS * params[4]
    elseif model === :elliptical
        σa, σb, θ = exp(p[4]), exp(p[5]), p[6]
        σa < σb && ((σa, σb) = (σb, σa); θ += π / 2)       # σ1 ≥ σ2, θ = angle of the major axis
        params[4], params[5], params[6] = σa, σb, mod(θ, π)
        fw = FWHM_GAUSS * sqrt(params[4] * params[5])
    else
        params[4], params[5] = exp(p[4]), 1 + exp(p[5])
        fw = 2params[4] * sqrt(2^(1 / params[5]) - 1)
    end
    status != :edge && isfinite(fw) && fw < minfwhm && (status = :narrow)
    PSFFit(p[1], p[2], C[1, 1], C[1, 2], C[2, 2], p[3], _sqrtvar(C[3, 3]), p[end], fw, model, params, χr, n, sat, status)
end

"""
    fit_trail(img, x, y; length, angle, fwhm=3.0, r=nothing, kw...) -> TrailFit

Fit a trailed source (a circular Gaussian of width `fwhm` convolved with a line segment; Vereš et
al. 2012) to the pixels of a box around (`x`, `y`): midpoint, length, angle (degrees, from +x
towards +y), flux, width and background are free. `length` (px) and `angle` are start values,
e.g. from the predicted motion × exposure time. The box half-size `r` defaults to
`ceil(length/2 + 2 fwhm) + 1`. Other keywords as for [`fit_psf`](@ref). The midpoint is the
position at mid-exposure for uniform motion.
"""
function fit_trail(img::AbstractMatrix, x::Real, y::Real; length::Real, angle::Real, fwhm::Real=3.0,
                   r::Union{Nothing,Integer}=nothing, bkg::Union{Nothing,Background}=nothing, gain::Real=1.0,
                   rms::Union{Nothing,Real}=nothing, saturation::Real=Inf, oversample::Integer=3,
                   scale_errors::Bool=true, maxiter::Integer=100)
    length > 0 || throw(ArgumentError("length must be positive (use fit_psf for point sources)"))
    R = r === nothing ? ceil(Int, length / 2 + 2fwhm) + 1 : r
    q0 = [x, y, NaN, log(fwhm / FWHM_GAUSS), log(length), deg2rad(angle), 0.0]
    sol, status, sat, n, χr = _fit(img, :trail, q0, x, y, R, R; bkg, gain, rms, saturation, oversample,
                                   scale_errors, maxiter)
    nanfit = TrailFit(NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, n, sat, status)
    sol === nothing && return nanfit
    p, C = sol.p, sol.C
    L = exp(p[5])
    θ = rad2deg(mod(p[6], π))                       # a segment has no direction: angle in [0°, 180°)
    TrailFit(p[1], p[2], C[1, 1], C[1, 2], C[2, 2], L, L * _sqrtvar(C[5, 5]), θ, rad2deg(_sqrtvar(C[6, 6])),
             p[3], _sqrtvar(C[3, 3]), p[end], FWHM_GAUSS * exp(p[4]), χr, n, sat, status)
end

"""Standard deviation from a variance; NaN for a negative variance (ill-conditioned fit, status
`:failed`)."""
_sqrtvar(v) = v >= 0 ? sqrt(v) : NaN

"""Internal (log-width) parameter vector of a PSF fit, for re-rendering the model."""
function _internal_params(f::PSFFit)
    q = copy(f.params)
    if f.model === :gaussian
        q[4] = log(q[4])
    elseif f.model === :elliptical
        q[4], q[5] = log(q[4]), log(q[5])
    else
        q[4], q[5] = log(q[4]), log(q[5] - 1)
    end
    q
end

"""
    measure(img, detections; kw...) -> Vector{PSFFit}

[`fit_psf`](@ref) at every [`Detection`](@ref) (keywords passed on).
"""
measure(img::AbstractMatrix, dets::AbstractVector{Detection}; kw...) = [fit_psf(img, d.x, d.y; kw...) for d in dets]

"""
    subtract_psf(img, fits; oversample=3, r=nothing) -> Matrix{Float64}

Copy of `img` with the fitted PSF models of `fits` ([`PSFFit`](@ref)s, background excluded)
subtracted within a box of half-size `r` (default 4 FWHM) around each.
"""
function subtract_psf(img::AbstractMatrix, fits::AbstractVector{PSFFit}; oversample::Integer=3,
                      r::Union{Nothing,Integer}=nothing)
    out = Float64.(img)
    nx, ny = size(out)
    for f in fits
        all(isfinite, f.params) || continue
        q = _internal_params(f)
        R = r === nothing ? ceil(Int, 4f.fwhm) : r
        i0, j0 = round(Int, f.x), round(Int, f.y)
        xs, ys = Float64[], Float64[]
        idx = CartesianIndex{2}[]
        for j in max(1, j0 - R):min(ny, j0 + R), i in max(1, i0 - R):min(nx, i0 + R)
            push!(xs, i); push!(ys, j); push!(idx, CartesianIndex(i, j))
        end
        m = similar(xs)
        _model!(m, f.model, q, xs, ys, oversample)
        for (k, I) in enumerate(idx)
            out[I] -= m[k] - q[end]
        end
    end
    out
end
