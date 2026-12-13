# Timing corrections of observation epochs and the timing check against an ephemeris.
#
# The header time of a frame is only as good as the acquisition software's knowledge of when the
# exposure really started. Systematic errors of seconds to minutes occur in practice (camera
# software that writes the request time while the camera free-runs, clocks without NTP, readout
# and download latencies). For a moving target an epoch error Δt shifts the position along the
# track by v Δt; for a main-belt asteroid at 40″/h, 10 s is already 0.1″.

"""
    TimingCorrection(offset=0.0; sigma=0.0, note="")

Correction of observation epochs: `offset` (s) is added to the time from the FITS header, `sigma`
(s) is the uncertainty of the corrected epoch (pass it on as `sigma_time` to
[`solve_target`](@ref) and as `rmsTime` to [`ades_record`](@ref)); `note` records how the
correction was found. Determine it with [`timing_check`](@ref) on objects with well-known orbits
(numbered asteroids), or independently (GPS-timed frames, satellite trails, file write times:
[`frame_time_from_mtime`](@ref)).

A positive offset means the header times are too early.
"""
struct TimingCorrection
    offset::Float64
    sigma::Float64
    note::String
end
function TimingCorrection(offset::Real=0.0; sigma::Real=0.0, note::AbstractString="")
    isfinite(offset) || throw(ArgumentError("offset must be finite"))
    (isfinite(sigma) && sigma >= 0) || throw(ArgumentError("sigma must be finite and ≥ 0"))
    TimingCorrection(Float64(offset), Float64(sigma), String(note))
end

function Base.show(io::IO, tc::TimingCorrection)
    @printf(io, "TimingCorrection(%+.3f s ± %.3f s", tc.offset, tc.sigma)
    isempty(tc.note) || print(io, ", \"", tc.note, "\"")
    print(io, ")")
end

_seconds(dt::Real) = Millisecond(round(Int64, 1000 * dt))

"""
    apply_timing(t::DateTime, correction) -> DateTime

Corrected epoch `t + offset`. `correction` is a [`TimingCorrection`](@ref), a number of seconds or
`nothing` (no correction). Rounded to milliseconds (the resolution of `DateTime`).
"""
apply_timing(t::DateTime, ::Nothing) = t
apply_timing(t::DateTime, dt::Real) = t + _seconds(dt)
apply_timing(t::DateTime, tc::TimingCorrection) = t + _seconds(tc.offset)

"""
    timing_offset(correction) -> seconds

Offset in seconds of a [`TimingCorrection`](@ref), a number or `nothing` (0).
"""
timing_offset(::Nothing) = 0.0
timing_offset(dt::Real) = Float64(dt)
timing_offset(tc::TimingCorrection) = tc.offset

# a correction given as a function of the header resolves per frame
_resolve_correction(c, h) = c
_resolve_correction(f::Function, h) = f(h)

"""
    frame_time_from_mtime(file, exptime; latency=0.0) -> DateTime
    frame_time_from_mtime(mtime::Real, exptime; latency=0.0) -> DateTime

Mid-exposure UTC time from the file modification time (Unix seconds): the exposure ended
`latency` seconds (readout, download and write) before the file was written, so
mid-exposure = mtime − `latency` − `exptime`/2.

Use it for acquisition software whose header times are unreliable but which writes each frame
right after readout. Calibrate `latency` on frames with independently known times (e.g. the first
frame of a sequence, satellite trails or [`timing_check`](@ref)); it depends on camera, binning,
computer and disk. The modification time must be the original one: copies made without
preserving times (`cp` without `-p`, many sync tools, some archive formats) are useless. The
computer clock should be NTP-disciplined.
"""
function frame_time_from_mtime(mtime::Real, exptime::Real; latency::Real=0.0)
    tend = Dates.unix2datetime(Float64(mtime) - Float64(latency))
    tend - _seconds(exptime / 2)
end
frame_time_from_mtime(file::AbstractString, exptime::Real; latency::Real=0.0) =
    frame_time_from_mtime(mtime(file), exptime; latency)

# ------------------------------------------------------------------------------------------------ check

"""
    timing_check(ra, dec, ra_eph, dec_eph, rate; sigma=nothing, fit_bias=false, nsigma=3.0,
                 maxiter=10, note="") -> NamedTuple

Timing and astrometry check of measured positions of objects with accurate ephemerides (numbered
asteroids): the O−C is split into the along-track and cross-track components, and the mean
along-track O−C divided by the apparent speed gives the epoch error of the header times.

- `ra`, `dec`: measured positions (degrees), at the header (uncorrected) times;
- `ra_eph`, `dec_eph`: ephemeris positions at the same times (degrees; topocentric, same
  reference system as the measurements, e.g. JPL Horizons astrometric ICRF);
- `rate`: apparent motion (α* = dα/dt cos δ, δ) in arcsec/s, one tuple for all or one per
  position (JPL Horizons `dRA*cosD`, `d(DEC)/dt` in ″/h divided by 3600);
- `sigma`: along-track uncertainty per position (arcsec; number or vector), or `nothing` to take
  the uncertainty from the scatter of the residuals.

The model is aᵢ = sᵢ Δt (+ b if `fit_bias`) for the along-track O−C aᵢ and speeds sᵢ, fitted by
weighted least squares with iterative `nsigma` clipping. `fit_bias` adds a constant along-track
offset b; it can only be separated from Δt when the speeds differ (several objects), otherwise
leave it off. Δt > 0 means the header times are too early: add Δt.

Returns `dt` and `sigma_dt` (s), `bias` and `sigma_bias` (″; 0 without `fit_bias`), the
`correction` as a [`TimingCorrection`](@ref) (σ = `sigma_dt`), per position `along`, `cross`
(″), `speed` (″/s), `dt_frame` = along/speed (s; reveals epoch errors that change from frame to
frame) and `used` (not clipped), and the summaries `n` (used), `along_rms` (″, residuals after
the fit), `cross_mean`, `cross_sigma` (its standard error) and `cross_rms` (″). The cross-track
components are independent of timing and check the astrometry itself.
"""
function timing_check(ra::AbstractVector, dec::AbstractVector, ra_eph::AbstractVector, dec_eph::AbstractVector,
                      rate; sigma=nothing, fit_bias::Bool=false, nsigma::Real=3.0, maxiter::Integer=10,
                      note::AbstractString="")
    n = length(ra)
    (length(dec) == n && length(ra_eph) == n && length(dec_eph) == n) ||
        throw(DimensionMismatch("ra, dec, ra_eph, dec_eph must have the same length"))
    rates = _rate_vector(rate, n)
    sig = sigma === nothing ? ones(n) : (sigma isa Real ? fill(Float64(sigma), n) : Float64.(collect(sigma)))
    length(sig) == n || throw(DimensionMismatch("sigma must be a number or have one value per position"))
    all(s -> isfinite(s) && s > 0, sig) || throw(ArgumentError("sigma must be positive"))
    along, cross, speed = zeros(n), zeros(n), zeros(n)
    for i in 1:n
        da = mod(Float64(ra[i]) - Float64(ra_eph[i]) + 180, 360) - 180
        oa = da * cosd(Float64(dec_eph[i])) * 3600
        od = (Float64(dec[i]) - Float64(dec_eph[i])) * 3600
        va, vd = rates[i]
        s = hypot(va, vd)
        s > 0 || throw(ArgumentError("rate of position $i is zero: the along-track direction is undefined"))
        along[i] = (oa * va + od * vd) / s
        cross[i] = (-oa * vd + od * va) / s
        speed[i] = s
    end
    npar = fit_bias ? 2 : 1
    n > npar || throw(ArgumentError("need more than $npar positions"))
    used = trues(n)
    local p, C, res, scale
    for _ in 1:maxiter
        idx = findall(used)
        length(idx) > npar || throw(ArgumentError("too few positions left after clipping"))
        A = fit_bias ? hcat(speed[idx], ones(length(idx))) : reshape(speed[idx], :, 1)
        W = Diagonal(1 ./ sig[idx] .^ 2)
        N = A' * W * A
        p = N \ (A' * W * along[idx])
        res = along .- (fit_bias ? speed .* p[1] .+ p[2] : speed .* p[1])
        chi2 = sum(abs2, res[idx] ./ sig[idx])
        # with sigma given: scale only if the scatter exceeds it; without sigma: empirical scale
        scale = sigma === nothing ? chi2 / (length(idx) - npar) : max(1.0, chi2 / (length(idx) - npar))
        C = inv(N) * scale
        newused = abs.(res ./ sig) .<= nsigma * sqrt(sigma === nothing ? scale : max(1.0, scale))
        newused == used && break
        sum(newused) > npar || break
        used = newused
    end
    idx = findall(used)
    dt, sdt = p[1], sqrt(C[1, 1])
    bias, sbias = fit_bias ? (p[2], sqrt(C[2, 2])) : (0.0, 0.0)
    cu = cross[idx]
    cm = mean(cu)
    crms = sqrt(mean(abs2, cu))
    (; dt, sigma_dt=sdt, bias, sigma_bias=sbias,
       correction=TimingCorrection(dt; sigma=sdt, note=isempty(note) ? "timing_check, n=$(length(idx))" : note),
       along, cross, speed, dt_frame=along ./ speed, used, n=length(idx),
       along_rms=sqrt(mean(abs2, res[idx])), cross_mean=cm,
       cross_sigma=length(cu) > 1 ? std(cu) / sqrt(length(cu)) : NaN, cross_rms=crms)
end

function _rate_vector(rate, n)
    if rate isa Tuple || (rate isa AbstractVector && length(rate) == 2 && eltype(rate) <: Real)
        r = (Float64(rate[1]), Float64(rate[2]))
        return fill(r, n)
    end
    length(rate) == n || throw(DimensionMismatch("rate must be one (α*, δ) pair or one per position"))
    [(Float64(r[1]), Float64(r[2])) for r in rate]
end
