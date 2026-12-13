# Timing

For a moving target an error Δt of the observation epoch shifts the measured position along the
track by v Δt: 10 s at 40″/h is 0.1″, more than the plate error of a good frame. The header
times are only as good as the acquisition software's idea of when the exposure started, and
systematic errors of seconds to minutes occur in practice. Check the timing of every camera and
software combination with numbered asteroids before reporting astrometry.

## Corrections

A [`TimingCorrection`](@ref) holds an offset (s, added to the header time), its uncertainty and a
note. [`frame_time`](@ref) and [`frame_info`](@ref) apply it through the `correction` keyword, which
also takes plain seconds or a function of the header, for corrections that change from frame to
frame:

```julia
tc = TimingCorrection(30.0; sigma=2.0, note="numbered asteroids, 2026-01-05")
t, src = frame_time(h; correction=tc)

delays = Dict("img_0001.fits" => 0.0, "img_0002.fits" => 12.5)       # per-frame values (s)
t, src = frame_time(h; correction=hh -> delays[header_value(hh, "FILENAME")])
```

Pass the uncertainty on to the target position and the ADES record:
`solve_target(sol, fit; rate, sigma_time=tc.sigma)` and `ades_record(...; rmsTime=tc.sigma)`.

If the software writes each frame right after readout, the file modification time can replace a
wrong header time: [`frame_time_from_mtime`](@ref) gives mid-exposure = mtime − latency −
exptime/2. Calibrate the latency on frames with known times, and keep the original file times
(copies without `cp -p` lose them).

## Timing check

[`timing_check`](@ref) takes measured positions at the header times and ephemeris positions and
rates at the same times (e.g. JPL Horizons, astrometric, for the observatory code). It splits
the O−C into along- and cross-track components and fits the along-track part as aᵢ = vᵢ Δt
(optionally plus a constant bias, separable only with different speeds):

```julia
r = timing_check(ra, dec, ra_eph, dec_eph, rates)    # rates: (α*, δ) in ″/s, per position or one
r.dt, r.sigma_dt          # epoch error of the header times (s; > 0: times too early)
r.correction              # TimingCorrection(r.dt; sigma=r.sigma_dt)
r.dt_frame                # along / speed per position: frame-to-frame timing errors
r.cross_mean, r.cross_rms # cross-track O−C: astrometric quality, independent of timing
```

The along-track mean also contains any along-track astrometric error and the ephemeris error of
the object; use several numbered objects with small orbit uncertainties, and compare with the
cross-track mean, which shows the size of such systematics.

## Example (synthetic)

Forty 120 s frames of a main-belt asteroid moving at 40″/h, with 0.15″ measurement noise per
axis. The header times are 90 s too early on average, and a further delay that varies from frame
to frame (uniform within ±20 s) is added on top. The ephemeris is evaluated at the header times,
as it would be in practice:

```@example timing
using Tycho, Random
rng = MersenneTwister(1)
n, v = 40, (-38.0 / 3600, 12.0 / 3600)                 # rate (α*, δ) in ″/s
t = (0:n-1) .* 150.0                                   # header mid-exposure times (s)
true_dt = 90.0 .+ 40.0 .* (rand(rng, n) .- 0.5)       # true epoch − header epoch (s)
dec0 = 15.0
ra_eph = 120.0 .+ v[1] .* t ./ 3600 ./ cosd(dec0)      # ephemeris at the header times
dec_eph = dec0 .+ v[2] .* t ./ 3600
ra = ra_eph .+ (v[1] .* true_dt .+ 0.15 .* randn(rng, n)) ./ 3600 ./ cosd(dec0)
dec = dec_eph .+ (v[2] .* true_dt .+ 0.15 .* randn(rng, n)) ./ 3600
r = timing_check(ra, dec, ra_eph, dec_eph, v)
r.correction
```

```@example timing
(; n = r.n, along_rms = r.along_rms, cross_mean = r.cross_mean, cross_rms = r.cross_rms,
 dt_frame_range = extrema(r.dt_frame))
```

The fitted offset recovers the mean delay. The along-track rms is larger than the cross-track
rms because the frame-to-frame part of the delay (≈ 12 s rms, i.e. ≈ 0.13″ at 40″/h) only shows
up along the track; `dt_frame` shows it frame by frame. The cross-track statistics reflect only
the measurement noise.
