# End-to-end astrometric reduction of a synthetic frame with Tycho.jl.
#
# A 1600×1000 image is rendered from real Gaia DR3 stars (examples/data/gaia_alma_field.tsv, the
# field of (390) Alma) propagated to the epoch, with a known plate (scale, rotation, flip, radial
# distortion), Gaussian seeing, sky and read noise, hot pixels and a trailed moving target. The
# reduction then runs exactly as on real data: background, detection, PSF fits, matching to Gaia,
# plate model selection, the target position with uncertainties, and ADES / MPC 80-column output.
# Because the truth is known, the result can be checked to the milliarcsecond.
#
# Run (from the package root):  julia --project=examples examples/synthetic_frame.jl
# Output: examples/output/synthetic_frame/ (output.txt, PNG figures, sample.psv, sample.obs)
using Tycho, Dates, Random, LinearAlgebra, Statistics, Printf
using Plots, ADES

const OUT = mkpath(joinpath(@__DIR__, "output", "synthetic_frame"))
const LOG = open(joinpath(OUT, "output.txt"), "w")
say(args...) = (println(args...); println(LOG, args...))
gr(); default(framestyle=:box, dpi=150, fontfamily="sans-serif")

# ------------------------------------------------------------------------------------------- truth
rng = MersenneTwister(2026)
t = DateTime(2026, 10, 12, 21, 19, 5)                    # mid-exposure, UTC
exptime = 180.0
site = Site(15.0, 51.0, 200.0)                            # a generic central European site
stars = read_catalog(joinpath(@__DIR__, "data", "gaia_alma_field.tsv"))
pos = propagate(stars, t)                                 # geocentric places at the epoch
ra0, dec0 = 23.2205, 29.8228                              # "header pointing"
nx, ny = 1600, 1000
scale, θ, k_radial = 0.75, 1.8, 1.5e-3                    # ″/px, degrees, radial distortion at the corner
L = scale .* [cosd(θ) -sind(θ); sind(θ) cosd(θ)] * [-1.0 0.0; 0.0 1.0]   # flipped: x towards west
R = hypot(nx, ny) / 2 * scale
offset = [35.0, -50.0]                                    # pointing error (″)
function sky(x, y)                                        # pixel → standard coordinates (″) about (ra0, dec0)
    v = L * [x - (nx + 1) / 2, y - (ny + 1) / 2]
    v .* (1 + k_radial * sum(abs2, v) / R^2) .+ offset
end
function pixel(xi, eta)                                   # inverse by Newton iterations
    p = L \ ([xi, eta] .- offset) .+ [(nx + 1) / 2, (ny + 1) / 2]
    for _ in 1:20
        J = hcat((sky(p[1] + 0.01, p[2]) .- sky(p[1] - 0.01, p[2])) ./ 0.02,
                 (sky(p[1], p[2] + 0.01) .- sky(p[1], p[2] - 0.01)) ./ 0.02)
        p .-= J \ (sky(p...) .- [xi, eta])
    end
    p
end

# ------------------------------------------------------------------------------------------- image
fwhm, gain, sky_level, readnoise = 3.6, 1.5, 800.0, 6.0  # px, e⁻/ADU, ADU, e⁻
σpsf = fwhm / (2sqrt(2log(2)))
zp = 26.0                                                 # G = zp − 2.5 log10(flux in ADU)
img = fill(sky_level, nx, ny)
E = Tycho._erf
function addstar!(img, x, y, flux)
    r = ceil(Int, 5σpsf)
    for j in max(1, round(Int, y) - r):min(ny, round(Int, y) + r), i in max(1, round(Int, x) - r):min(nx, round(Int, x) + r)
        fx = 0.5 * (E((i + 0.5 - x) / (σpsf * √2)) - E((i - 0.5 - x) / (σpsf * √2)))
        fy = 0.5 * (E((j + 0.5 - y) / (σpsf * √2)) - E((j - 0.5 - y) / (σpsf * √2)))
        img[i, j] += flux * fx * fy
    end
end
truth_xy = Dict{Int,NTuple{2,Float64}}()
for (j, s) in enumerate(pos)
    xi, eta = tangent(s.ra, s.dec, ra0, dec0)
    x, y = pixel(xi, eta)
    (-10 < x < nx + 10 && -10 < y < ny + 10) || continue
    truth_xy[j] = (x, y)
    addstar!(img, x, y, 10^(-0.4 * (s.phot_g_mean_mag - zp)))
end
# moving target: G = 15.5, 40″/h, trail rendered as 60 sub-exposures; true mid-exposure position known
target_mid = [-220.0, 130.0]                              # standard coordinates (″) at mid-exposure
rate = [-40.0, 8.0] ./ 3600                               # ″/s in (xi, eta) ≈ (α*, δ)
for f in range(-0.5, 0.5; length=60)
    xt, yt = pixel((target_mid .+ rate .* (f * exptime))...)
    addstar!(img, xt, yt, 10^(-0.4 * (15.5 - zp)) / 60)
end
target_true = untangent(target_mid..., ra0, dec0)
# noise and hot pixels
img .= img .+ sqrt.(img ./ gain .+ (readnoise / gain)^2) .* randn(rng, nx, ny)
for _ in 1:300
    img[rand(rng, 1:nx), rand(rng, 1:ny)] += 2000 + 20000rand(rng)
end
say("Synthetic frame $(nx)×$(ny), $(length(truth_xy)) Gaia stars rendered (G < 16.5), plate scale $(scale)″/px,")
say(@sprintf("rotation %.1f° (flipped), radial distortion %.1e (%.2f″ at the corner), pointing error %.0f″", θ, k_radial, k_radial * R, hypot(offset...)))

# ------------------------------------------------------------------------------------------- reduction
bkg = background(img; box=100)
dets = detect(img; bkg, fwhm, nsigma=6.0, gain)
fits = [fit_psf(img, d.x, d.y; model=:gaussian, fwhm, bkg, gain) for d in dets]
good = filter(f -> f.status == :ok, fits)
say("\n$(length(dets)) detections (300 hot pixels injected, rejected by `sharplim`), $(length(good)) PSF fits ok")

m = match_gaia(good, pos, ra0, dec0)                      # no scale given: triangle matching
say("match_gaia:  ", m)
refs = select_reference(m, good, pos; fwhm)
sol = fit_plate(m, good, pos; refs, models=1:5, terms=(:radial, :mag, :color), radial_center=((nx + 1) / 2, (ny + 1) / 2))
say("fit_plate:   ", sol)
say("\nModel comparison (BIC, lower is better; best five):")
for c in sort(sol.comparison; by=c -> c.bic)[1:5]
    say(@sprintf("  %-9s %-18s k=%2d  BIC=%8.1f  floor=%.4f″  rms=%.4f″", c.base, join(c.terms, "+"), c.k, c.bic, c.floor, c.rms))
end
ik = findfirst(==("radial k"), sol.names)
if ik !== nothing
    say(@sprintf("radial k = %.2e ± %.1e (true %.2e at the fit's normalisation radius %.0f″)",
                 sol.coef[ik], sqrt(sol.cov[ik, ik]), k_radial * (sol.radius / R)^2, sol.radius))
end

# target: nearest detection to the predicted position, trailed-source fit with the known rate
xp, yp = pixel(target_mid...)
k = argmin([hypot(f.x - xp, f.y - yp) for f in good])
f0 = good[k]
vpx = (pixel((target_mid .+ rate .* 30)...) .- pixel((target_mid .- rate .* 30)...)) ./ 60   # px/s
trail = fit_trail(img, f0.x, f0.y; length=hypot(vpx...) * exptime, angle=atand(vpx[2], vpx[1]), fwhm, bkg, gain)
res_psf = solve_target(sol, f0)
res_trail = solve_target(sol, trail; rate=rate, sigma_time=0.5)
say("\nTarget (true position known):")
for (name, r) in (("PSF fit", res_psf), ("trail fit", res_trail))
    dra = (r.ra - target_true[1]) * cosd(target_true[2]) * 3600
    ddec = (r.dec - target_true[2]) * 3600
    say(@sprintf("  %-9s RA %.7f° Dec %+.6f°  error (%+.3f″, %+.3f″)  σ (%.3f″, %.3f″, ρ %+.2f)",
                 name, r.ra, r.dec, dra, ddec, r.rmsRA, r.rmsDec, r.rmsCorr))
end
say(@sprintf("  trail length %.2f ± %.2f px (true %.2f px), magnitude G %.2f (true 15.5)",
             trail.length, trail.length_err, hypot(vpx...) * exptime, sol.zeropoint - 2.5log10(trail.flux)))

# ------------------------------------------------------------------------------------------- ADES / MPC
ctx = ObsContext([
    ContextSection("observatory", ["mpcCode" => "XXX"]),
    ContextSection("submitter", ["name" => "Tycho.jl example"]),
    ContextSection("measurers", ["name" => "Tycho.jl example"]),
    ContextSection("telescope", ["design" => "Reflector", "aperture" => "0.40", "detector" => "CMO"]),
    ContextSection("comment", ["line" => "Synthetic frame from examples/synthetic_frame.jl; not real data."]),
])
r = res_trail
obs = [Observation(:optical; provID="2026 XA1", mode="CMO", stn="XXX",
                   obsTime=Dates.format(t, "yyyy-mm-ddTHH:MM:SS") * ".00Z",
                   ra=@sprintf("%.7f", r.ra), dec=@sprintf("%+.6f", r.dec),
                   rmsRA=@sprintf("%.3f", r.rmsRA), rmsDec=@sprintf("%.3f", r.rmsDec),
                   rmsCorr=replace(@sprintf("%.3f", r.rmsCorr), "-0.000" => "0.000"),
                   astCat="Gaia3", mag=@sprintf("%.1f", sol.zeropoint - 2.5log10(trail.flux)), band="G", photCat="Gaia3")]
data = ADESData(ctx, obs)
problems = validate(data)
write_psv(joinpath(OUT, "sample.psv"), data)
write_mpc80(joinpath(OUT, "sample.obs"), data)
say("\nADES validation: ", isempty(problems) ? "no problems" : join(problems, "; "))
say("ADES PSV record:\n  ", last(readlines(joinpath(OUT, "sample.psv"))))
say("MPC 80-column record:\n  ", last(readlines(joinpath(OUT, "sample.obs"))))

# ------------------------------------------------------------------------------------------- figures
med, sd = median(img), median(bkg.rms)
lo, hi = med - 1sd, med + 12sd                           # display stretch around the sky level
xr, yr = 900:1400, 550:900                                # crop around the target (full frame is too large to show stars)
p1 = heatmap(xr, yr, permutedims(clamp.(img[xr, yr], lo, hi)); color=:grays, aspect_ratio=:equal, colorbar=false,
             xlims=extrema(xr), ylims=extrema(yr), size=(900, 650), title="crop of the synthetic frame: matched stars, target, rejected spikes")
inr(x, y) = first(xr) <= x <= last(xr) && first(yr) <= y <= last(yr)
mx = [good[i].x for (i, _) in m.pairs if inr(good[i].x, good[i].y)]; my = [good[i].y for (i, _) in m.pairs if inr(good[i].x, good[i].y)]
# outlines drawn as lines (marker fills are opaque in the GR backend)
ring(x, y, r) = (x .+ r .* cos.(range(0, 2π; length=40)), y .+ r .* sin.(range(0, 2π; length=40)))
for (k, (x, y)) in enumerate(zip(mx, my))
    plot!(p1, ring(x, y, 9)...; color=:orange, lw=1.5, label=k == 1 ? "matched Gaia stars" : "")
end
plot!(p1, f0.x .+ 11 .* [-1, 1, 1, -1, -1], f0.y .+ 11 .* [-1, -1, 1, 1, -1]; color=:red, lw=2, label="target")
savefig(p1, joinpath(OUT, "frame.png"))

pr = plate_residuals(sol)
xs = [good[q.source].x for q in pr]; ys = [good[q.source].y for q in pr]
kq = 1500
p2 = quiver(xs, ys; quiver=([q.dxi for q in pr] .* kq, [q.deta for q in pr] .* kq), aspect_ratio=:equal,
            xlims=(1, nx), ylims=(1, ny), xlabel="x (px)", ylabel="y (px)", size=(900, 600), label="",
            title="plate residuals of $(length(pr)) reference stars (1″ = $(kq) px), model $(sol.base)+$(join(sol.terms, "+"))")
savefig(p2, joinpath(OUT, "residuals.png"))

cs = sort(sol.comparison; by=c -> c.bic)[1:min(10, end)]
p3 = bar([string(c.base, isempty(c.terms) ? "" : "+" * join(c.terms, "+")) for c in cs], [c.bic - cs[1].bic for c in cs];
         xrotation=40, ylabel="ΔBIC", label="", title="plate model selection (best 10)", size=(900, 500), bottom_margin=12Plots.mm)
savefig(p3, joinpath(OUT, "bic.png"))

cut = 15
xc, yc = round(Int, trail.x), round(Int, trail.y)
p4 = heatmap(xc-cut:xc+cut, yc-cut:yc+cut, permutedims(img[xc-cut:xc+cut, yc-cut:yc+cut]); color=:viridis,
             aspect_ratio=:equal, xlims=(xc - cut - 0.5, xc + cut + 0.5), ylims=(yc - cut - 0.5, yc + cut + 0.5),
             title="target: trail fit midpoint (+), true mid-exposure position (×)", titlefontsize=9)
xt, yt = pixel(target_mid...)
scatter!(p4, [trail.x], [trail.y]; marker=:+, ms=10, color=:white, label="fit")
scatter!(p4, [xt], [yt]; marker=:x, ms=8, color=:red, label="truth")
savefig(p4, joinpath(OUT, "target.png"))
close(LOG)
println("\nwritten to ", OUT)
