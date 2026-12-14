using Tycho
using Test
using Dates
using LinearAlgebra
using Random
using Statistics
import ERFA

const T = Tycho

# Barnard's star, values close to Gaia DR3 (correlations invented for the tests)
barnard(; rv=-110.0, params=31) = GaiaStar(4472832130942575872, 2016.0, 269.44850252, 4.73942013, 0.02, 0.02,
    546.98, 0.04, -801.55, 0.03, 10362.39, 0.03, 0.1, 0.2, -0.3, 0.1, 0.05, 0.2, -0.1, 0.1, 0.2, 0.3,
    rv, 0.2, params, 8.19, 2.83, 1.1)
twop() = GaiaStar(2, 2016.0, 10.0, 20.0, 1.5, 1.2, NaN, NaN, NaN, NaN, NaN, NaN, 0.1, NaN, NaN, NaN, NaN, NaN,
    NaN, NaN, NaN, NaN, NaN, NaN, 3, 20.9, NaN, NaN)
masdiff(a, b, dec) = ((a.ra - b.ra) * cosd(dec) * 3.6e6, (a.dec - b.dec) * 3.6e6)

@testset "Tycho.jl" begin
    @testset "time and constants" begin
        @test T.AV ≈ 4.740470463533348
        # 2000-01-01T12:00 UTC = TT − 64.184 s
        @test julian_epoch(DateTime(2000, 1, 1, 12)) ≈ 2000.0 + 64.184 / 86400 / 365.25 atol = 1e-12
        @test julian_epoch(2020.5) == 2020.5
        @test nparams(barnard()) == 5 && nparams(twop()) == 2 && nparams(barnard(params=95)) == 6
    end

    @testset "covariance" begin
        s = barnard()
        C = covariance(s)
        @test issymmetric(C) && isposdef(C)
        @test C[1, 1] ≈ 0.02^2 && C[3, 5] ≈ 0.2 * 0.04 * 0.03
        pmr = s.radial_velocity * s.parallax / T.AV
        @test C[1, 6] ≈ C[1, 3] * pmr / s.parallax
        @test C[6, 6] ≈ (pmr / s.parallax)^2 * C[3, 3] + (s.parallax * 0.2 / T.AV)^2
        C2 = covariance(barnard(rv=NaN))
        @test all(iszero, C2[:, 6])
        Cp = covariance(twop(); pm_prior=5.0)
        @test Cp[4, 4] == 25.0 && Cp[3, 3] == 0.0
    end

    @testset "epoch propagation" begin
        s = barnard(rv=NaN)
        # identity at the reference epoch
        a = propagate_astrometry(s, 2016.0; observer=:barycenter)
        @test a.ra ≈ s.ra atol = 1e-12
        @test a.dec ≈ s.dec atol = 1e-12
        @test a.cov ≈ covariance(s) rtol = 1e-6
        # rigorous space motion agrees with ERFA pmsafe for v_r = 0 (no light-time difference then)
        for ep in (2000.0, 2026.9, 2040.0)
            a = propagate_astrometry(s, ep; observer=:barycenter)
            r = ERFA.pmsafe(deg2rad(s.ra), deg2rad(s.dec), s.pmra * T.MAS / cosd(s.dec), s.pmdec * T.MAS,
                            s.parallax / 1000, 0.0, T.JD2000, 16 * 365.25, T.JD2000, (ep - 2000) * 365.25)
            dra, ddec = masdiff((ra=rad2deg(r[1]), dec=rad2deg(r[2])), a, a.dec)
            @test abs(dra) < 1e-5 && abs(ddec) < 1e-5
            @test a.parallax ≈ r[5] * 1000 rtol = 1e-6   # ERFA starpm: light-time terms, < 1e-3 mas
            @test a.pmdec ≈ rad2deg(r[4]) * 3.6e6 rtol = 1e-9
        end
        # covariance propagation agrees with linear propagation for small curvature
        t = 10.0
        a = propagate_astrometry(s, 2016.0 + t; observer=:barycenter)
        C0 = covariance(s)
        @test a.cov[1, 1] ≈ C0[1, 1] + 2t * C0[1, 4] + t^2 * C0[4, 4] rtol = 1e-3
        @test a.cov[2, 2] ≈ C0[2, 2] + 2t * C0[2, 5] + t^2 * C0[5, 5] rtol = 1e-3
        @test a.cov[1, 2] ≈ C0[1, 2] + t * (C0[1, 5] + C0[2, 4]) + t^2 * C0[4, 5] rtol = 1e-2
        @test isposdef(a.cov)
        # radial velocity: perspective acceleration changes the proper motion, μr uncertainty enters
        b = propagate_astrometry(barnard(), 2026.0; observer=:barycenter)
        @test b.pmdec > a.pmdec          # approaching star: proper motion grows
        @test b.cov[1, 1] > 0 && isposdef(b.cov)
        # two-parameter solution: position fixed, uncertainty grows with the proper-motion prior
        p = propagate(twop(), 2026.0; pm_prior=10.0, observer=:barycenter)
        @test p.ra ≈ 10.0 && p.dec ≈ 20.0
        @test sqrt(p.var_ra) ≈ sqrt(1.5^2 + 100.0^2) rtol = 1e-6
        @test isnan(p.parallax) && p.nparams == 2
        # vector method equals scalar method
        ps = propagate([s, twop()], DateTime(2026, 6, 15, 22))
        @test ps[1] == propagate(s, DateTime(2026, 6, 15, 22))
    end

    @testset "parallax and observed places (ERFA)" begin
        s = barnard()
        site = Site(10.0, 53.5, 50.0)
        t = DateTime(2026, 6, 15, 22)
        g = propagate(s, t)                             # geocentric
        bc = propagate(s, t; observer=:barycenter)
        sh = masdiff(g, bc, g.dec)
        @test 100 < hypot(sh...) < s.parallax * 1.02    # annual parallax displacement
        # custom observer at the barycentre equals :barycenter
        @test propagate(s, t; observer=[0.0, 0.0, 0.0]).ra ≈ bc.ra
        # observed place and back: ERFA's astrometric place agrees with our geocentric position
        for atm in (Atmosphere(pressure=0.0), Atmosphere(temperature=5.0, humidity=0.7))
            o = observed_place(s, t, site; atmosphere=atm)
            @test 40 < o.zd < 70
            back = astrometric_place(o.az, o.zd, t, site; atmosphere=atm)
            d = masdiff(back, g, g.dec)
            @test hypot(d...) < 0.1
        end
        # refraction lifts the star
        o0 = observed_place(s, t, site; atmosphere=Atmosphere(pressure=0.0))
        o1 = observed_place(s, t, site)
        @test 30 < (o0.zd - o1.zd) * 3600 < 120
        # direction method equals star method with propagated barycentric position
        o2 = observed_place(bc.ra, bc.dec, t, site; parallax=bc.parallax)
        @test o2.zd ≈ o1.zd atol = 1e-9
    end

    @testset "parsing and cache files" begin
        hdr = "source_id,ref_epoch,ra,dec,ra_error,dec_error,parallax,parallax_error,pmra,pmra_error,pmdec," *
              "pmdec_error,ra_dec_corr,ra_parallax_corr,ra_pmra_corr,ra_pmdec_corr,dec_parallax_corr,dec_pmra_corr," *
              "dec_pmdec_corr,parallax_pmra_corr,parallax_pmdec_corr,pmra_pmdec_corr,radial_velocity," *
              "radial_velocity_error,astrometric_params_solved,phot_g_mean_mag,bp_rp,ruwe"
        csv = hdr * "\n" *
              "4155240263179369216,2016.0,279.8025189247133,-10.15473101982205,1.3324533,1.44878,2.299027628049893," *
              "1.1132355,-5.128173209221645,1.3020287,-2.1527045718605167,1.2720703,0.77880055,-0.31048262,-0.67090046," *
              "-0.6924535,-0.5194511,-0.43268812,-0.8167064,-0.23685628,0.27657914,0.59606797,,,95,20.394112,2.0249958,1.0223665\n" *
              "4155247994123459200,2016.0,280.0354000207231,-10.031192316023654,2.1,1.9,,,,,,,0.3,,,,,,,,,,,,3,20.9,,\n"
        names = Dict(f => (f == :params_solved ? "astrometric_params_solved" : string(f)) for f in T.GAIA_FIELDS)
        st = T._parse_table(csv, ',', names, 2016.0)
        @test length(st) == 2
        @test st[1].source_id == 4155240263179369216 && st[1].params_solved == 95
        @test isnan(st[1].radial_velocity) && st[1].ruwe ≈ 1.0223665
        @test nparams(st[2]) == 2 && isnan(st[2].parallax)
        # VizieR asu-tsv layout: comments, header, units, dashes, data
        vcols = [T.VIZIER_COLUMNS[f] for f in T.GAIA_FIELDS if f != :ref_epoch]
        tsv = "#RESOURCE=yCat_1355\n#Table\tI/355/gaiadr3\n\n" * join(vcols, '\t') * "\n" *
              join(fill("", length(vcols)), '\t') * "\n" * join(fill("---", length(vcols)), '\t') * "\n" *
              join(["66714384142368256", "56.87125084", "24.10493451", "0.5", "0.4", "", "", "", "", "", "",
                    "0.1", "", "", "", "", "", "", "", "", "", "", "", "3", "2.896", "", ""], '\t') * "\n"
        vn = Dict(f => T.VIZIER_COLUMNS[f] for f in T.GAIA_FIELDS if f != :ref_epoch)
        sv = T._parse_table(tsv, '\t', vn, 2016.0; vizier=true)
        @test length(sv) == 1 && sv[1].ref_epoch == 2016.0 && sv[1].phot_g_mean_mag ≈ 2.896
        # cache format round trip (exact, NaN preserved)
        dir = mktempdir()
        f = write_catalog(joinpath(dir, "gaia", "x.tsv"), vcat(st, [barnard()]))
        back = read_catalog(f)
        @test back == vcat(st, [barnard()])
        @test T._cache_key(:DR3, 1.0, 2.0, 0.1, Inf) != T._cache_key(:DR3, 1.0, 2.0, 0.1, 16)
        @test_throws ArgumentError gaia_query(10.0, 95.0, 0.1; cachedir=dir)
        @test_throws ArgumentError gaia_query(10.0, 20.0, 0.1; release=:DR9, cachedir=dir)
        # cached result is used without network access
        key = T._cache_key(:DR3, 10.0, 20.0, 0.1, Inf)
        write_catalog(joinpath(dir, "gaia", key * ".tsv"), [barnard()])
        @test gaia_query(10.0, 20.0, 0.1; cachedir=dir, service=:nonexistent) == [barnard()]

        # Gaia DR4: ESA TAP response (2026-12-08, 0.04° around RA 20.18, Dec +36.79): solution code
        # column `astrometric_params`, flag `unreliable_astrometry` (ESA true/false, ARI 0/1/empty)
        rel = T.RELEASES[:DR4]
        @test rel.epoch == 2017.5 && rel.vizier === nothing && rel.params == "astrometric_params"
        @test T.RELEASES[:DR3].params == "astrometric_params_solved" && T.RELEASES[:DR3].unreliable === nothing
        dr4 = read(joinpath(@__DIR__, "data", "gaia_dr4_esa.csv"), String)
        n4 = Dict(f => (f == :params_solved ? rel.params : string(f)) for f in T.GAIA_FIELDS)
        s4 = T._parse_table(dr4, ',', n4, rel.epoch; flag=rel.unreliable)
        @test length(s4) == 24 && all(s -> s.ref_epoch == 2017.5, s4)
        @test count(s -> nparams(s) == 6, s4) == 21                       # 22 six-parameter, 1 flagged
        @test count(s -> s.params_solved == 0, s4) == 1                   # unreliable_astrometry = true
        @test count(s -> s.params_solved == 2015, s4) == 2 && all(s -> nparams(s) == 0, filter(s -> s.params_solved == 2015, s4))
        flagged = only(filter(s -> s.params_solved == 0, s4))
        @test isfinite(flagged.parallax) && isfinite(flagged.ra)          # kept for matching, not as reference
        ari = replace(dr4, r",true(\r?)$"m => s",1\1", r",false(\r?)$"m => s",0\1")
        @test ari != dr4
        @test [s.params_solved for s in T._parse_table(ari, ',', n4, rel.epoch; flag=rel.unreliable)] ==
              [s.params_solved for s in s4]
        @test length(T._parse_table(dr4, ',', n4, rel.epoch)) == 24        # without flag handling
        @test_throws ErrorException T._parse_table(dr4, ',', n4, rel.epoch; flag="no_such_flag")
        # references: flagged and NSS stars are not selected (nparams = 0)
        p4 = propagate(s4, DateTime(2026, 12, 5))
        @test count(p -> p.nparams == 6, p4) == 21 && count(p -> p.nparams == 0, p4) == 3
        # DR4 cache key differs from DR3; VizieR is not offered for DR4
        @test T._cache_key(:DR4, 10.0, 20.0, 0.1, Inf) != T._cache_key(:DR3, 10.0, 20.0, 0.1, Inf)
        @test startswith(T._cache_key(:DR4, 10.0, 20.0, 0.1, Inf), "DR4_")
        @test_throws ArgumentError gaia_query(10.0, 20.0, 0.1; release=:DR4, service=:vizier, cachedir=dir, cache=false)
        @test_throws ArgumentError gaia_query(10.0, 20.0, 0.1; release=:DR3, service=:ari, cachedir=dir, cache=false)
        @test T.RELEASES[:DR3].services[1] == :esa && T.RELEASES[:DR4].services == (:ari, :esa)
        @test all(s -> haskey(T.SERVICES, s), union(T.RELEASES[:DR3].services, T.RELEASES[:DR4].services))
        key4 = T._cache_key(:DR4, 10.0, 20.0, 0.1, Inf)
        write_catalog(joinpath(dir, "gaia", key4 * ".tsv"), s4)
        @test gaia_query(10.0, 20.0, 0.1; release=:DR4, cachedir=dir) == s4   # cache round trip
    end

    @testset "image: background and detection" begin
        rng = MersenneTwister(11)
        @test T._erf(0.5) ≈ 0.5204998778130465 atol = 2e-7
        @test T._erf(-1.0) ≈ -0.8427007929497149 atol = 2e-7
        @test T._erf(2.0) ≈ 0.9953222650189527 atol = 2e-7
        m, sd = robust_stats(vcat(randn(rng, 10_000), fill(1e6, 50), [NaN]))
        @test abs(m) < 0.05 && abs(sd - 1) < 0.05
        gain, rn = 2.0, 8.0
        noise(img) = img .+ sqrt.(max.(img, 0) ./ gain .+ (rn / gain)^2) .* randn(rng, size(img)...)
        nx, ny = 240, 160
        bgt = [150 + 0.2i + 0.1j for i in 1:nx, j in 1:ny]
        stars = [(15 + 210 * (k % 6) / 5 + rand(rng), 15 + 130 * (k ÷ 6) / 4 + rand(rng), 3000.0 + 1000k) for k in 0:29]
        push!(stars, (stars[8][1] + 5.0, stars[8][2] + 0.6, 1500.0))          # faint companion at 5 px
        mdl = copy(bgt)
        for (x, y, F) in stars, j in 1:ny, i in max(1, floor(Int, x) - 8):min(nx, ceil(Int, x) + 8)
            abs(j - y) < 9 || continue                       # pixel-integrated Gaussian, σ = 1.3 px
            g(t) = T._erf(t / (1.3 * √2))
            mdl[i, j] += F * 0.25 * (g(i + 0.5 - x) - g(i - 0.5 - x)) * (g(j + 0.5 - y) - g(j - 0.5 - y))
        end
        img = noise(mdl)
        b = background(img; box=40)
        @test maximum(abs.(b.level .- bgt)) < 3
        @test abs(median(b.rms) / sqrt(median(bgt) / gain + (rn / gain)^2) - 1) < 0.1
        found(d, s) = any(o -> hypot(o.x - s[1], o.y - s[2]) < 1.0, d)
        d1 = detect(img; bkg=b, fwhm=3.0, nsigma=5)
        @test all(found(d1, s) for s in stars[1:30])
        @test all(any(s -> hypot(o.x - s[1], o.y - s[2]) < 1.5, stars) for o in d1)   # no spurious sources
        @test issorted(d1; by=o -> -o.flux)
        d2 = detect(img; bkg=b, fwhm=3.0, nsigma=5, passes=2, gain=gain)
        @test found(d2, stars[end]) && length(d2) == 31
        # subtracting the fitted stars leaves noise
        fits = measure(img, d2; bkg=b, gain=gain, fwhm=3.0)
        res = subtract_psf(img, fits) .- b.level
        σexp = sqrt.(b.rms .^ 2 .+ max.(mdl .- bgt, 0) ./ gain)      # sky + star photon noise
        # blended pair (star 8 + companion at 5 px) excluded: no simultaneous fit of blends yet
        keep = [hypot(i - stars[8][1], j - stars[8][2]) > 12 for i in 1:nx, j in 1:ny]
        @test std((res ./ σexp)[keep]) < 1.1
        # hot pixels (away from the stars) are not detected; with sharplim=0 they are
        hot = copy(img)
        spikes = [(36, 63), (120, 30), (205, 128)]
        for (i, j) in spikes
            hot[i, j] += 5000
        end
        dh = detect(hot; bkg=b, fwhm=3.0, nsigma=5)
        @test length(dh) == length(d1) && all(found(dh, s) for s in stars[1:30])
        d0 = detect(hot; bkg=b, fwhm=3.0, nsigma=5, sharplim=0)
        @test all(found(d0, (i, j)) for (i, j) in spikes)
        # a spike fitted as a star collapses: status :narrow
        f = fit_psf(hot, 120.0, 30.0; fwhm=3.0, bkg=b, gain=gain)
        @test f.status == :narrow
    end

    @testset "PSF and trail fits" begin
        rng = MersenneTwister(12)
        E = T._erf
        gpix(i, j, x0, y0, σ) = 0.25 * (E((i + 0.5 - x0) / (σ * √2)) - E((i - 0.5 - x0) / (σ * √2))) *
                                (E((j + 0.5 - y0) / (σ * √2)) - E((j - 0.5 - y0) / (σ * √2)))
        sky, gain, rn = 200.0, 2.0, 8.0
        σbg = sqrt(sky / gain + (rn / gain)^2)
        noise(img) = img .+ sqrt.(max.(img, 0) ./ gain .+ (rn / gain)^2) .* randn(rng, size(img)...)
        sup(f, nx, ny; n=9) = (o = ((1:n) .- (n + 1) / 2) ./ n;
                               [sum(f(i + a, j + b) for a in o, b in o) / n^2 for i in 1:nx, j in 1:ny])
        # Monte Carlo: unbiased positions, pulls of unit width (Gaussian, undersampled case included)
        for σ in (1.2, 0.7)
            dx, pull = Float64[], Float64[]
            for _ in 1:150
                x0, y0 = 15 + rand(rng), 15 + rand(rng)
                img = noise([sky + 20000 * gpix(i, j, x0, y0, σ) for i in 1:30, j in 1:30])
                f = fit_psf(img, round(x0), round(y0); fwhm=2.355σ, gain=gain, rms=σbg)
                @test f.status === :ok
                push!(dx, f.x - x0, f.y - y0)
                push!(pull, (f.x - x0) / sqrt(f.var_x), (f.y - y0) / sqrt(f.var_y))
            end
            @test abs(mean(dx)) < 3 * std(dx) / sqrt(length(dx))
            @test 0.85 < std(pull) < 1.15
        end
        # Moffat
        x0, y0, α, β = 15.3, 14.8, 2.0, 3.0
        img = noise(sup((u, v) -> 20000 * (β - 1) / (π * α^2) * (1 + ((u - x0)^2 + (v - y0)^2) / α^2)^(-β), 30, 30) .+ sky)
        f = fit_psf(img, 15, 15; model=:moffat, fwhm=2.5, gain=gain, rms=σbg)
        @test f.status === :ok && abs(f.x - x0) < 4sqrt(f.var_x) && abs(f.y - y0) < 4sqrt(f.var_y)
        @test abs(f.params[5] - β) < 0.5 && abs(f.flux / 20000 - 1) < 0.05
        # elliptical: σ1 ≥ σ2, angle of the major axis
        x0, y0, σ1, σ2, th = 15.3, 14.6, 1.8, 1.1, 0.6
        img = noise(sup((u, v) -> begin
            a = cos(th) * (u - x0) + sin(th) * (v - y0); b = -sin(th) * (u - x0) + cos(th) * (v - y0)
            30000 / (2π * σ1 * σ2) * exp(-0.5 * ((a / σ1)^2 + (b / σ2)^2)) end, 30, 30) .+ sky)
        f = fit_psf(img, 15, 15; model=:elliptical, gain=gain, rms=σbg)
        @test f.status === :ok && abs(f.params[4] - σ1) < 0.05 && abs(f.params[5] - σ2) < 0.05
        @test abs(f.params[6] - th) < 0.05
        # saturated star: wings fitted
        x0, y0 = 15.37, 15.81
        img = min.(noise([sky + 400000 * gpix(i, j, x0, y0, 1.3) for i in 1:30, j in 1:30]), 30000.0)
        f = fit_psf(img, 15, 16; gain=gain, rms=σbg, saturation=30000.0)
        @test f.saturated && f.status === :ok
        @test abs(f.x - x0) < 0.01 && abs(f.y - y0) < 0.01 && abs(f.flux / 400000 - 1) < 0.01
        # edge
        @test fit_psf(img, 2, 15).status === :edge
        # trail: midpoint, length, angle (rendered from many points along the segment)
        x0, y0, L, θ = 30.4, 29.7, 15.0, 30.0
        m = 300
        ts = [-L / 2 + (k - 0.5) * L / m for k in 1:m]
        img = noise(sup((u, v) -> sum(30000 / m / (2π * 1.44) * exp(-((u - x0 - t * cosd(θ))^2 +
                                     (v - y0 - t * sind(θ))^2) / 2.88) for t in ts), 60, 60; n=5) .+ sky)
        f = fit_trail(img, x0 + 0.7, y0 - 0.5; length=12.0, angle=25.0, fwhm=3.0, gain=gain, rms=σbg)
        @test f.status === :ok
        @test abs(f.x - x0) < 4sqrt(f.var_x) && abs(f.y - y0) < 4sqrt(f.var_y)
        @test abs(f.length - L) < 4f.length_err && abs(f.angle - θ) < 4f.angle_err
        @test abs(f.fwhm - 2.355 * 1.2) < 0.1
        # levmar on a linear problem equals linear least squares
        xs = collect(1.0:20.0); ys = 2 .+ 0.5 .* xs .+ 0.1 .* randn(rng, 20)
        sol = levmar(p -> (ys .- (p[1] .+ p[2] .* xs)) ./ 0.1, [0.0, 0.0])
        A = [ones(20) xs]
        @test sol.p ≈ A \ ys rtol = 1e-6
        @test sol.cov ≈ inv(A' * A) * 0.01 rtol = 1e-4
    end

    @testset "tangent plane" begin
        xi, eta = tangent(10.5, 20.3, 10.0, 20.0)
        @test all(untangent(xi, eta, 10.0, 20.0) .≈ (10.5, 20.3))
        @test all(abs.(tangent(10.0, 20.0, 10.0, 20.0)) .< 1e-9)
        @test xi > 0 && eta > 0                        # east and north positive
        @test untangent(-100.0, 50.0, 0.0, 0.0)[1] > 359.9   # ra wraps into [0, 360)
        @test_throws DomainError tangent(190.0, 0.0, 0.0, 0.0)
        # covariance projection: Jacobian against finite differences
        p = propagate(barnard(), 2020.0; observer=:barycenter)
        ra0, dec0 = p.ra - 0.8, p.dec + 0.5
        J = T._tangent_jacobian(p.ra, p.dec, ra0, dec0)
        h = 1e-3                                      # arcsec
        dra = h / 3600 / cosd(p.dec)
        Jn = hcat(collect(tangent(p.ra + dra, p.dec, ra0, dec0) .- tangent(p.ra - dra, p.dec, ra0, dec0)) ./ 2h,
                  collect(tangent(p.ra, p.dec + h / 3600, ra0, dec0) .- tangent(p.ra, p.dec - h / 3600, ra0, dec0)) ./ 2h)
        @test J ≈ Jn rtol = 1e-6
        tp = tangent(p, ra0, dec0)
        @test tp.cov ≈ J * poscov(p) * J' ./ 1e6
        @test maximum(abs.(T._tangent_jacobian(p.ra, p.dec, p.ra, p.dec) - I)) < 1e-12
    end

    @testset "FITS headers" begin
        h = Dict{String,Any}("RA" => 23.2205071830813, "DEC" => 29.8228481293323, "OBJCTRA" => "01 33 06",
            "OBJCTDEC" => "+29 48 55", "XPIXSZ" => 7.52, "FOCALLEN" => 3250.0, "EXPTIME" => 180.0,
            "DATE-OBS" => "2026-10-12T21:17:34.3815028", "MJD-AVG" => 61325.8882599538,
            "DATE-AVG" => "2026-10-12T21:19:05.6603749", "SITELAT" => 51.1345825195312,
            "SITELONG" => 14.9494171142578, "SITEELEV" => 211.0, "GAIN" => 26, "EGAIN" => 1.0,
            "FILTER" => "Klarglas", "NAXIS1" => 4788, "NAXIS2" => 3194)
        @test all(frame_pointing(h) .≈ (23.2205071830813, 29.8228481293323))
        @test frame_scale(h) ≈ 206.264806 * 7.52 / 3250
        @test frame_time(h) == (DateTime(2026, 10, 12, 21, 19, 5, 660), :date_avg)
        @test frame_gain(h) == 1.0 && frame_gain(h; key="GAIN") == 26.0
        @test frame_saturation(h) === nothing
        s = frame_site(h)
        @test s.lon ≈ 14.9494171142578 && s.lat ≈ 51.1345825195312 && s.height == 211.0
        fi = frame_info(h)
        @test fi.nx == 4788 && fi.filter == "Klarglas" && fi.exptime == 180.0
        # fallbacks
        delete!(h, "DATE-AVG")
        @test frame_time(h)[2] == :mjd_avg
        @test abs(frame_time(h)[1] - DateTime(2026, 10, 12, 21, 19, 5, 660)) <= Millisecond(1)
        delete!(h, "MJD-AVG")
        @test frame_time(h) == (DateTime(2026, 10, 12, 21, 17, 34, 382) + Millisecond(90_000), :date_obs_half_exptime)
        delete!(h, "RA")
        p = frame_pointing(h)
        @test p[1] ≈ 15 * (1 + 33 / 60 + 6 / 3600) && p[2] ≈ 29 + 48 / 60 + 55 / 3600
        @test frame_pointing(Dict("OBJCTRA" => "01 33 06", "OBJCTDEC" => "-00 30 00"))[2] ≈ -0.5
        w = Dict{String,Any}("CTYPE1" => "RA---TAN", "CRVAL1" => -10.0, "CRVAL2" => 5.0, "CD1_1" => -1e-4,
            "CD1_2" => 0.0, "CD2_1" => 0.0, "CD2_2" => 1e-4)
        @test frame_pointing(w) == (350.0, 5.0) && frame_scale(w) ≈ 0.36
        @test frame_time(Dict("DATE-OBS" => "1999-03-01", "TIME-OBS" => "12:00:00", "EXPTIME" => 10)) ==
              (DateTime(1999, 3, 1, 12, 0, 5), :date_obs_half_exptime)
        @test frame_time(Dict("DATE-OBS" => "2020-01-01T00:00:00")) === nothing     # no exposure time
        @test frame_site(Dict("SITELAT" => "+51 08 04.5", "SITELONG" => "014 56 58")).lat ≈ 51 + 8 / 60 + 4.5 / 3600
        @test frame_scale(Dict{String,Any}()) === nothing && frame_pointing(Dict{String,Any}()) === nothing
    end

    @testset "timing corrections and timing check" begin
        tc = TimingCorrection(82.0; sigma=11.0, note="test")
        @test tc.offset == 82.0 && tc.sigma == 11.0 && occursin("+82.000 s", sprint(show, tc))
        @test_throws ArgumentError TimingCorrection(1.0; sigma=-1)
        t = DateTime(2026, 12, 10, 21, 0, 0)
        @test apply_timing(t, tc) == t + Second(82) && apply_timing(t, -0.5) == t - Millisecond(500)
        @test apply_timing(t, nothing) == t && timing_offset(nothing) == 0 && timing_offset(tc) == 82
        h = Dict{String,Any}("DATE-OBS" => "2026-12-10T21:00:00", "EXPTIME" => 120.0, "FILENAME" => "a.fits")
        @test frame_time(h; correction=tc)[1] == t + Second(60 + 82)
        @test frame_time(h; correction=10)[1] == t + Second(70)
        delays = Dict("a.fits" => 49.5)
        @test frame_time(h; correction=hh -> delays[header_value(hh, "FILENAME")])[1] == t + Millisecond(109_500)
        fi = frame_info(h; correction=tc)
        @test fi.time == t + Second(142) && fi.time_correction == 82.0 && frame_info(h).time_correction == 0.0
        @test frame_time_from_mtime(datetime2unix(t) + 123.6, 120.0; latency=3.6) == t + Second(60)
        f = joinpath(mktempdir(), "x"); touch(f)
        @test abs(frame_time_from_mtime(f, 0.0) - Dates.unix2datetime(mtime(f))) <= Millisecond(1)

        # synthetic: 30 positions of an object at 40″/h with header times 75 s too early
        rng = MersenneTwister(7)
        n, dt = 30, 75.0
        v = (-36.0 / 3600, 17.0 / 3600)                       # ″/s
        ra_e = 60.0 .+ (0:n-1) .* (v[1] * 60 / 3600 / cosd(22.0))
        dec_e = 22.0 .+ (0:n-1) .* (v[2] * 60 / 3600)
        ra = ra_e .+ (v[1] * dt .+ 0.2 .* randn(rng, n)) ./ 3600 ./ cosd.(dec_e)
        dec = dec_e .+ (v[2] * dt .+ 0.2 .* randn(rng, n)) ./ 3600
        r = timing_check(ra, dec, ra_e, dec_e, v)
        @test abs(r.dt - dt) < 3 * r.sigma_dt && r.sigma_dt < 10 && r.n == n
        @test abs(r.cross_mean) < 3 * r.cross_sigma && 0.1 < r.cross_rms < 0.3
        @test r.correction isa TimingCorrection && r.correction.offset == r.dt
        @test all(isapprox.(r.along ./ r.speed, r.dt_frame))
        # an outlier is clipped; RA wrap at 0h; given sigma
        ra2 = copy(ra); ra2[5] += 5 / 3600
        @test !timing_check(ra2, dec, ra_e, dec_e, v).used[5]
        rw = timing_check(mod.(ra .- 60, 360), dec, mod.(ra_e .- 60, 360), dec_e, v; sigma=0.2)
        @test rw.dt ≈ r.dt atol = 1e-6
        @test rw.sigma_dt ≈ 0.2 / hypot(v...) / sqrt(n) rtol = 0.5
        # bias and Δt separate with two speeds
        v2 = (2 .* v[1], 2 .* v[2])
        rates = [isodd(i) ? v : v2 for i in 1:n]
        oa = [(isodd(i) ? 1 : 2) * hypot(v...) * dt + 0.3 for i in 1:n]   # along-track O−C, ″
        u = v ./ hypot(v...)
        rb = timing_check(60.0 .+ oa .* u[1] ./ 3600 ./ cosd(22.0), 22.0 .+ oa .* u[2] ./ 3600, fill(60.0, n),
                          fill(22.0, n), rates; fit_bias=true, sigma=0.01)
        @test rb.dt ≈ dt rtol = 1e-3
        @test rb.bias ≈ 0.3 atol = 1e-3
        @test_throws ArgumentError timing_check(ra, dec, ra_e, dec_e, (0.0, 0.0))
        @test_throws DimensionMismatch timing_check(ra, dec[1:end-1], ra_e, dec_e, v)
    end

    @testset "FITS file (FITSIO extension)" begin
        @test_throws ErrorException readfits("nonexistent.fits")   # before `using FITSIO`
        @eval using FITSIO
        file = joinpath(mktempdir(), "t.fits")
        img = Float32.(reshape(1:12, 4, 3))
        FITS(file, "w") do f
            write(f, img; header=FITSHeader(["RA", "DEC"], [12.5, -3.25], ["", ""]))
        end
        a, h = readfits(file)
        @test a == Float64.(img) && size(a) == (4, 3)
        @test frame_pointing(h) == (12.5, -3.25)
    end

    @testset "matching to Gaia" begin
        stars = read_catalog(joinpath(@__DIR__, "data", "gaia_alma_field.tsv"))
        pos = propagate(stars, DateTime(2026, 10, 12, 21, 19, 5); observer=:geocenter)
        ra0, dec0 = 23.2205, 29.8228                  # "header pointing", off the true centre
        nx, ny = 2400, 1600
        function field(scale, θ, flip; seed=1, noise=0.05, keep=0.85, nspur=10, centre=(25.0, -40.0))
            rng = MersenneTwister(seed)
            L = scale .* [cosd(θ) -sind(θ); sind(θ) cosd(θ)] * [(flip ? -1.0 : 1.0) 0.0; 0.0 1.0]
            A = [L collect(centre)]                   # true plate, pixel origin at the image centre
            dets = NamedTuple{(:x, :y, :flux),NTuple{3,Float64}}[]
            truth = Int[]
            for (j, p) in enumerate(pos)
                q = tangent(p.ra, p.dec, ra0, dec0)
                u = L \ (collect(q) .- centre)
                x, y = u[1] + nx / 2, u[2] + ny / 2
                (1 <= x <= nx && 1 <= y <= ny) || continue
                rand(rng) < keep || continue
                push!(dets, (x=x + noise * randn(rng), y=y + noise * randn(rng), flux=10^(-0.4 * (p.phot_g_mean_mag - 20))))
                push!(truth, j)
            end
            for _ in 1:nspur
                push!(dets, (x=nx * rand(rng), y=ny * rand(rng), flux=10^(-0.4 * (12 + 4rand(rng) - 20))))
                push!(truth, 0)
            end
            p = randperm(rng, length(dets))
            dets[p], truth[p], A
        end
        # maximum position difference (pixels) between the fitted and the true plate over the image
        function platediff(m, A)
            d = 0.0
            for x in range(1, nx; length=9), y in range(1, ny; length=7)
                t = A * [x - nx / 2, y - ny / 2, 1]
                d = max(d, hypot((pixel_to_tangent(m, x, y) .- Tuple(t))...) / m.scale)
            end
            d
        end
        for (scale, θ, flip) in ((0.4778, 0.0, false), (0.4778, 37.3, true), (0.31, 201.0, false), (1.2, 290.0, true))
            dets, truth, A = field(scale, θ, flip)
            m = match_gaia(dets, pos, ra0, dec0)
            @test m.method == :triangles
            @test m.flipped == flip
            @test m.scale ≈ scale rtol = 1e-4
            @test mod(m.rotation - θ + 180, 360) - 180 ≈ 0 atol = 0.01
            @test all(truth[i] == j for (i, j) in m.pairs)              # no false pairs
            @test nmatch(m) == count(>(0), truth)                      # all true pairs
            @test platediff(m, A) < 0.15                              # noise 0.05 px, 14–135 stars
            @test m.rms ≈ 0.05 * scale rtol = 0.3
            d0, _, A0 = field(scale, θ, flip; noise=0.0)
            @test platediff(match_gaia(d0, pos, ra0, dec0), A0) < 1e-6    # exact without noise
            # round trips
            x, y = 123.4, 987.6
            @test all(tangent_to_pixel(m, pixel_to_tangent(m, x, y)...) .≈ (x, y))
            @test all(sky_to_pixel(m, pixel_to_sky(m, x, y)...) .≈ (x, y))
        end
        # known scale: voting, and a scale constraint for triangles
        dets, truth, A = field(0.4778, 123.0, true; seed=2)
        mv = match_gaia(dets, pos, ra0, dec0; scale=0.477, method=:vote)
        @test mv.method == :vote && platediff(mv, A) < 0.15 && all(truth[i] == j for (i, j) in mv.pairs)
        mt = match_gaia(dets, pos, ra0, dec0; scale=0.477, method=:triangles)
        @test platediff(mt, A) < 0.15
        @test_throws ErrorException match_gaia(dets, pos, ra0, dec0; scale=0.9, scale_tol=0.05, method=:triangles)
        @test_throws ArgumentError match_gaia(dets, pos, ra0, dec0; method=:vote)
        # sparse field: few stars, many spurious sources
        dets, truth, A = field(0.4778, 75.0, false; seed=3, keep=0.4, nspur=40)
        m = match_gaia(dets, pos, ra0, dec0; scale=0.4778)
        @test platediff(m, A) < 0.15 && all(truth[i] == j for (i, j) in m.pairs)
        # plain (x, y) tuples, brightest first
        dets, truth, A = field(0.4778, 10.0, false; seed=4, nspur=0)
        o = sortperm([d.flux for d in dets]; rev=true)
        m = match_gaia([(d.x, d.y) for d in dets[o]], pos, ra0, dec0)
        @test platediff(m, A) < 0.15
        @test field_radius(nx, ny, 0.4778) ≈ hypot(nx, ny) / 2 * 0.4778 * 1.2 / 3600
        # start from an (imperfect) WCS instead of the candidate search
        dets, truth, A = field(0.4778, 63.0, true; seed=6)
        Lw = A[:, 1:2] * [cosd(0.3) -sind(0.3); sind(0.3) cosd(0.3)] .* 1.004    # 0.3° and 0.4 % off
        crpix = [nx / 2, ny / 2] .- A[:, 1:2] \ A[:, 3]
        w = TanWCS(Tuple(crpix), (ra0, dec0), Lw ./ 3600)
        mw = match_gaia(dets, pos, w)
        @test mw.method == :wcs && platediff(mw, A) < 0.15 && all(truth[i] == j for (i, j) in mw.pairs)
        @test nmatch(mw) == count(>(0), truth)

        # reference selection
        dets, truth, A = field(0.4778, 0.0, false; seed=5, keep=1.0, nspur=0)
        m = match_gaia(dets, pos, ra0, dec0)
        refs = select_reference(m, dets, pos; fwhm=4.0)
        @test 0 < length(refs) < nmatch(m)
        for k in refs
            i, j = m.pairs[k]
            @test pos[j].nparams >= 5 && pos[j].ruwe < 1.4
            @test all(l == i || hypot(dets[l].x - dets[i].x, dets[l].y - dets[i].y) > 12 for l in eachindex(dets))
        end
        @test length(select_reference(m, dets, pos; fwhm=4.0, min_params=2)) >= length(refs)
        @test length(select_reference(m, dets, pos; fwhm=20.0)) < length(refs)
        flagged = [merge(d, (saturated=true,)) for d in dets]
        @test isempty(select_reference(m, flagged, pos; fwhm=4.0))
    end

    @testset "plate reduction" begin
        stars = read_catalog(joinpath(@__DIR__, "data", "gaia_alma_field.tsv"))
        t = DateTime(2026, 10, 12, 21, 19, 5)
        site = Site(14.9494, 51.1346, 211.0)
        pos = propagate(stars, t)
        ra0, dec0 = 23.2205, 29.8228
        nx, ny = 2400, 1600
        # truth: standard coordinates as a function of pixel position and colour; stars get
        # Gaia-error + floor realisations and PSF noise growing with magnitude
        # dcrlaw: R(c) (arcsec per unit tan z, towards the zenith, Lu et al. convention) with the
        # zenith direction per star; zen as in fit_plate
        t2 = DateTime(2026, 10, 12, 19, 0, 0)               # field at z ≈ 50° (DCR tests)
        o0 = observed_place(ra0, dec0, t2, site)
        zen_true = (site.lat, o0.ha, ra0, o0.dec, dec0)
        function makefield(; scale=0.6, θ=20.0, radial=0.0, colorterm=(0.0, 0.0), dcr=0.0, zd=40.0, q=30.0,
                           floor=0.03, seed=1, outliers=Int[], shift=0.6, quartic=0.0, dcrlaw=nothing)
            rng = MersenneTwister(seed)
            L = scale .* [cosd(θ) -sind(θ); sind(θ) cosd(θ)]
            R = hypot(nx, ny) / 2 * scale
            function sky(x, y, c)
                v = L * [x - nx / 2, y - ny / 2]
                v = v .* (1 + radial * sum(abs2, v) / R^2)
                a, b = (x - nx / 2) / (nx / 2), (y - ny / 2) / (nx / 2)
                v = v .+ quartic .* [a^4 - a^2 * b^2, a^3 * b]          # arcsec
                w = v .+ collect(colorterm) .* (c - 1) .+ dcr * (c - 1) * tand(zd) .* [sind(q), cosd(q)] .+ [20.0, -30.0]
                if dcrlaw !== nothing
                    zx, zy = T._zenith_tangent(zen_true, untangent(w[1], w[2], ra0, dec0)...)
                    w = w .- dcrlaw(c) .* [zx, zy]
                end
                w
            end
            function pix(xi, eta, c)
                p = L \ ([xi, eta] .- [20.0, -30.0]) .+ [nx / 2, ny / 2]
                for _ in 1:20
                    J = hcat((sky(p[1] + 0.01, p[2], c) .- sky(p[1] - 0.01, p[2], c)) ./ 0.02,
                             (sky(p[1], p[2] + 0.01, c) .- sky(p[1], p[2] - 0.01, c)) ./ 0.02)
                    p .-= J \ (sky(p..., c) .- [xi, eta])
                end
                p
            end
            dets = NamedTuple[]
            for s in pos
                tp = tangent(s, ra0, dec0)
                c = isfinite(s.bp_rp) ? s.bp_rp : 1.0
                g = cholesky(Symmetric(tp.cov + floor^2 * I + 1e-12I)).L * randn(rng, 2)
                p = pix(tp.xi + g[1], tp.eta + g[2], c)
                (1 <= p[1] <= nx && 1 <= p[2] <= ny) || continue
                σp = 0.02 + 0.13 * 10^(0.2 * (s.phot_g_mean_mag - 16))
                push!(dets, (x=p[1] + σp * randn(rng), y=p[2] + σp * randn(rng),
                             flux=10^(-0.4 * (s.phot_g_mean_mag - 20)), var_x=σp^2, cov_xy=0.0, var_y=σp^2,
                             fwhm=4.0, status=:ok, saturated=false, edge=false))
            end
            for k in outliers
                dets[k] = merge(dets[k], (x=dets[k].x + shift,))
            end
            dets, sky
        end
        sel(sol) = (sol.base, sol.terms)

        dets, sky = makefield()
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos)
        @test sel(sol) == (:linear, Symbol[])
        @test length(sol.comparison) == 3
        @test 0.015 < sol.floor < 0.045
        @test 0.7 < sol.chi2 / sol.dof < 1.3
        @test length(sol.refs) + length(sol.rejected) == length(select_reference(m, dets, pos; fwhm=4.0))
        @test all(isfinite, sol.residuals) && size(sol.residuals, 1) == length(sol.refs)
        @test length(plate_residuals(sol)) == length(sol.refs)
        @test isfinite(sol.zeropoint) && abs(sol.zeropoint - 20) < 0.01   # flux = 10^(−0.4 (G − 20))
        # fixed floor; refs given explicitly
        sol2 = fit_plate(m, dets, pos; floor=0.03, refs=sol.refs)
        @test sol2.floor == 0.03 && sel(sol2) == (:linear, Symbol[])
        @test_throws ArgumentError fit_plate(m, dets, pos; floor=:ml)
        @test_throws ArgumentError fit_plate(m, dets, pos; terms=(:dcr,))           # needs time and site
        @test_throws ArgumentError fit_plate(m, dets, pos; models=(:sextic,))
        # failed PSF fits (NaN positions) among the sources: no error, never references
        bad = first.(m.pairs[1:7])
        detsnan = [k in bad ? merge(dets[k], (x=NaN, y=NaN, status=:failed)) : dets[k] for k in eachindex(dets)]
        soln = fit_plate(m, detsnan, pos)
        @test !any(k -> first(m.pairs[k]) in bad, soln.refs)
        @test sel(soln) == sel(sol) && length(soln.refs) >= length(sol.refs) - 7 - 3
        @test maximum(abs.(soln.coef[1:3] .- sol.coef[1:3])) < 0.05
        @test !any(k -> first(m.pairs[k]) in bad, select_reference(m, detsnan, pos; fwhm=4.0))

        # radial distortion: linear+radial or cubic selected
        dets, sky = makefield(radial=2e-3)
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos; terms=(:radial,), radial_center=(nx / 2, ny / 2))
        @test sel(sol) == (:linear, [:radial])
        k = sol.coef[findfirst(==("radial k"), sol.names)]
        ktrue = 2e-3 * (sol.radius / (hypot(nx, ny) / 2 * 0.6))^2      # normalised to R = sol.radius
        @test abs(k - ktrue) < 4 * sqrt(sol.cov[end, end])
        @test sel(fit_plate(m, dets, pos)) == (:cubic, Symbol[])
        # cubic+radial is singular (the radial term is a cubic polynomial): never a candidate
        solr = fit_plate(m, dets, pos; models=(:linear, :quadratic, :cubic, :quartic), terms=(:radial, :mag))
        @test !any(c -> :radial in c.terms && T._degree(c.base) >= 3, solr.comparison)
        @test all(>(0), eigvals(Symmetric(solr.cov)))
        @test_throws ArgumentError fit_plate(m, dets, pos; models=(:cubic,), terms=(:radial,), select_terms=false)

        # higher polynomial degrees: names, number of constants, quartic distortion selected
        @test T._monomial_names(4)[11:15] == ["u⁴", "u³v", "u²v²", "uv³", "v⁴"]
        @test [T._nbase(T._base_symbol(d)) for d in 1:5] == [3, 6, 10, 15, 21]
        @test_throws ArgumentError T._base_symbol(6)
        dets, sky = makefield(quartic=1.5)        # 1.5″ at the corners; ~75 refs (BIC needs a clear signal)
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos; models=1:5)
        @test sel(sol) == (:quartic, Symbol[]) && length(sol.coef) == 30
        @test 0.015 < sol.floor < 0.045
        @test sel(fit_plate(m, dets, pos)) != (:quartic, Symbol[])    # default models stop at cubic
        @test sel(fit_plate(m, dets, pos; models=(:linear, :quartic, 5))) == (:quartic, Symbol[])

        # colour term, and DCR along the real zenith direction
        dets, sky = makefield(colorterm=(0.05, -0.03))
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos; terms=(:color,))
        @test sel(sol) == (:linear, [:color])
        ic = findfirst(==("xi:color"), sol.names)
        @test all(abs.(sol.coef[ic:ic+1] .- [0.05, -0.03]) .< 4 .* sqrt.(diag(sol.cov)[ic:ic+1]))
        rc, dc = pixel_to_sky(m, m.x0, m.y0)
        o = observed_place(rc, dc, t, site)
        qpa = rad2deg(ERFA.hd2pa(deg2rad(o.ha), deg2rad(o.dec), deg2rad(site.lat)))
        dets, sky = makefield(dcr=0.15, zd=o.zd, q=qpa)
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos; terms=(:dcr,), time=t, site=site)
        @test sel(sol) == (:linear, [:dcr])
        @test abs(sol.zd - o.zd) < 0.1 && abs(sol.q - qpa) < 0.5
        @test abs(sol.coef[end] - 0.15) < 4 * sqrt(sol.cov[end, end])
        # geometry: parallactic angle has the sign of the hour angle; zd from the spherical triangle
        @test sign(qpa) == sign(mod(o.ha + 180, 360) - 180)
        @test cosd(o.zd) ≈ sind(site.lat) * sind(o.dec) + cosd(site.lat) * cosd(o.dec) * cosd(o.ha) atol = 1e-6

        # DCR with a calibrated law (clear filter, Lu et al. 2025), per-star zenith direction
        cal = DCRCalibration([-0.1893, 0.0215]; sigma=0.1, label="test")
        @test cal(1.0) ≈ -0.1678 && cal(0.0) == 0.0
        @test DCRCalibration([-0.2]; cut=1.5)(3.0) ≈ -0.3
        @test occursin("cut=1.5", sprint(show, DCRCalibration([-0.2]; cut=1.5)))
        zt = T._zenith_tangent(zen_true, ra0, dec0)
        @test hypot(zt...) ≈ tand(o0.zd) rtol = 1e-6
        @test atand(zt[1], zt[2]) ≈ rad2deg(ERFA.hd2pa(deg2rad(o0.ha), deg2rad(o0.dec), deg2rad(site.lat))) atol = 1e-6
        @test T._zenith_tangent((NaN, NaN, NaN, NaN, NaN), ra0, dec0) == (0.0, 0.0)
        dets, sky = makefield(dcrlaw=c -> 1.15 * cal(c), floor=0.01)    # 15 % stronger than calibrated
        m = match_gaia(dets, pos, ra0, dec0)
        solp = fit_plate(m, dets, pos; time=t2, site=site, dcr=cal)              # :prior, :dcr implied
        @test :dcr in solp.terms && solp.names[end] == "dcr scale" && solp.dcr === cal
        @test all(:dcr in c.terms for c in solp.comparison)                   # part of every candidate
        @test abs(solp.coef[end] - 1.15) < 4 * sqrt(solp.cov[end, end])
        @test sqrt(solp.cov[end, end]) < 0.09                                 # data narrow the prior (0.1)
        stight = fit_plate(m, dets, pos; time=t2, site=site, dcr=DCRCalibration(cal.coeffs; sigma=0.005))
        @test abs(stight.coef[end] - 1) < 0.02                                # a tight prior holds the scale
        @test abs(solp.zd - o0.zd) < 0.1
        solf = fit_plate(m, dets, pos; time=t2, site=site, dcr=cal, dcr_mode=:fixed)
        @test :dcr in solf.terms && !any(startswith("dcr"), solf.names)
        @test length(solf.coef) == length(solf.names)
        solx = fit_plate(m, dets, pos; time=t2, site=site, dcr=DCRCalibration(1.15 .* cal.coeffs), dcr_mode=:fixed)
        @test solx.chi2 < solf.chi2                                           # the right law fits better
        @test 0.7 < solx.chi2 / solx.dof < 1.3
        sol2 = fit_plate(m, dets, pos; time=t2, site=site, terms=(:dcr,), dcr_degree=2, select_terms=false)
        @test sol2.names[end-1:end] == ["dcr", "dcr²"] && sol2.color_ref == SOLAR_BP_RP
        d1 = 1.15 * (0.1893 - 2 * 0.0215 * SOLAR_BP_RP)                        # −R(c) about c_ref
        @test abs(sol2.coef[end-1] - d1) < 4 * sqrt(sol2.cov[end-1, end-1])
        @test abs(sol2.coef[end] + 1.15 * 0.0215) < 4 * sqrt(sol2.cov[end, end])
        @test fit_plate(m, dets, pos; time=t2, site=site, terms=(:color,), color_ref=:median).color_ref != SOLAR_BP_RP
        @test_throws ArgumentError fit_plate(m, dets, pos; time=t2, site=site, dcr=cal, dcr_mode=:bad)
        @test_throws ArgumentError fit_plate(m, dets, pos; time=t2, site=site, terms=(:dcr,), dcr_degree=3)
        @test_throws ArgumentError fit_plate(m, dets, pos; time=t2, site=site, dcr=DCRCalibration([-0.2]; sigma=0))
        @test_throws ArgumentError fit_plate(m, dets, pos; dcr=cal)                      # needs time and site
        # target: a red asteroid reduced with the solar colour is biased along the zenith direction;
        # sigma_color adds variance along that direction
        xt, yt = 1300.0, 700.0
        ctrue = 1.3
        truth = sky(xt, yt, ctrue)
        rt = solve_target(solp, xt, yt; color=ctrue)
        e = [rt.xi, rt.eta] .- truth
        @test e' * (rt.cov_tangent \ e) < 13.8                                 # χ²(2) 99.9 %
        rs = solve_target(solp, xt, yt)                                       # solar colour
        zx, zy = T._zenith_tangent(solp.zenith, rt.ra, rt.dec)
        shift = solp.coef[end] * (cal(ctrue) - cal(SOLAR_BP_RP)) .* [zx, zy]   # = −(−R) difference
        @test [rs.xi - rt.xi, rs.eta - rt.eta] ≈ shift rtol = 1e-3
        @test hypot(shift...) > 0.05
        rc = solve_target(solp, xt, yt; color=ctrue, sigma_color=0.2)
        jc = -solp.coef[end] * (cal.coeffs[1] + 2cal.coeffs[2] * ctrue) .* [zx, zy]
        @test rc.cov_tangent - rt.cov_tangent ≈ 0.04 .* (jc * jc') rtol = 1e-4
        @test rc.ra == rt.ra
        rf = solve_target(solf, xt, yt; color=ctrue)                          # fixed law: offset applied
        @test abs(rf.xi - rt.xi) < 0.1 && abs(rf.eta - rt.eta) < 0.1
        # without colour terms sigma_color changes nothing
        s0 = fit_plate(m, dets, pos; models=(:linear,))
        @test solve_target(s0, 800.0, 500.0; sigma_color=0.3).cov ≈ solve_target(s0, 800.0, 500.0).cov

        # outliers are rejected
        dets, sky = makefield(outliers=[5, 17, 33], shift=0.8)
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos)
        bad = [findfirst(==(k), first.(m.pairs)) for k in (5, 17, 33)]
        @test all(in(sol.rejected), filter(!isnothing, bad))
        @test length(sol.rejected) <= 4

        # target: PSF fit method, ADES fields, Monte Carlo coverage of the covariance
        dets, sky = makefield(seed=2)
        m = match_gaia(dets, pos, ra0, dec0)
        sol = fit_plate(m, dets, pos)
        ft = PSFFit(800.0, 500.0, 0.0025, 0.0, 0.0025, 1e4, 100.0, 0.0, 4.0, :gaussian, zeros(5), 1.0, 100, false, :ok)
        r = solve_target(sol, ft)
        @test r.rmsRA > sol.floor && r.rmsDec > sol.floor && abs(r.rmsCorr) < 1
        @test all(untangent(r.xi, r.eta, ra0, dec0) .≈ (r.ra, r.dec))
        @test r.cov ≈ r.cov_tangent rtol = 1e-3          # tangent point close to the target
        # timing uncertainty of a moving target: variance added along the motion only
        rt = solve_target(sol, ft; rate=(0.009, 0.0), sigma_time=5.0)
        @test rt.rmsRA^2 ≈ r.rmsRA^2 + (0.045)^2 rtol = 1e-3
        @test rt.rmsDec ≈ r.rmsDec rtol = 1e-3
        @test rt.ra == r.ra
        @test_throws ArgumentError solve_target(sol, ft; sigma_time=1.0)
        d2 = Float64[]
        for seed in 1:60
            dets, sky = makefield(; seed=100 + seed, radial=1e-3)
            m = match_gaia(dets, pos, ra0, dec0)
            sol = fit_plate(m, dets, pos; terms=(:radial,), radial_center=(nx / 2, ny / 2))
            rng = MersenneTwister(seed)
            xt, yt = 150.0, 1450.0
            truth = sky(xt, yt, SOLAR_BP_RP) .+ 0.03 .* randn(rng, 2)
            r = solve_target(sol, xt + 0.05randn(rng), yt + 0.05randn(rng); pixcov=0.0025 * I(2))
            e = [r.xi, r.eta] .- truth
            push!(d2, e' * (r.cov_tangent \ e))
        end
        @test 1.5 < mean(d2) < 2.6                       # χ²(2): mean 2

        # pixel ↔ sky with a fitted plate, and frame-to-frame pixel maps
        dets1, sky1 = makefield(; seed=7, radial=1e-3)
        m1 = match_gaia(dets1, pos, ra0, dec0)
        s1 = fit_plate(m1, dets1, pos; terms=(:radial,), radial_center=(nx / 2, ny / 2))
        dets2, sky2 = makefield(; seed=8, radial=1e-3, θ=20.7, scale=0.602)
        m2 = match_gaia(dets2, pos, ra0, dec0)
        s2 = fit_plate(m2, dets2, pos; terms=(:radial,), radial_center=(nx / 2, ny / 2))
        for (x, y) in ((1.0, 1.0), (1200.0, 800.0), (2400.0, 1600.0), (310.5, 1422.25))
            r = solve_target(s1, x, y)
            @test all(pixel_to_tangent(s1, x, y) .≈ (r.xi, r.eta))
            @test all(pixel_to_sky(s1, x, y) .≈ (r.ra, r.dec))
            @test hypot((pixel_to_tangent(s1, x, y) .- sky1(x, y, SOLAR_BP_RP))...) < 0.05      # arcsec
            @test all(abs.(sky_to_pixel(s1, pixel_to_sky(s1, x, y)...) .- (x, y)) .< 1e-6)
            @test all(abs.(tangent_to_pixel(s1, pixel_to_tangent(s1, x, y)...) .- (x, y)) .< 1e-6)
        end
        pm = pixel_map(s1, s2, (nx, ny))
        @test pm isa PixelMap && pm.degree == 3 && pm.size == (nx, ny)
        @test pm.maxerr < 0.02 && pm.rms <= pm.maxerr
        @test pixel_map(s1, s2, (nx, ny); degree=5).maxerr < pm.maxerr < pixel_map(s1, s2, (nx, ny); degree=1).maxerr
        for (x, y) in ((1.0, 1.0), (1200.0, 800.0), (2400.0, 1600.0), (2000.0, 100.0))
            @test hypot((pm(x, y) .- sky_to_pixel(s2, pixel_to_sky(s1, x, y)...))...) < 0.05
            @test hypot((sky2(pm(x, y)..., SOLAR_BP_RP) .- sky1(x, y, SOLAR_BP_RP))...) < 0.1  # truth, arcsec
        end
        id = pixel_map(s1, s1, (nx, ny))
        @test id.maxerr < 1e-6 && all(abs.(id(17.0, 1501.0) .- (17.0, 1501.0)) .< 1e-6)
        pa = pixel_map(m1, s2, (nx, ny); degree=1)        # affine match to fitted plate, mixed types
        @test hypot((pa(1200.0, 800.0) .- pm(1200.0, 800.0))...) < 1.0
        w = TanWCS([m1.x0, m1.y0] .- m1.affine[:, 1:2] \ m1.affine[:, 3], [m1.ra0, m1.dec0],
                   m1.affine[:, 1:2] ./ 3600)
        @test hypot((pixel_map(w, m1, (nx, ny); degree=1)(500.0, 600.0) .- (500.0, 600.0))...) < 1e-3
        @test_throws ArgumentError pixel_map(s1, s2, (nx, ny); degree=6)
        @test_throws ArgumentError pixel_map(s1, s2, (nx, ny); degree=5, grid=(4, 4))
        @test occursin("PixelMap", sprint(show, pm))
    end

    @testset "ADES output" begin
        tgt = (ra=23.27874432, dec=29.81649812, rmsRA=0.0153, rmsDec=0.0148, rmsCorr=-0.00012)
        t = DateTime(2026, 10, 12, 20, 27, 21, 635)
        r = ades_record(tgt, t; permID="390", stn="XXX", mode="CMO", mag=14.03, exp=180.0, rmsTime=5.0,
                        remarks="test")
        @test r[:obsTime] == "2026-10-12T20:27:21.64Z"          # rounded
        @test r[:ra] == "23.2787443" && r[:dec] == "+29.8164981"         # 7 decimals for σ ≈ 0.015″
        @test r[:rmsRA] == "0.015" && r[:rmsDec] == "0.015" && r[:rmsCorr] == "0.000"
        @test r[:astCat] == "Gaia3" && r[:band] == "G" && r[:photCat] == "Gaia3" && r[:mag] == "14.03"
        @test r[:rmsTime] == "5.0" && r[:exp] == "180.0" && !haskey(r, :rmsFit)
        @test first.(r.fields)[1:3] == [:permID, :mode, :stn]
        @test ades_record(tgt, t; trkSub="T1", stn="XXX", time_digits=0)[:obsTime] == "2026-10-12T20:27:22Z"
        @test ades_record(tgt, DateTime(2026, 12, 31, 23, 59, 59, 996); trkSub="T1", stn="XXX")[:obsTime] ==
              "2027-01-01T00:00:00.00Z"                                   # rounding carries over
        @test ades_record(tgt, t; trkSub="T1", stn="XXX", time_digits=4)[:obsTime] == "2026-10-12T20:27:21.6350Z"
        @test ades_record((; tgt..., rmsRA=0.5, rmsDec=0.5), t; trkSub="T1", stn="XXX")[:ra] == "23.27874"
        @test ades_record((; tgt..., dec=-0.5), t; trkSub="T1", stn="XXX", radec_digits=6)[:dec] == "-0.500000"
        @test_throws ArgumentError ades_record(tgt, t; stn="XXX")
        @test T._deg_digits(0.015) == 7 && T._deg_digits(0.002) == 8 && T._deg_digits(NaN) == 7
        ctx = ["observatory" => ["mpcCode" => "XXX"], "submitter" => ["name" => "A. Observer"],
               "measurers" => ["name" => "A. Observer"],
               "telescope" => ["design" => "Reflector", "aperture" => "0.41", "detector" => "CMO"]]
        @test_throws ErrorException write_astrometry("x.psv", [r]; context=ctx)   # before `using ADES`
        @eval using ADES
        d = ades_data([r, ades_record(tgt, t + Minute(3); permID="390", stn="XXX", mode="CMO")]; context=ctx)
        @test isempty(ADES.validate(d)) && length(ADES.observations(d)) == 2
        dir = mktempdir()
        for f in ("a.psv", "a.xml", "a.obs")
            @test isempty(write_astrometry(joinpath(dir, f), [r]; context=ctx))
        end
        back = ADES.observations(ADES.read_ades(joinpath(dir, "a.psv")))
        @test only(back).ra == 23.2787443 && only(back).rmsCorr == 0.0 && ADES.rawvalue(only(back), :dec) == "+29.8164981"
        @test only(ADES.observations(ADES.read_ades(joinpath(dir, "a.xml")))).permID == "390"
        line = last(readlines(joinpath(dir, "a.obs")))
        @test length(line) == 80 && startswith(line, "00390") && endswith(line, "XXX")
        @test_throws ArgumentError write_astrometry(joinpath(dir, "a.dat"), [r]; context=ctx)
        # missing context entries are reported, the file is still written
        probs = @test_logs (:warn,) match_mode=:any write_astrometry(joinpath(dir, "b.psv"), [r];
                                                                   context=["observatory" => ["mpcCode" => "XXX"]])
        @test !isempty(probs) && isfile(joinpath(dir, "b.psv"))
    end

    @testset "WCS and blind solvers" begin
        cd0 = [-1.3e-4 2.0e-6; 1.9e-6 1.3e-4]                      # degrees/px, flipped
        a = zeros(4, 4); b = zeros(4, 4)
        a[3, 1] = 2e-6; a[2, 2] = -1e-6; a[1, 4] = 3e-9; b[1, 3] = 1.5e-6; b[4, 1] = -2e-9
        w = TanWCS((1024.5, 768.5), (150.1, 2.3), cd0, a, b, zeros(0, 0), zeros(0, 0))
        @test wcs_scale(w) ≈ sqrt(abs(det(cd0))) * 3600
        for (x, y) in ((1024.5, 768.5), (10.0, 20.0), (2000.0, 1500.0))
            @test all(isapprox.(wcs_sky_to_pixel(w, wcs_pixel_to_sky(w, x, y)...), (x, y); atol=1e-6))
        end
        @test all(wcs_pixel_to_sky(w, 1024.5, 768.5) .≈ (150.1, 2.3))
        # SIP: u + Σ a uᵖvᑫ applied before CD
        u, v = 300.0, -200.0
        uu = u + 2e-6u^2 - 1e-6u * v + 3e-9v^3
        vv = v + 1.5e-6v^2 - 2e-9u^3
        xi, eta = cd0 * [uu, vv] .* 3600
        @test all(wcs_pixel_to_sky(w, 1024.5 + u, 768.5 + v) .≈ untangent(xi, eta, 150.1, 2.3))
        # header-only FITS file round trip, the way astrometry.net writes it
        cards = Any["CTYPE1" => "RA---TAN-SIP", "CTYPE2" => "DEC--TAN-SIP", "CRPIX1" => 1024.5, "CRPIX2" => 768.5,
                    "CRVAL1" => 150.1, "CRVAL2" => 2.3, "CD1_1" => cd0[1, 1], "CD1_2" => cd0[1, 2],
                    "CD2_1" => cd0[2, 1], "CD2_2" => cd0[2, 2], "A_ORDER" => 3, "A_2_0" => 2e-6, "A_1_1" => -1e-6,
                    "A_0_3" => 3e-9, "B_ORDER" => 3, "B_0_2" => 1.5e-6, "B_3_0" => -2e-9, "IMAGEW" => 2048,
                    "COMMENT1" => "it's a test", "LOGIC" => true]
        dir = mktempdir()
        f = T._write_header_file(joinpath(dir, "t.wcs"), cards)
        @test filesize(f) % 2880 == 0
        h = read_header_file(f)
        @test h["IMAGEW"] == 2048 && h["CTYPE1"] == "RA---TAN-SIP" && h["COMMENT1"] == "it's a test" && h["LOGIC"] === true
        w2 = read_wcs(h)
        @test w2.cd == cd0 && w2.a == a && w2.b == b && w2.crpix == w.crpix
        @test all(wcs_pixel_to_sky(w2, 100.0, 1700.0) .≈ wcs_pixel_to_sky(w, 100.0, 1700.0))
        @test read_wcs(Dict("CTYPE1" => "RA---ZEA", "CTYPE2" => "DEC--ZEA")) === nothing
        wr = read_wcs(Dict{String,Any}("CTYPE1" => "RA---TAN", "CTYPE2" => "DEC--TAN", "CRPIX1" => 1, "CRPIX2" => 1,
                                       "CRVAL1" => 10.0, "CRVAL2" => 20.0, "CDELT1" => -1e-4, "CDELT2" => 1e-4, "CROTA2" => 30.0))
        @test wr.cd ≈ [-1e-4*cosd(30) -1e-4*sind(30); -1e-4*sind(30) 1e-4*cosd(30)]

        # solve_field with a mock program: records its arguments and writes the .wcs file
        mock = joinpath(dir, "solve-field-mock")
        write(mock, """
        #!/bin/sh
        echo "\$@" > "$dir/args.txt"
        out=""; prev=""
        for a in "\$@"; do [ "\$prev" = "--dir" ] && out="\$a"; prev="\$a"; done
        img="\$(basename "\$prev")"
        [ "\$img" = "nosolve.fits" ] && exit 1
        cp "$f" "\$out/\${img%.*}.wcs"
        """)
        chmod(mock, 0o755)
        img = joinpath(dir, "frame.fits"); write(img, "dummy")
        ws = solve_field(img; program=mock, scale=0.48, ra=150.0, dec=2.0, radius=1.0, downsample=2)
        @test ws isa TanWCS && ws.cd == cd0
        args = read(joinpath(dir, "args.txt"), String)
        @test occursin("--scale-low 0.432", args) && occursin("--ra 150.0 --dec 2.0 --radius 1.0", args) &&
              occursin("--downsample 2", args) && occursin("--tweak-order 2", args)
        bad = joinpath(dir, "nosolve.fits"); write(bad, "dummy")
        @test (@test_logs (:warn,) solve_field(bad; program=mock)) === nothing
        @test_throws ErrorException solve_field(img; program="no-such-solver-xyz")

        # nova.astrometry.net client with a fake HTTP layer
        @test_throws ErrorException nova_solve(img; apikey="k")              # before `using JSON`
        @eval using JSON
        calls = String[]
        bodies = Dict{String,Any}()
        njob = Ref(0)
        function fake(url; method="GET", body=nothing, headers=Pair{String,String}[], timeout=300)
            push!(calls, url)
            body === nothing || (bodies[url] = body isa AbstractString ? body : String(copy(body)))
            endswith(url, "/api/login") && return """{"status": "success", "session": "S123"}"""
            endswith(url, "/api/upload") && return """{"status": "success", "subid": 77}"""
            endswith(url, "/api/submissions/77") && return (njob[] += 1) < 2 ? """{"jobs": []}""" : """{"jobs": [null, 4242]}"""
            endswith(url, "/api/jobs/4242") && return """{"status": "success"}"""
            endswith(url, "/wcs_file/4242") && return read(f, String)
            error("unexpected URL $url")
        end
        wn = nova_solve(img; apikey="my key", scale=0.48, ra=150.0, dec=2.0, radius=1.0, http=fake, sleep_fn=_ -> nothing,
                        url="https://example.invalid")
        @test wn isa TanWCS && wn.cd == cd0
        @test occursin("my%20key", bodies["https://example.invalid/api/login"])
        up = bodies["https://example.invalid/api/upload"]
        @test occursin("\"session\":\"S123\"", up) && occursin("filename=\"frame.fits\"", up) &&
              occursin("\"publicly_visible\":\"n\"", up) && occursin("scale_lower", up) && occursin("dummy", up)
        @test count(endswith("/api/submissions/77"), calls) == 2
        failing(url; kw...) = endswith(url, "/api/jobs/4242") ? """{"status": "failure"}""" : fake(url; kw...)
        njob[] = 5
        @test nova_solve(img; apikey="k", http=failing, sleep_fn=_ -> nothing, url="https://example.invalid") === nothing
        @test_throws ArgumentError nova_solve(img; apikey="", http=fake)
    end

    if get(ENV, "TYCHO_NETWORK_TESTS", "false") == "true"
        @testset "network: Gaia services agree" begin
            dir = mktempdir()
            a = gaia_query(56.75, 24.12, 0.1; maglim=15, service=:esa, cachedir=dir, cache=false)
            v = gaia_query(56.75, 24.12, 0.1; maglim=15, service=:vizier, cachedir=dir, cache=false)
            @test length(a) == length(v) > 10
            d = Dict(s.source_id => s for s in v)
            @test all(abs(s.ra - d[s.source_id].ra) < 1e-9 for s in a)
            @test_throws T.TooManyRows gaia_query(280.0, -10.0, 0.3; service=:esa, maxrows=1000, cache=false)
        end
        @testset "network: Gaia DR4 (ESA, ARI)" begin
            dir = mktempdir()
            e = gaia_query(20.18, 36.79, 0.04; release=:DR4, service=:esa, cachedir=dir, cache=false)
            @test length(e) >= 20 && all(s -> s.ref_epoch == 2017.5, e)
            @test any(s -> nparams(s) == 6, e)
            a = try
                gaia_query(20.18, 36.79, 0.04; release=:DR4, service=:ari, cachedir=dir, cache=false)
            catch err
                @warn "ARI DR4 query failed (service busy?)" err
                nothing
            end
            if a !== nothing
                @test Set(s.source_id for s in a) == Set(s.source_id for s in e)
                d = Dict(s.source_id => s for s in e)
                @test all(s.params_solved == d[s.source_id].params_solved for s in a)
            end
        end
    end
end
