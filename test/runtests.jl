using Tycho
using Test
using Dates
using LinearAlgebra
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
        μr = s.radial_velocity * s.parallax / T.AV
        @test C[1, 6] ≈ C[1, 3] * μr / s.parallax
        @test C[6, 6] ≈ (μr / s.parallax)^2 * C[3, 3] + (s.parallax * 0.2 / T.AV)^2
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
            dα, dδ = masdiff((ra=rad2deg(r[1]), dec=rad2deg(r[2])), a, a.dec)
            @test abs(dα) < 1e-5 && abs(dδ) < 1e-5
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
    end

    if get(ENV, "TYCHO_NETWORK_TESTS", "false") == "true"
        @testset "network: Gaia services agree" begin
            dir = mktempdir()
            a = gaia_query(56.75, 24.12, 0.1; maglim=15, service=:ari, cachedir=dir, cache=false)
            v = gaia_query(56.75, 24.12, 0.1; maglim=15, service=:vizier, cachedir=dir, cache=false)
            @test length(a) == length(v) > 10
            d = Dict(s.source_id => s for s in v)
            @test all(abs(s.ra - d[s.source_id].ra) < 1e-9 for s in a)
            @test_throws T.TooManyRows gaia_query(280.0, -10.0, 0.3; service=:ari, maxrows=1000, cache=false)
        end
    end
end
