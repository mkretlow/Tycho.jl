# Observed places through ERFA (IAU 2006/2000A, SOFA algorithms): star → observed azimuth, zenith
# distance, hour angle, declination and right ascension including light deflection, annual and diurnal
# aberration, diurnal parallax and refraction; and the inverse to ICRS astrometric places (the
# frame of MPC/ADES astrometry). Used for rigorous refraction / DCR handling in the plate reduction.

"""
    Site(lon, lat, height)

Observing site: geodetic east longitude and latitude in degrees (WGS84), height above the
ellipsoid in metres.
"""
struct Site
    lon::Float64
    lat::Float64
    height::Float64
end

"""
    Atmosphere(; pressure=NaN, temperature=10.0, humidity=0.5, wavelength=0.55)

Conditions for refraction: pressure in hPa (`NaN`: standard pressure for the site height,
1013.25 exp(−h / (29.3 T)), as recommended for ERFA), temperature in °C, relative humidity
0…1, effective wavelength in µm. `Atmosphere(pressure=0)` switches refraction off.
"""
Base.@kwdef struct Atmosphere
    pressure::Float64 = NaN
    temperature::Float64 = 10.0
    humidity::Float64 = 0.5
    wavelength::Float64 = 0.55
end

function _pressure(a::Atmosphere, site::Site)
    isnan(a.pressure) || return a.pressure
    tsl = a.temperature + 273.15 + 0.0065 * site.height          # approximate sea-level temperature
    1013.25 * exp(-site.height / (29.3 * tsl))
end

_eop(dut1, xp, yp) = (Float64(dut1), deg2rad(xp / 3600), deg2rad(yp / 3600))

"""
    observed_place(star::GaiaStar, t::DateTime, site::Site; atmosphere=Atmosphere(), dut1=0.0,
                   xp=0.0, yp=0.0, pm_prior=10.0) -> (; az, zd, ha, dec, ra)

Observed place of a Gaia star at UTC `t` for `site` (ERFA `atco13`): azimuth (from north through
east), zenith distance, hour angle, declination and right ascension (CIO-based), all in degrees.
The star is first propagated to `t` by [`propagate_astrometry`](@ref) (barycentric), its parallax is
applied by ERFA. `dut1` = UT1 − UTC in s and polar motion `xp`, `yp` in arcsec (IERS values; the
defaults 0 affect hour angle and azimuth at the 1″ level, differential effects in a field far less).
"""
function observed_place(s::GaiaStar, t::DateTime, site::Site; atmosphere::Atmosphere=Atmosphere(),
                        dut1::Real=0.0, xp::Real=0.0, yp::Real=0.0, pm_prior::Real=10.0)
    a = _propagate(s, julian_epoch(t), nothing, pm_prior)
    px = _has_5p(s) ? max(a.parallax, 0.0) / 1000 : 0.0          # arcsec; ERFA needs ϖ ≥ 0
    _atco13(deg2rad(a.ra), deg2rad(a.dec), px, t, site, atmosphere, dut1, xp, yp)
end

"""
    observed_place(ra, dec, t::DateTime, site::Site; parallax=0.0, kw...) -> (; az, zd, ha, dec, ra)

Observed place of the ICRS barycentric direction (`ra`, `dec`) in degrees at `t`, with parallax in
mas; keywords as for the `GaiaStar` method.
"""
function observed_place(ra::Real, dec::Real, t::DateTime, site::Site; parallax::Real=0.0,
                        atmosphere::Atmosphere=Atmosphere(), dut1::Real=0.0, xp::Real=0.0, yp::Real=0.0)
    _atco13(deg2rad(ra), deg2rad(dec), max(parallax, 0.0) / 1000, t, site, atmosphere, dut1, xp, yp)
end

function _atco13(rc, dc, px, t, site, atm, dut1, xp, yp)
    u1, u2 = utc_jd(t)
    d, x, y = _eop(dut1, xp, yp)
    aob, zob, hob, dob, rob, _ = ERFA.atco13(rc, dc, 0.0, 0.0, px, 0.0, u1, u2, d,
                                             deg2rad(site.lon), deg2rad(site.lat), site.height, x, y,
                                             _pressure(atm, site), atm.temperature, atm.humidity, atm.wavelength)
    (; az=rad2deg(aob), zd=rad2deg(zob), ha=rad2deg(hob), dec=rad2deg(dob), ra=rad2deg(rob))
end

"""
    astrometric_place(az, zd, t::DateTime, site::Site; atmosphere=Atmosphere(), dut1=0.0,
                      xp=0.0, yp=0.0) -> (; ra, dec)

ICRS astrometric right ascension and declination (degrees, topocentric viewpoint) of an observed
azimuth and zenith distance (degrees) at UTC `t` (ERFA `atoc13`): the inverse of
[`observed_place`](@ref), removing refraction, aberration and light deflection. This is the
frame of MPC/ADES astrometry.
"""
function astrometric_place(az::Real, zd::Real, t::DateTime, site::Site; atmosphere::Atmosphere=Atmosphere(),
                           dut1::Real=0.0, xp::Real=0.0, yp::Real=0.0)
    u1, u2 = utc_jd(t)
    d, x, y = _eop(dut1, xp, yp)
    rc, dc = ERFA.atoc13("A", deg2rad(az), deg2rad(zd), u1, u2, d, deg2rad(site.lon), deg2rad(site.lat),
                         site.height, x, y, _pressure(atmosphere, site), atmosphere.temperature,
                         atmosphere.humidity, atmosphere.wavelength)
    (; ra=mod(rad2deg(rc), 360.0), dec=rad2deg(dc))
end
