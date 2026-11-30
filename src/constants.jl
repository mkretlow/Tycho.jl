# Units and constants. Angles in the public API are degrees; uncertainties of angles are in mas, with
# right-ascension uncertainties always for α* = α cos δ (Gaia convention).

"""Radians per milliarcsecond."""
const MAS = π / (180 * 3600 * 1000)

"""Astronomical unit in km (IAU 2012)."""
const AU_KM = 149_597_870.7

"""Julian year in seconds."""
const JULIAN_YEAR_S = 365.25 * 86400

"""1 au/Julian year in km/s (Gaia's A_v ≈ 4.74047 km yr s⁻¹), converts ϖ v_r into μ_r."""
const AV = AU_KM / JULIAN_YEAR_S

"""Julian date of J2000.0."""
const JD2000 = 2451545.0
