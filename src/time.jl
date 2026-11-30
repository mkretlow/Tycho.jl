# Time scales. Observation times are UTC `DateTime`s; propagation uses Julian epochs in TT. Gaia's
# reference epochs are TCB; the difference TCB − TT (≈ 20 s in 2016) changes positions by less than
# 1 µas for any star and is ignored.

"""
    utc_jd(t::DateTime) -> (jd1, jd2)

Two-part UTC Julian date in the ERFA convention (quasi-JD across leap seconds).
"""
function utc_jd(t::DateTime)
    s = second(t) + millisecond(t) / 1000
    ERFA.dtf2d("UTC", year(t), month(t), day(t), hour(t), minute(t), s)
end

"""
    tt_jd(t::DateTime) -> (jd1, jd2)

Two-part TT Julian date of the UTC time `t` (leap seconds from ERFA).
"""
function tt_jd(t::DateTime)
    u1, u2 = utc_jd(t)
    a1, a2 = ERFA.utctai(u1, u2)
    ERFA.taitt(a1, a2)
end

"""
    julian_epoch(t) -> Float64

Julian epoch (years, TT) of a UTC `DateTime`; a number is returned unchanged (taken as a Julian
epoch in TT).
"""
function julian_epoch(t::DateTime)
    d1, d2 = tt_jd(t)
    2000.0 + ((d1 - JD2000) + d2) / 365.25
end
julian_epoch(t::Real) = Float64(t)

"""Two-part TT Julian date for a UTC `DateTime` or a Julian epoch (TT)."""
_tt_parts(t::DateTime) = tt_jd(t)
_tt_parts(t::Real) = (JD2000, (Float64(t) - 2000.0) * 365.25)
