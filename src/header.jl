# FITS image input (through the FITSIO package extension) and frame metadata from FITS headers.
# The header helpers accept anything Dict-like with string keys (a FITSIO `FITSHeader`, a `Dict`).
# They return `nothing` for missing or unusable keywords and never guess.

const _FITS_READER = Ref{Any}(nothing)

"""
    readfits(file; hdu=nothing) -> (img::Matrix{Float64}, header)

Read a two-dimensional FITS image as `img[x, y]` (FITS axis order, x = NAXIS1) with its header.
`hdu` selects the HDU (1-based); by default the first HDU holding a 2-D image, so tile-compressed
(fpack) files work too. Needs `using FITSIO` (package extension).
"""
function readfits(file::AbstractString; hdu=nothing)
    _FITS_READER[] === nothing && error("readfits needs FITSIO.jl: run `using FITSIO` (package extension of Tycho)")
    _FITS_READER[](file, hdu)
end

"""
    header_value(h, key) -> value or nothing

Value of `key` in the header `h`; `nothing` if absent or empty. Strings are stripped.
"""
function header_value(h, key::AbstractString)
    haskey(h, key) || return nothing
    v = h[key]
    v === nothing && return nothing
    if v isa AbstractString
        v = strip(v)
        isempty(v) && return nothing
    end
    v
end

function _header_number(h, key)
    v = header_value(h, key)
    v isa Real && return Float64(v)
    v isa AbstractString || return nothing
    x = tryparse(Float64, v)
    x === nothing ? nothing : x
end

"""Parse "dd mm ss.s", "dd:mm:ss.s" or a decimal number; sign applies to the whole value."""
function _sexagesimal(s::AbstractString)
    s = strip(s)
    x = tryparse(Float64, s)
    x === nothing || return x
    parts = split(replace(s, r"[:hdmsHDMS°'\"]" => " "))
    (1 <= length(parts) <= 3) || return nothing
    vals = tryparse.(Float64, parts)
    any(isnothing, vals) && return nothing
    neg = startswith(s, '-')
    v = abs(vals[1]) + (length(vals) > 1 ? vals[2] / 60 : 0.0) + (length(vals) > 2 ? vals[3] / 3600 : 0.0)
    neg ? -v : v
end

"""
    frame_pointing(h) -> (ra, dec) in degrees, or nothing

Approximate pointing from the header, in this order: a celestial WCS (`CRVAL1/2` with `CTYPE1`
starting with "RA"), `RA`/`DEC` (numbers are degrees, as written by N.I.N.A., ACP and most
software; strings are sexagesimal hours and degrees), `OBJCTRA`/`OBJCTDEC` (sexagesimal hours and
degrees). `RA`/`DEC` are usually the mount position, `OBJCTRA`/`OBJCTDEC` the target; both are
only good enough for matching.
"""
function frame_pointing(h)
    ctype = header_value(h, "CTYPE1")
    if ctype isa AbstractString && startswith(ctype, "RA")
        ra, dec = _header_number(h, "CRVAL1"), _header_number(h, "CRVAL2")
        ra === nothing || dec === nothing || return (mod(ra, 360.0), dec)
    end
    for (kra, kdec, numeric_deg) in (("RA", "DEC", true), ("OBJCTRA", "OBJCTDEC", false))
        vra, vdec = header_value(h, kra), header_value(h, kdec)
        (vra === nothing || vdec === nothing) && continue
        ra = vra isa Real ? (numeric_deg ? Float64(vra) : 15 * Float64(vra)) :
             (x = _sexagesimal(vra); x === nothing ? nothing : 15x)
        dec = vdec isa Real ? Float64(vdec) : _sexagesimal(vdec)
        ra === nothing || dec === nothing || return (mod(ra, 360.0), dec)
    end
    nothing
end

"""
    frame_scale(h) -> arcsec per pixel, or nothing

Plate scale from a WCS (`CD1_1…CD2_2`: √|det CD|, or `CDELT1/2`), else from the pixel size and
focal length: 206.264806 × `XPIXSZ` [µm] / `FOCALLEN` [mm]. `XPIXSZ` is taken to include binning
(MaxIm DL / N.I.N.A. convention: the GR40RC QHY600 files with 2×2 binning have 7.52 µm); check
this for other software. The result is a starting value for matching, not a calibration.
"""
function frame_scale(h)
    cd = _header_number.(Ref(h), ("CD1_1", "CD1_2", "CD2_1", "CD2_2"))
    if !any(isnothing, cd)
        d = abs(cd[1] * cd[4] - cd[2] * cd[3])
        d > 0 && return sqrt(d) * 3600
    end
    c1, c2 = _header_number(h, "CDELT1"), _header_number(h, "CDELT2")
    c1 === nothing || c2 === nothing || c1 * c2 == 0 || return sqrt(abs(c1 * c2)) * 3600
    pix, focal = _header_number(h, "XPIXSZ"), _header_number(h, "FOCALLEN")
    (pix === nothing || focal === nothing || focal <= 0) && return nothing
    206.264806 * pix / focal
end

const _MJD0 = DateTime(1858, 11, 17)

_mjd_datetime(mjd) = _MJD0 + Millisecond(round(Int64, mjd * 86_400_000))

"""Parse a FITS date-time string ("yyyy-mm-ddThh:mm:ss[.fff…]"), rounding to milliseconds."""
function _fits_datetime(s::AbstractString)
    m = match(r"^(\d{4})-(\d{2})-(\d{2})(?:[T ](\d{2}):(\d{2}):(\d{2}(?:\.\d*)?))?$", strip(s))
    m === nothing && return nothing
    y, mo, d = parse.(Int, m.captures[1:3])
    m.captures[4] === nothing && return DateTime(y, mo, d)
    hh, mm = parse.(Int, m.captures[4:5])
    sec = parse(Float64, m.captures[6])
    DateTime(y, mo, d, hh, mm) + Millisecond(round(Int64, sec * 1000))
end

"""
    frame_time(h; correction=nothing) -> (time::DateTime, source::Symbol), or nothing

Mid-exposure UTC time: `DATE-AVG` (`:date_avg`), else `MJD-AVG` (`:mjd_avg`), else `DATE-OBS` (or
`MJD-OBS`) plus half of `EXPTIME`/`EXPOSURE` (`:date_obs_half_exptime`). The header times are only
as good as the camera software's clock and its knowledge of the shutter/readout timing: for CMOS
rolling shutters and for software-timed exposures the true mid-exposure time can differ by tens of
milliseconds or more. Check the timing of each camera before trusting astrometry of fast movers.

`correction` ([`TimingCorrection`](@ref), seconds, or a function of the header returning either)
is added to the header time; see [`timing_check`](@ref). A function serves per-frame
corrections, e.g. `h -> delays[header_value(h, "FILENAME")]`.
"""
function frame_time(h; correction=nothing)
    r = _frame_time(h)
    r === nothing && return nothing
    (apply_timing(r[1], _resolve_correction(correction, h)), r[2])
end

function _frame_time(h)
    v = header_value(h, "DATE-AVG")
    if v isa AbstractString
        t = _fits_datetime(v)
        t === nothing || return (t, :date_avg)
    end
    mjd = _header_number(h, "MJD-AVG")
    mjd === nothing || return (_mjd_datetime(mjd), :mjd_avg)
    exptime = something(_header_number(h, "EXPTIME"), _header_number(h, "EXPOSURE"), Some(nothing))
    exptime === nothing && return nothing
    t0 = nothing
    v = header_value(h, "DATE-OBS")
    if v isa AbstractString
        t0 = _fits_datetime(v)
        # old convention: date in DATE-OBS, time in TIME-OBS
        if t0 !== nothing && t0 == floor(t0, Day) && !occursin('T', v)
            tobs = header_value(h, "TIME-OBS")
            if tobs isa AbstractString
                t1 = _fits_datetime(Dates.format(t0, "yyyy-mm-dd") * "T" * tobs)
                t1 === nothing || (t0 = t1)
            end
        end
    end
    if t0 === nothing
        mjd = _header_number(h, "MJD-OBS")
        mjd === nothing || (t0 = _mjd_datetime(mjd))
    end
    t0 === nothing && return nothing
    (t0 + Millisecond(round(Int64, exptime * 500)), :date_obs_half_exptime)
end

"""
    frame_site(h) -> Site or nothing

Observing site from `SITELONG`/`SITELAT`/`SITEELEV` (numbers or sexagesimal strings), else the
standard `OBSGEO-L`/`OBSGEO-B`/`OBSGEO-H`, else `LONG-OBS`/`LAT-OBS`/`ALT-OBS`. Longitudes east
positive (N.I.N.A. and the FITS standard keywords; some older software writes west longitudes).
A missing height is taken as 0 m only if latitude and longitude are present.
"""
function frame_site(h)
    for (klon, klat, kh) in (("SITELONG", "SITELAT", "SITEELEV"), ("OBSGEO-L", "OBSGEO-B", "OBSGEO-H"),
                             ("LONG-OBS", "LAT-OBS", "ALT-OBS"))
        lon, lat = _angle_value(h, klon), _angle_value(h, klat)
        (lon === nothing || lat === nothing) && continue
        height = something(_header_number(h, kh), 0.0)
        return Site(lon, lat, height)
    end
    nothing
end

function _angle_value(h, key)
    v = header_value(h, key)
    v isa Real && return Float64(v)
    v isa AbstractString ? _sexagesimal(v) : nothing
end

"""
    frame_gain(h; key="EGAIN") -> e⁻/ADU or nothing

Detector gain from `key`. The default is `EGAIN`, because N.I.N.A. and others write the camera's
gain *setting* into `GAIN`; pass `key="GAIN"` for data where `GAIN` is in e⁻/ADU.
"""
frame_gain(h; key::AbstractString="EGAIN") = (g = _header_number(h, key); g === nothing || g <= 0 ? nothing : g)

"""
    frame_saturation(h) -> ADU or nothing

Saturation level from `SATURATE`, else `DATAMAX`.
"""
frame_saturation(h) = something(_header_number(h, "SATURATE"), _header_number(h, "DATAMAX"), Some(nothing))

"""
    frame_info(h; correction=nothing) -> NamedTuple

All header metadata at once: `pointing`, `scale`, `time`, `time_source`, `time_correction` (s,
applied to `time`), `exptime`, `site`, `gain`, `saturation`, `filter`, `object`, `nx`, `ny`
(missing items are `nothing`). `correction` as in [`frame_time`](@ref).
"""
function frame_info(h; correction=nothing)
    c = _resolve_correction(correction, h)
    ft = frame_time(h; correction=c)
    (; pointing=frame_pointing(h), scale=frame_scale(h),
       time=ft === nothing ? nothing : ft[1], time_source=ft === nothing ? nothing : ft[2],
       time_correction=timing_offset(c),
       exptime=something(_header_number(h, "EXPTIME"), _header_number(h, "EXPOSURE"), Some(nothing)),
       site=frame_site(h), gain=frame_gain(h), saturation=frame_saturation(h),
       filter=header_value(h, "FILTER"), object=header_value(h, "OBJECT"),
       nx=_int_or_nothing(header_value(h, "NAXIS1")), ny=_int_or_nothing(header_value(h, "NAXIS2")))
end
_int_or_nothing(v) = v isa Real ? Int(v) : nothing
