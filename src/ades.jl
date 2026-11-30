# ADES output (M5). The core formats one optical astrometry record as ADES element strings, with the
# number of digits chosen from the uncertainties; the package extension TychoADESExt (weak dependency
# ADES.jl) turns records into ADES data and writes ADES PSV, ADES XML or MPC 80-column files.

"""
    AstrometryRecord

One ADES optical observation: `fields`, the ADES elements as `Symbol => String` pairs in schema
order (strings, because ADES expresses precision by the number of digits). Create with
[`ades_record`](@ref); write with [`write_astrometry`](@ref) (needs `using ADES`).
"""
struct AstrometryRecord
    fields::Vector{Pair{Symbol,String}}
end

Base.getindex(r::AstrometryRecord, k::Symbol) = (i = findfirst(p -> p.first === k, r.fields);
                                                 i === nothing ? throw(KeyError(k)) : r.fields[i].second)
Base.haskey(r::AstrometryRecord, k::Symbol) = any(p -> p.first === k, r.fields)
Base.get(r::AstrometryRecord, k::Symbol, default) = haskey(r, k) ? r[k] : default

function Base.show(io::IO, r::AstrometryRecord)
    print(io, "AstrometryRecord(", join(("$(p.first)=$(p.second)" for p in r.fields), ", "), ")")
end

"""Decimals of a value in degrees such that the rounding step is at most a tenth of `rms`
(arcsec): rounding then adds < 0.03 rms in quadrature."""
_deg_digits(rms) = isfinite(rms) && rms > 0 ? clamp(ceil(Int, log10(36_000 / rms)), 5, 8) : 7

function _fmt_time(t::DateTime, digits::Integer)
    digits < 3 && (t = round(t, Millisecond(10^(3 - max(digits, 0)))))   # round, do not truncate
    base = Dates.format(t, "yyyy-mm-ddTHH:MM:SS")
    digits <= 0 && return base * "Z"
    ms = Dates.millisecond(t)
    frac = lpad(string(ms), 3, '0')
    base * "." * (digits <= 3 ? first(frac, digits) : frac * "0"^(digits - 3)) * "Z"
end

_fmt(x, d) = (s = @sprintf("%.*f", d, x); startswith(s, "-") && all(c -> c in "-0.", s) ? s[2:end] : s)

"""
    ades_record(target, time; permID=nothing, provID=nothing, trkSub=nothing, stn, mode="CCD",
                sol=nothing, astCat="Gaia3", mag=nothing, rmsMag=nothing, band="G", photCat=nothing,
                exp=nothing, rmsTime=nothing, logSNR=nothing, seeing=nothing, notes=nothing,
                remarks=nothing, time_digits=2, radec_digits=:auto, extra=()) -> AstrometryRecord

ADES optical record of a target position `target` (the result of [`solve_target`](@ref): `ra`,
`dec`, `rmsRA`, `rmsDec`, `rmsCorr`) observed at `time` (UTC `DateTime`, mid-exposure).

- Identification: at least one of `permID` (number), `provID` (provisional designation), `trkSub`
  (observer's tracklet name). `stn`: MPC observatory code. `mode`: "CCD", "CMO" (CMOS), …
- Precision: `obsTime` with `time_digits` decimals of a second (the precision should reflect the
  timing accuracy); `ra`/`dec` in degrees with `radec_digits` decimals, `:auto` choosing them
  from `rmsRA`/`rmsDec` so that the rounding step is ≤ 0.1 σ (7 decimals for σ ≈ 0.02″).
  `rmsRA` (for α cos δ), `rmsDec` in arcsec with 3 decimals, `rmsCorr` with 3 decimals.
- `sol` (a [`PlateSolution`](@ref)) adds `rmsFit` (plate rms per coordinate, arcsec) and `nStars`
  (number of reference stars).
- Photometry: `mag` (and `rmsMag`) in `band` (default Gaia G, as the plate zero point is in G;
  `photCat` defaults to `astCat` when a magnitude is given).
- `rmsTime` (s; e.g. the `sigma_time` used in `solve_target`), `exp` (s), `logSNR`, `seeing` (″),
  `notes` (ADES note codes), `remarks` (free text); `extra`: further `element => value` pairs.
"""
function ades_record(target, time::DateTime; permID=nothing, provID=nothing, trkSub=nothing, stn::AbstractString,
                     mode::AbstractString="CCD", sol=nothing, astCat::AbstractString="Gaia3", mag=nothing, rmsMag=nothing,
                     band::AbstractString="G", photCat=nothing, exp=nothing, rmsTime=nothing, logSNR=nothing,
                     seeing=nothing, notes=nothing, remarks=nothing, time_digits::Integer=2, radec_digits=:auto,
                     extra=())
    permID === nothing && provID === nothing && trkSub === nothing &&
        throw(ArgumentError("give at least one of permID, provID, trkSub"))
    f = Pair{Symbol,String}[]
    put(k, v) = v === nothing || push!(f, k => string(v))
    put(:permID, permID); put(:provID, provID); put(:trkSub, trkSub)
    put(:mode, mode); put(:stn, stn)
    put(:obsTime, _fmt_time(round(time, Millisecond(1)), time_digits))
    rmsTime === nothing || put(:rmsTime, _fmt(rmsTime, rmsTime < 1 ? 3 : 1))
    dra, ddec = radec_digits === :auto ?
        (_deg_digits(target.rmsRA / cosd(target.dec)), _deg_digits(target.rmsDec)) :
        (Int(radec_digits), Int(radec_digits))
    put(:ra, _fmt(target.ra, dra))
    put(:dec, (target.dec >= 0 ? "+" : "") * _fmt(target.dec, ddec))
    put(:rmsRA, _fmt(target.rmsRA, 3)); put(:rmsDec, _fmt(target.rmsDec, 3))
    isfinite(target.rmsCorr) && put(:rmsCorr, _fmt(target.rmsCorr, 3))
    put(:astCat, astCat)
    if mag !== nothing
        put(:mag, _fmt(mag, 2))
        rmsMag === nothing || put(:rmsMag, _fmt(rmsMag, 2))
        put(:band, band)
        put(:photCat, photCat === nothing ? astCat : photCat)
    end
    logSNR === nothing || put(:logSNR, _fmt(logSNR, 2))
    seeing === nothing || put(:seeing, _fmt(seeing, 1))
    exp === nothing || put(:exp, _fmt(exp, exp < 10 ? 2 : 1))
    if sol !== nothing
        put(:rmsFit, _fmt(sol.rms, 3))
        put(:nStars, length(sol.refs))
    end
    put(:notes, notes); put(:remarks, remarks)
    for (k, v) in extra
        put(Symbol(k), v)
    end
    AstrometryRecord(f)
end

const _ADES_EXT = Ref{Any}(nothing)

_need_ades() = _ADES_EXT[] === nothing &&
    error("ADES output needs ADES.jl: run `using ADES` (package extension of Tycho)")

"""
    ades_data(records; context) -> ADES.ADESData

ADES data (ADES.jl) of [`AstrometryRecord`](@ref)s with the observation context `context`: an
`ADES.ObsContext`, or a collection of `section => entries` pairs, e.g.

```julia
context = ["observatory" => ["mpcCode" => "XXX"], "submitter" => ["name" => "A. Observer"],
           "measurers" => ["name" => "A. Observer"],
           "telescope" => ["design" => "Reflector", "aperture" => "0.41", "detector" => "CMO"]]
```

Needs `using ADES` (package extension).
"""
function ades_data(records; context=nothing)
    _need_ades()
    throw(ArgumentError("ades_data needs a vector of AstrometryRecords"))
end

"""
    write_astrometry(path, records; context, format=:auto, validate=true) -> Vector{String}

Write [`AstrometryRecord`](@ref)s as ADES PSV (`.psv`), ADES XML (`.xml`) or MPC 80-column
(`.obs`, `.mpc`, `.txt`) file; `format` (`:psv`, `:xml`, `:mpc80`) overrides the extension. With
`validate` the data are checked with `ADES.validate` first; the problems found are returned (and
warned about), the file is written anyway. Needs `using ADES` (package extension).
"""
function write_astrometry(path, records; kw...)
    _need_ades()
    throw(ArgumentError("write_astrometry needs a vector of AstrometryRecords"))
end
