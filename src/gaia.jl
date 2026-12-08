# Gaia catalogue: star record, cone queries (TAP: ARI Heidelberg, ESA; VizieR asu-tsv: CfA mirror,
# CDS), local cache in a normalised TSV format. Only the cone (position, radius, magnitude limit) is
# sent to the services.

const USER_AGENT = "Tycho.jl (Julia)"

"""
    GaiaStar

One Gaia source at the catalogue reference epoch. Angles in degrees, parallax in mas, proper
motions in mas/yr (`pmra` = μα* = μα cos δ), radial velocity in km/s. Uncertainties in the same
units (`ra_error` is for α*), correlation coefficients dimensionless. Missing values are `NaN`
(parallax and proper motions of two-parameter solutions, radial velocities of most stars).

`params_solved` is Gaia's solution code (DR3 `astrometric_params_solved`, DR4
`astrometric_params`: 3 = two-parameter, 31 = five-parameter, 95 = six-parameter solution; other
codes, e.g. DR4 non-single-star solutions 2015 and 2079, give `nparams = 0`; DR4 stars flagged
`unreliable_astrometry` are stored with code 0); see [`nparams`](@ref).
"""
struct GaiaStar
    source_id::Int64
    ref_epoch::Float64
    ra::Float64
    dec::Float64
    ra_error::Float64
    dec_error::Float64
    parallax::Float64
    parallax_error::Float64
    pmra::Float64
    pmra_error::Float64
    pmdec::Float64
    pmdec_error::Float64
    ra_dec_corr::Float64
    ra_parallax_corr::Float64
    ra_pmra_corr::Float64
    ra_pmdec_corr::Float64
    dec_parallax_corr::Float64
    dec_pmra_corr::Float64
    dec_pmdec_corr::Float64
    parallax_pmra_corr::Float64
    parallax_pmdec_corr::Float64
    pmra_pmdec_corr::Float64
    radial_velocity::Float64
    radial_velocity_error::Float64
    params_solved::Int
    phot_g_mean_mag::Float64
    bp_rp::Float64
    ruwe::Float64
end

"""Field names of [`GaiaStar`](@ref); also the Gaia archive column names and the cache header."""
const GAIA_FIELDS = fieldnames(GaiaStar)

"""
    nparams(star::GaiaStar) -> Int

Number of astrometric parameters of the Gaia solution: 2, 5 or 6 (0 if unknown or not usable).
"""
nparams(s::GaiaStar) = s.params_solved == 3 ? 2 : s.params_solved == 31 ? 5 :
                       s.params_solved == 95 ? 6 : 0

function Base.show(io::IO, s::GaiaStar)
    @printf(io, "GaiaStar(%d, ra=%.7f°, dec=%+.7f°, G=%.3f, %dp, plx=%.3f mas, pm=(%.3f, %.3f) mas/yr)",
            s.source_id, s.ra, s.dec, s.phot_g_mean_mag, nparams(s), s.parallax, s.pmra, s.pmdec)
end

# ------------------------------------------------------------------------------------------------ releases, services

"""
Release metadata: TAP table, VizieR catalogue (`nothing`: TAP only), reference epoch (used when a
service omits it), TAP column of the solution code, an optional TAP flag column, and the services
that serve the release, in the order tried by `service = :auto`. Stars with the flag set (DR4
`unreliable_astrometry`) are kept for matching and blend checks but get `params_solved = 0`, which
keeps them out of the reference stars. Services checked 2026-12-08: ARI serves only DR4 (its DR3
tables were removed after the DR4 release), ESA both, VizieR (CfA, CDS) DR3 only.
"""
const RELEASES = Dict(
    :DR3 => (table = "gaiadr3.gaia_source", vizier = "I/355/gaiadr3", epoch = 2016.0,
             params = "astrometric_params_solved", unreliable = nothing,
             services = (:esa, :vizier, :vizier_cds)),
    :DR4 => (table = "gaiadr4.gaia_source", vizier = nothing, epoch = 2017.5,
             params = "astrometric_params", unreliable = "unreliable_astrometry",
             services = (:ari, :esa)),
)

"""Query services (which releases each serves: `RELEASES[release].services`)."""
const SERVICES = Dict(
    :ari => (kind = :tap, url = "https://gaia.ari.uni-heidelberg.de/tap/sync"),
    :esa => (kind = :tap, url = "https://gea.esac.esa.int/tap-server/tap/sync"),
    :vizier => (kind = :vizier, url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"),
    :vizier_cds => (kind = :vizier, url = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"),
)

"""VizieR (I/355) column for each [`GaiaStar`](@ref) field (`ref_epoch` is not a VizieR column)."""
const VIZIER_COLUMNS = Dict(
    :source_id => "Source", :ra => "RA_ICRS", :dec => "DE_ICRS", :ra_error => "e_RA_ICRS",
    :dec_error => "e_DE_ICRS", :parallax => "Plx", :parallax_error => "e_Plx", :pmra => "pmRA",
    :pmra_error => "e_pmRA", :pmdec => "pmDE", :pmdec_error => "e_pmDE", :ra_dec_corr => "RADEcor",
    :ra_parallax_corr => "RAPlxcor", :ra_pmra_corr => "RApmRAcor", :ra_pmdec_corr => "RApmDEcor",
    :dec_parallax_corr => "DEPlxcor", :dec_pmra_corr => "DEpmRAcor", :dec_pmdec_corr => "DEpmDEcor",
    :parallax_pmra_corr => "PlxpmRAcor", :parallax_pmdec_corr => "PlxpmDEcor",
    :pmra_pmdec_corr => "pmRApmDEcor", :radial_velocity => "RV", :radial_velocity_error => "e_RV",
    :params_solved => "Solved", :phot_g_mean_mag => "Gmag", :bp_rp => "BP-RP", :ruwe => "RUWE",
)

"""
    cachedir() -> String

Directory of the Gaia query cache: `ENV["TYCHO_CACHE"]` or `~/.cache/Tycho.jl`.
"""
cachedir() = get(ENV, "TYCHO_CACHE", joinpath(homedir(), ".cache", "Tycho.jl"))

# ------------------------------------------------------------------------------------------------ query

"""
    gaia_query(ra, dec, radius; maglim=Inf, release=:DR3, service=:auto, cache=true,
               cachedir=cachedir(), maxrows=200_000, timeout=300) -> Vector{GaiaStar}

Gaia sources within `radius` (degrees) of (`ra`, `dec`) (degrees, ICRS), brighter than `maglim` in
G, at the catalogue reference epoch (2016.0 for DR3, 2017.5 for DR4), sorted by G.

`release` is `:DR3` (default) or `:DR4`. DR4 is served by the TAP services only (no VizieR
catalogue yet). DR4 stars flagged `unreliable_astrometry` and stars with non-single-star solutions
(solution codes 2015, 2079, without five-parameter astrometry in `gaia_source`) are kept for
matching and blend checks but have no usable solution (`nparams = 0`), so they are not used as
reference stars. DR4 G magnitudes are about 0.017 mag fainter than DR3 (relevant only for the
plate zero point and the `:mag` term, which are fitted per frame).

`service` is one of `:ari` (ARI Heidelberg TAP), `:esa` (ESA Gaia archive TAP), `:vizier` (CfA
VizieR mirror), `:vizier_cds`, or `:auto`: try the services of the release in order (DR3: ESA,
VizieR CfA, VizieR CDS; DR4: ARI, ESA). Results are cached under
`cachedir` keyed by release, cone and magnitude limit; `cache=false` forces a new query (and does
not write the cache). A query returning more than `maxrows` rows raises an error rather than
silently truncating the field: reduce the radius or set `maglim`.
"""
function gaia_query(ra::Real, dec::Real, radius::Real; maglim::Real=Inf, release::Symbol=:DR3,
                    service::Symbol=:auto, cache::Bool=true, cachedir::AbstractString=Tycho.cachedir(),
                    maxrows::Integer=200_000, timeout::Real=300)
    haskey(RELEASES, release) || throw(ArgumentError("unsupported Gaia release $release " *
                                                     "(available: $(join(keys(RELEASES), ", ")))"))
    0 < radius <= 10 || throw(ArgumentError("radius must be in (0, 10] degrees"))
    -90 <= dec <= 90 || throw(ArgumentError("dec must be in [-90, 90] degrees"))
    ra = mod(Float64(ra), 360.0)
    file = joinpath(cachedir, "gaia", _cache_key(release, ra, dec, radius, maglim) * ".tsv")
    cache && isfile(file) && return read_catalog(file)
    avail = RELEASES[release].services
    service == :auto || !haskey(SERVICES, service) || service in avail ||
        throw(ArgumentError("Gaia $release is not available from $service (use one of $(join(avail, ", ")))"))
    services = service == :auto ? avail : (service,)
    errors = String[]
    for s in services
        haskey(SERVICES, s) || throw(ArgumentError("unknown service $s"))
        stars = try
            _query_service(s, release, ra, dec, radius, maglim, maxrows, timeout)
        catch e
            e isa TooManyRows && rethrow()
            push!(errors, "$s: " * sprint(showerror, e))
            continue
        end
        sort!(stars; by = s -> isnan(s.phot_g_mean_mag) ? Inf : s.phot_g_mean_mag)
        cache && write_catalog(file, stars)
        return stars
    end
    error("Gaia query failed for all services:\n  " * join(errors, "\n  "))
end

struct TooManyRows <: Exception
    n::Int
    maxrows::Int
end
Base.showerror(io::IO, e::TooManyRows) =
    print(io, "Gaia query returned more than $(e.maxrows) rows; reduce the radius, set maglim or raise maxrows")

function _cache_key(release, ra, dec, radius, maglim)
    s = @sprintf("%s|%.7f|%.7f|%.7f|%s", release, ra, dec, radius, isfinite(maglim) ? @sprintf("%.3f", maglim) : "Inf")
    string(release) * "_" * bytes2hex(sha1(s))[1:16]
end

function _query_service(s, release, ra, dec, radius, maglim, maxrows, timeout)
    svc = SERVICES[s]
    rel = RELEASES[release]
    if svc.kind == :tap
        cols = join(GAIA_FIELDS[[f != :params_solved for f in GAIA_FIELDS]], ", ") * ", " * rel.params
        rel.unreliable === nothing || (cols *= ", " * rel.unreliable)
        q = "SELECT $cols FROM $(rel.table) WHERE 1=CONTAINS(POINT('ICRS',ra,dec)," *
            @sprintf("CIRCLE('ICRS',%.9f,%.9f,%.9f))", ra, dec, radius)
        isfinite(maglim) && (q *= @sprintf(" AND phot_g_mean_mag < %.4f", maglim))
        body = _form(["REQUEST" => "doQuery", "LANG" => "ADQL", "FORMAT" => "csv",
                      "MAXREC" => string(maxrows + 1), "QUERY" => q])
        text = _http(svc.url; method="POST", body=body, timeout=timeout,
                     headers=["Content-Type" => "application/x-www-form-urlencoded"])
        stars = _parse_table(text, ',', Dict(f => (f == :params_solved ? rel.params : string(f))
                                              for f in GAIA_FIELDS), rel.epoch; flag=rel.unreliable)
    else
        cols = join((VIZIER_COLUMNS[f] for f in GAIA_FIELDS if f != :ref_epoch), ",")
        args = ["-source" => rel.vizier, "-c" => @sprintf("%.9f %+.9f", ra, dec),
                "-c.rd" => @sprintf("%.9f", radius), "-out" => cols, "-out.max" => string(maxrows + 1)]
        isfinite(maglim) && push!(args, "Gmag" => @sprintf("<%.4f", maglim))
        text = _http(svc.url * "?" * _form(args); timeout=timeout)
        stars = _parse_table(text, '\t', Dict(f => VIZIER_COLUMNS[f] for f in GAIA_FIELDS if f != :ref_epoch),
                             rel.epoch; vizier=true)
    end
    length(stars) > maxrows && throw(TooManyRows(length(stars), maxrows))
    stars
end

function _http(url; method="GET", body=nothing, headers=Pair{String,String}[], timeout=300)
    out = IOBuffer()
    resp = Downloads.request(url; method=method, output=out, timeout=timeout, throw=false,
                             headers=vcat(["User-Agent" => USER_AGENT], headers),
                             input=body === nothing ? nothing : IOBuffer(body))
    resp isa Downloads.Response || throw(ErrorException("request to $url failed: $resp"))
    text = String(take!(out))
    200 <= resp.status < 300 || throw(ErrorException("HTTP $(resp.status) from $url"))
    startswith(lstrip(text), "<") &&
        throw(ErrorException("$url returned HTML/XML instead of a table (service page or error message)"))
    text
end

_urlencode(s) = join(c in ('-', '.', '_', '~') || isletter(c) && isascii(c) || isdigit(c) ? string(c) :
                     join("%" * uppercase(string(b; base=16, pad=2)) for b in codeunits(string(c))) for c in s)
_form(pairs) = join([_urlencode(k) * "=" * _urlencode(v) for (k, v) in pairs], "&")

# ------------------------------------------------------------------------------------------------ parsing

_num(s) = (x = tryparse(Float64, strip(s)); x === nothing ? NaN : x)

"""
Parse a delimited table with a header row into `GaiaStar`s. `names` maps fields to column names.
VizieR asu-tsv: comment lines (`#`), then the header, a units line and a dashes line.
"""
function _parse_table(text::AbstractString, delim::Char, names::Dict, default_epoch; vizier=false,
                      flag=nothing)
    lines = split(text, '\n'; keepempty=false)
    i = findfirst(l -> !isempty(strip(l)) && !startswith(l, '#'), lines)
    i === nothing && return GaiaStar[]
    header = strip.(split(rstrip(lines[i], '\r'), delim))
    col = Dict(f => findfirst(==(n), header) for (f, n) in names)
    for (f, c) in col
        c === nothing && throw(ErrorException("column $(names[f]) missing in the Gaia response"))
    end
    flagcol = flag === nothing ? nothing : findfirst(==(flag), header)
    flag === nothing || flagcol !== nothing || throw(ErrorException("column $flag missing in the Gaia response"))
    first_data = vizier ? i + 3 : i + 1
    stars = GaiaStar[]
    sizehint!(stars, max(0, length(lines) - first_data + 1))
    for l in @view lines[first_data:end]
        startswith(l, '#') && continue
        p = split(rstrip(l, '\r'), delim)
        length(p) < length(header) && continue
        sid = tryparse(Int64, strip(p[col[:source_id]]))
        sid === nothing && continue
        vals = map(GAIA_FIELDS) do f
            f == :source_id ? sid :
            f == :ref_epoch ? (haskey(col, :ref_epoch) ? _num(p[col[f]]) : default_epoch) :
            f == :params_solved ? something(tryparse(Int, strip(p[col[f]])), 0) :
            _num(p[col[f]])
        end
        if flagcol !== nothing && lowercase(strip(p[flagcol])) in ("1", "true", "t")
            vals = map((f, v) -> f == :params_solved ? 0 : v, GAIA_FIELDS, vals)
        end
        push!(stars, GaiaStar(vals...))
    end
    stars
end

# ------------------------------------------------------------------------------------------------ cache files

"""
    write_catalog(file, stars)

Write Gaia stars as a TSV file with the [`GaiaStar`](@ref) field names as header (missing values
empty); round-trips exactly through [`read_catalog`](@ref).
"""
function write_catalog(file::AbstractString, stars::AbstractVector{GaiaStar})
    mkpath(dirname(abspath(file)))
    tmp = file * ".part"
    open(tmp, "w") do io
        println(io, join(GAIA_FIELDS, '\t'))
        for s in stars
            println(io, join((_fmt(getfield(s, f)) for f in GAIA_FIELDS), '\t'))
        end
    end
    mv(tmp, file; force=true)
    file
end
_fmt(x::Integer) = string(x)
_fmt(x::Float64) = isnan(x) ? "" : repr(x)

"""
    read_catalog(file) -> Vector{GaiaStar}

Read a catalogue written by [`write_catalog`](@ref) (the cache format).
"""
read_catalog(file::AbstractString) =
    _parse_table(read(file, String), '\t', Dict(f => string(f) for f in GAIA_FIELDS), NaN)
