# World coordinate systems from blind solvers (M6): TAN projection with SIP distortion as written by
# astrometry.net (solve-field, nova.astrometry.net); reading from headers and header-only FITS files;
# matching to Gaia started from a WCS; the local solve-field program. The nova.astrometry.net web
# API is in the JSON package extension (`nova_solve`).

"""
    TanWCS

Gnomonic (TAN) world coordinate system with optional SIP distortion (Shupe et al. 2005), pixel
coordinates in the FITS convention: `crpix` (reference pixel), `crval` (RA, Dec of the reference
point, degrees), `cd` (2×2, degrees/pixel), SIP forward polynomials `a`, `b` and inverse
polynomials `ap`, `bp` as matrices of coefficients `a[p+1, q+1]` of uᵖ vᑫ (empty if absent).
"""
struct TanWCS
    crpix::NTuple{2,Float64}
    crval::NTuple{2,Float64}
    cd::Matrix{Float64}
    a::Matrix{Float64}
    b::Matrix{Float64}
    ap::Matrix{Float64}
    bp::Matrix{Float64}
end
TanWCS(crpix, crval, cd) = TanWCS(Tuple(Float64.(crpix)), Tuple(Float64.(crval)), Matrix{Float64}(cd),
                                  zeros(0, 0), zeros(0, 0), zeros(0, 0), zeros(0, 0))

function Base.show(io::IO, w::TanWCS)
    s = sqrt(abs(det(w.cd))) * 3600
    @printf(io, "TanWCS(crval=(%.6f°, %+.6f°), scale=%.4f″/px, SIP order %d)", w.crval..., s,
            isempty(w.a) ? 0 : size(w.a, 1) - 1)
end

"""Plate scale (arcsec/px) of a WCS: √|det CD|."""
wcs_scale(w::TanWCS) = sqrt(abs(det(w.cd))) * 3600

function _sip(c::Matrix{Float64}, u, v)
    isempty(c) && return 0.0
    n = size(c, 1)
    s = 0.0
    for p in 0:n-1, q in 0:n-1-p
        x = c[p+1, q+1]
        x == 0 || (s += x * u^p * v^q)
    end
    s
end

"""
    wcs_pixel_to_sky(w::TanWCS, x, y) -> (ra, dec)
    wcs_sky_to_pixel(w::TanWCS, ra, dec) -> (x, y)

Conversions with a [`TanWCS`](@ref) (degrees; FITS pixel coordinates). The inverse uses the SIP
inverse polynomials if present and then refines by Newton iterations on the forward model.
"""
function wcs_pixel_to_sky(w::TanWCS, x::Real, y::Real)
    u, v = x - w.crpix[1], y - w.crpix[2]
    uu, vv = u + _sip(w.a, u, v), v + _sip(w.b, u, v)
    xi = w.cd[1, 1] * uu + w.cd[1, 2] * vv
    eta = w.cd[2, 1] * uu + w.cd[2, 2] * vv
    untangent(xi * 3600, eta * 3600, w.crval...)
end

function wcs_sky_to_pixel(w::TanWCS, ra::Real, dec::Real)
    xi, eta = tangent(ra, dec, w.crval...) ./ 3600
    U, V = w.cd \ [xi, eta]
    u, v = U + _sip(w.ap, U, V), V + _sip(w.bp, U, V)
    for _ in 1:10                                      # Newton on the forward SIP
        isempty(w.a) && break
        fu, fv = u + _sip(w.a, u, v) - U, v + _sip(w.b, u, v) - V
        abs(fu) + abs(fv) < 1e-10 && break
        h = 1e-4
        J = [1+(_sip(w.a, u + h, v)-_sip(w.a, u - h, v))/2h (_sip(w.a, u, v + h)-_sip(w.a, u, v - h))/2h
             (_sip(w.b, u + h, v)-_sip(w.b, u - h, v))/2h 1+(_sip(w.b, u, v + h)-_sip(w.b, u, v - h))/2h]
        du, dv = J \ [fu, fv]
        u -= du; v -= dv
    end
    (u + w.crpix[1], v + w.crpix[2])
end

# ------------------------------------------------------------------------------------------------ reading

function _sip_matrix(h, name)
    order = _header_number(h, name * "_ORDER")
    order === nothing && return zeros(0, 0)
    n = Int(order)
    c = zeros(n + 1, n + 1)
    for p in 0:n, q in 0:n-p
        v = _header_number(h, "$(name)_$(p)_$(q)")
        v === nothing || (c[p+1, q+1] = v)
    end
    c
end

"""
    read_wcs(h) -> TanWCS or nothing

[`TanWCS`](@ref) from a header (Dict-like; e.g. from [`readfits`](@ref) or [`read_header_file`](@ref)):
`CTYPE1/2` = `RA---TAN`/`DEC--TAN` (or the `-SIP` variants), `CRPIX`, `CRVAL`, and `CD1_1…CD2_2`
(or `CDELT` with `PC` or `CROTA2`); SIP `A_*`, `B_*`, `AP_*`, `BP_*`. `nothing` if there is no
celestial TAN WCS.
"""
function read_wcs(h)
    c1, c2 = header_value(h, "CTYPE1"), header_value(h, "CTYPE2")
    (c1 isa AbstractString && c2 isa AbstractString) || return nothing
    (startswith(c1, "RA---TAN") && startswith(c2, "DEC--TAN")) || return nothing
    vals = _header_number.(Ref(h), ("CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2"))
    any(isnothing, vals) && return nothing
    cd = _header_number.(Ref(h), ("CD1_1", "CD1_2", "CD2_1", "CD2_2"))
    if any(isnothing, cd)
        d1, d2 = _header_number(h, "CDELT1"), _header_number(h, "CDELT2")
        (d1 === nothing || d2 === nothing) && return nothing
        pc = _header_number.(Ref(h), ("PC1_1", "PC1_2", "PC2_1", "PC2_2"))
        if !any(isnothing, pc)
            M = [d1 * pc[1] d1 * pc[2]; d2 * pc[3] d2 * pc[4]]
        else
            ρ = something(_header_number(h, "CROTA2"), 0.0)
            M = [d1 * cosd(ρ) -d2 * sind(ρ); d1 * sind(ρ) d2 * cosd(ρ)]
        end
    else
        M = [cd[1] cd[2]; cd[3] cd[4]]
    end
    TanWCS((vals[1], vals[2]), (vals[3], vals[4]), M, _sip_matrix(h, "A"), _sip_matrix(h, "B"),
           _sip_matrix(h, "AP"), _sip_matrix(h, "BP"))
end

"""
    read_header_file(path) -> Dict{String,Any}

Primary header of a FITS file read without FITSIO (80-character cards up to `END`): string,
logical, integer and real values. Sufficient for the header-only `.wcs` files of astrometry.net.
"""
function read_header_file(path::AbstractString)
    h = Dict{String,Any}()
    open(path) do io
        while !eof(io)
            card = String(read(io, 80))
            key = rstrip(card[1:min(8, end)])
            key == "END" && break
            length(card) > 10 && card[9:10] == "= " || continue
            haskey(h, key) && continue
            h[key] = _card_value(card[11:end])
        end
    end
    h
end

function _card_value(s::AbstractString)
    s = strip(s)
    if startswith(s, "'")
        m = match(r"^'((?:[^']|'')*)'", s)
        return m === nothing ? s : rstrip(replace(m.captures[1], "''" => "'"))
    end
    v = strip(split(s, '/'; limit=2)[1])
    v == "T" && return true
    v == "F" && return false
    x = tryparse(Int, v)
    x === nothing || return x
    x = tryparse(Float64, replace(v, 'D' => 'E'))
    x === nothing ? v : x
end

"""Header-only FITS file from `key => value` pairs (used for tests and mock solvers)."""
function _write_header_file(path::AbstractString, cards)
    open(path, "w") do io
        n = 0
        put(c) = (write(io, rpad(c, 80)[1:80]); n += 1)
        put("SIMPLE  =                    T")
        put("BITPIX  =                    8")
        put("NAXIS   =                    0")
        for (k, v) in cards
            val = v isa AbstractString ? rpad("'" * replace(v, "'" => "''") * "'", 20) : v isa Bool ? lpad(v ? "T" : "F", 20) :
                  lpad(v isa Integer ? string(v) : @sprintf("%.15E", v), 20)
            put(rpad(k, 8) * "= " * val)
        end
        put("END")
        write(io, repeat(" ", (36 - n % 36) % 36 * 80))
    end
    path
end

# ------------------------------------------------------------------------------------------------ matching from a WCS

"""
    match_gaia(dets, stars, w::TanWCS; tol=2.0, minradius=1.0, maxradius=nothing, maxiter=20,
               center=nothing) -> PlateMatch

Cross-match started from a WCS (e.g. from [`solve_field`](@ref) or `nova_solve`) instead of the
candidate search: the stars are projected about `w.crval`, the start affine is the linear part
of the WCS (SIP distortion is left to the refinement and to [`fit_plate`](@ref)), then the
mutual-nearest-neighbour refinement of the other method follows (`method = :wcs`).
"""
function match_gaia(dets, stars, w::TanWCS; tol::Real=2.0, minradius::Real=1.0, maxradius=nothing,
                    maxiter::Integer=20, center=nothing)
    xy = [_xy(d) for d in dets]
    x0, y0 = center === nothing ? (sum(first, xy) / length(xy), sum(last, xy) / length(xy)) : Float64.(center)
    P = [(p[1] - x0, p[2] - y0) for p in xy]
    ra0, dec0 = w.crval
    Q = [tangent(_star_radec(s)..., ra0, dec0) for s in stars]
    # pixel offsets from (x0, y0) → standard coordinates (arcsec), linearised at (x0, y0) incl. SIP
    L = 3600 .* w.cd
    xi0, eta0 = tangent(wcs_pixel_to_sky(w, x0, y0)..., ra0, dec0)
    h = 1.0
    J = hcat(collect(tangent(wcs_pixel_to_sky(w, x0 + h, y0)..., ra0, dec0) .- tangent(wcs_pixel_to_sky(w, x0 - h, y0)..., ra0, dec0)) ./ 2h,
             collect(tangent(wcs_pixel_to_sky(w, x0, y0 + h)..., ra0, dec0) .- tangent(wcs_pixel_to_sky(w, x0, y0 - h)..., ra0, dec0)) ./ 2h)
    isempty(w.a) && (J = L)
    A = [J [xi0, eta0]]
    _refine(A, P, Q, Float64(ra0), Float64(dec0), x0, y0; tol, minradius, maxradius, maxiter, method=:wcs, ncand=0)
end

# ------------------------------------------------------------------------------------------------ solve-field

"""
    solve_field(image; scale=nothing, scale_tol=0.1, ra=nothing, dec=nothing, radius=nothing,
                downsample=nothing, sip_order=2, timeout=300, program="solve-field",
                extra=String[], keepdir=nothing) -> TanWCS or nothing

Blind plate solution of a FITS `image` with a local astrometry.net installation (`solve-field`
and index files covering the field's scale): returns the [`TanWCS`](@ref) of the `.wcs` file, or
`nothing` if no solution was found. Hints shorten the search: `scale` (arcsec/px, searched within
± `scale_tol`), `ra`, `dec` and `radius` (degrees). `sip_order` is passed as `--tweak-order`.
`extra` adds command-line options; `keepdir` keeps the solver's files in that directory. The
image never leaves the machine (contrast `nova_solve`).
"""
function solve_field(image::AbstractString; scale=nothing, scale_tol::Real=0.1, ra=nothing, dec=nothing,
                     radius=nothing, downsample=nothing, sip_order::Integer=2, timeout::Real=300,
                     program::AbstractString="solve-field", extra=String[], keepdir=nothing)
    exe = Sys.which(program)
    exe === nothing && error("solve_field: `$program` not found (install astrometry.net and its index files)")
    isfile(image) || throw(ArgumentError("no such file: $image"))
    dir = keepdir === nothing ? mktempdir() : mkpath(keepdir)
    args = String["--dir", dir, "--overwrite", "--no-plots", "--no-remove-lines", "--new-fits", "none",
                  "--corr", "none", "--rdls", "none", "--match", "none", "--index-xyls", "none",
                  "--solved", "none", "--tweak-order", string(sip_order), "--cpulimit", string(round(Int, timeout))]
    if scale !== nothing
        append!(args, ["--scale-units", "arcsecperpix", "--scale-low", string(scale * (1 - scale_tol)),
                       "--scale-high", string(scale * (1 + scale_tol))])
    end
    if ra !== nothing && dec !== nothing
        append!(args, ["--ra", string(ra), "--dec", string(dec)])
        radius === nothing || append!(args, ["--radius", string(radius)])
    end
    downsample === nothing || append!(args, ["--downsample", string(downsample)])
    append!(args, extra)
    push!(args, image)
    out = IOBuffer()
    ok = success(pipeline(Cmd([exe; args]); stdout=out, stderr=out))
    wcsfile = joinpath(dir, splitext(basename(image))[1] * ".wcs")
    if !isfile(wcsfile)
        ok || @warn "solve-field failed" output = String(take!(out))
        return nothing
    end
    read_wcs(read_header_file(wcsfile))
end

"""
    nova_solve(image; apikey=get(ENV, "ASTROMETRY_NET_API_KEY", ""), scale=nothing, scale_tol=0.1,
               ra=nothing, dec=nothing, radius=nothing, timeout=600, url="https://nova.astrometry.net")
        -> TanWCS or nothing

Blind solution through the nova.astrometry.net web API: uploads `image` (publicly visible unless
the account settings say otherwise), waits for the job and returns the [`TanWCS`](@ref). Needs an
API key (from the user's account page) and `using JSON` (package extension).
"""
function nova_solve(image; kw...)
    _NOVA[] === nothing && error("nova_solve needs JSON.jl: run `using JSON` (package extension of Tycho)")
    _NOVA[](image; kw...)
end
const _NOVA = Ref{Any}(nothing)
