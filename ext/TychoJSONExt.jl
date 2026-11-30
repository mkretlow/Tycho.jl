# nova.astrometry.net web API for Tycho.nova_solve (loaded with `using JSON`).
# API: https://nova.astrometry.net/api_help (login → upload → submission → job → wcs_file).
module TychoJSONExt

using Tycho
using JSON

"""multipart/form-data body with the JSON request and the file; returns (body, content type)."""
function _multipart(request::AbstractDict, filename::AbstractString, data::Vector{UInt8})
    boundary = "TychoJlBoundary" * string(rand(UInt64); base=16)
    io = IOBuffer()
    write(io, "--$boundary\r\nContent-Type: text/plain\r\nMIME-Version: 1.0\r\n",
          "Content-disposition: form-data; name=\"request-json\"\r\n\r\n", JSON.json(request), "\r\n")
    write(io, "--$boundary\r\nContent-Type: application/octet-stream\r\nMIME-Version: 1.0\r\n",
          "Content-disposition: form-data; name=\"file\"; filename=\"$(basename(filename))\"\r\n\r\n")
    write(io, data, "\r\n--$boundary--\r\n")
    take!(io), "multipart/form-data; boundary=$boundary"
end

_form(request) = "request-json=" * _escape(JSON.json(request))
_escape(s) = join(c in ('-', '_', '.', '~') || isletter(c) && isascii(c) || isdigit(c) ? string(c) :
                  join("%" * uppercase(string(b; base=16, pad=2)) for b in codeunits(string(c))) for c in s)

function _nova(image::AbstractString; apikey::AbstractString=get(ENV, "ASTROMETRY_NET_API_KEY", ""),
               scale=nothing, scale_tol::Real=0.1, ra=nothing, dec=nothing, radius=nothing, timeout::Real=600,
               url::AbstractString="https://nova.astrometry.net", poll::Real=5, http=Tycho._http, sleep_fn=sleep)
    isempty(apikey) && throw(ArgumentError("nova_solve needs an API key (apikey or ENV[\"ASTROMETRY_NET_API_KEY\"])"))
    isfile(image) || throw(ArgumentError("no such file: $image"))
    form = ["Content-Type" => "application/x-www-form-urlencoded"]
    login = JSON.parse(http("$url/api/login"; method="POST", body=_form(Dict("apikey" => apikey)), headers=form))
    get(login, "status", "") == "success" || error("nova.astrometry.net login failed: $(get(login, "errormessage", login))")
    req = Dict{String,Any}("session" => login["session"], "publicly_visible" => "n",
                           "allow_commercial_use" => "n", "allow_modifications" => "n")
    if scale !== nothing
        req["scale_units"] = "arcsecperpix"
        req["scale_lower"] = scale * (1 - scale_tol)
        req["scale_upper"] = scale * (1 + scale_tol)
    end
    if ra !== nothing && dec !== nothing
        req["center_ra"] = ra; req["center_dec"] = dec
        radius === nothing || (req["radius"] = radius)
    end
    body, ctype = _multipart(req, image, read(image))
    up = JSON.parse(http("$url/api/upload"; method="POST", body=body, headers=["Content-Type" => ctype]))
    get(up, "status", "") == "success" || error("nova.astrometry.net upload failed: $(get(up, "errormessage", up))")
    subid = up["subid"]
    t0 = time()
    job = nothing
    solved = false
    while time() - t0 < timeout
        if job === nothing
            sub = JSON.parse(http("$url/api/submissions/$subid"))
            jobs = filter(!isnothing, get(sub, "jobs", Any[]))
            isempty(jobs) || (job = first(jobs))
        end
        if job !== nothing
            st = get(JSON.parse(http("$url/api/jobs/$job")), "status", "")
            st == "success" && (solved = true; break)
            st == "failure" && return nothing
        end
        sleep_fn(poll)
    end
    solved || return nothing
    file = tempname() * ".wcs"
    write(file, http("$url/wcs_file/$job"))
    Tycho.read_wcs(Tycho.read_header_file(file))
end

__init__() = (Tycho._NOVA[] = _nova)

end
