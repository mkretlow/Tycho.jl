# Pixel-to-pixel maps between two plate solutions (frame registration).

"""
    PixelMap

Polynomial map from the pixels of one frame to the pixels of another, fitted by
[`pixel_map`](@ref). Call it as `pm(x, y) -> (x′, y′)`.

Fields: `degree` (total degree of the polynomials), `x0`, `y0`, `norm` (normalisation,
u = (x − x0)/norm, v = (y − y0)/norm), `cx`, `cy` (coefficients, monomials ordered 1, u, v,
u², uv, v², …), `size` (nx, ny of the source frame), and the accuracy of the fit against the
exact map through the sky on an independent check grid: `rms` and `maxerr` (pixels of the
target frame).
"""
struct PixelMap
    degree::Int
    x0::Float64
    y0::Float64
    norm::Float64
    cx::Vector{Float64}
    cy::Vector{Float64}
    size::NTuple{2,Int}
    rms::Float64
    maxerr::Float64
end

function _monomials!(row, degree, u, v)
    c = 0
    for k in 0:degree, j in 0:k
        c += 1
        row[c] = u^(k - j) * v^j
    end
    row
end

function (pm::PixelMap)(x::Real, y::Real)
    u, v = (x - pm.x0) / pm.norm, (y - pm.y0) / pm.norm
    sx = sy = 0.0
    c = 0
    for k in 0:pm.degree, j in 0:k
        c += 1
        m = u^(k - j) * v^j
        sx += pm.cx[c] * m
        sy += pm.cy[c] * m
    end
    (sx, sy)
end

function Base.show(io::IO, pm::PixelMap)
    @printf(io, "PixelMap(degree %d, %d×%d px, rms %.2g px, max %.2g px)", pm.degree, pm.size..., pm.rms, pm.maxerr)
end

_to_sky(p::Union{PlateMatch,PlateSolution}, x, y; kw...) = p isa PlateSolution ? pixel_to_sky(p, x, y; kw...) : pixel_to_sky(p, x, y)
_to_pixel(p::Union{PlateMatch,PlateSolution}, ra, dec; kw...) = p isa PlateSolution ? sky_to_pixel(p, ra, dec; kw...) : sky_to_pixel(p, ra, dec)
_to_sky(p::TanWCS, x, y; kw...) = wcs_pixel_to_sky(p, x, y)
_to_pixel(p::TanWCS, ra, dec; kw...) = wcs_sky_to_pixel(p, ra, dec)

"""
    pixel_map(from, to, (nx, ny); degree=3, grid=(24, 16), mag=nothing, color=SOLAR_BP_RP) -> PixelMap

Map from the pixels of the frame with plate `from` to the pixels of the frame with plate `to`
(pixel → sky through `from`, sky → pixel through `to`), fitted as a polynomial of total degree
`degree` on a `grid` of points over the `nx`×`ny` source frame. This is the map needed to
resample a frame onto a reference frame: with `from` the reference plate and `to` the plate of
the frame, `pm(x, y)` is the position in the frame to sample for reference pixel (x, y).

The plates can be [`PlateSolution`](@ref)s (`mag` and `color` select the source for plates with
magnitude, colour or DCR terms; see [`pixel_to_tangent`](@ref)), [`PlateMatch`](@ref)es or
[`TanWCS`](@ref)es, in any combination. The fit is checked against the exact map on a grid
offset by half a cell; `rms` and `maxerr` of the result give its accuracy in pixels — raise
`degree` (up to 5) if `maxerr` matters for the application.
"""
function pixel_map(from, to, size::Tuple{Integer,Integer}; degree::Integer=3, grid=(24, 16), mag=nothing,
                   color::Real=SOLAR_BP_RP)
    1 <= degree <= 5 || throw(ArgumentError("degree must be 1–5"))
    nx, ny = size
    gx, gy = grid
    nb = (degree + 1) * (degree + 2) ÷ 2
    gx * gy >= 2nb || throw(ArgumentError("grid $grid too small for degree $degree"))
    x0, y0, norm = (nx + 1) / 2, (ny + 1) / 2, max(nx, ny) / 2
    kw = (; mag, color)
    exact(x, y) = _to_pixel(to, _to_sky(from, x, y; kw...)...; kw...)
    pts = [(x, y) for x in range(1, nx; length=gx) for y in range(1, ny; length=gy)]
    A = zeros(length(pts), nb)
    bx, by = zeros(length(pts)), zeros(length(pts))
    row = zeros(nb)
    for (k, (x, y)) in enumerate(pts)
        A[k, :] .= _monomials!(row, degree, (x - x0) / norm, (y - y0) / norm)
        bx[k], by[k] = exact(x, y)
    end
    cx, cy = A \ bx, A \ by
    pm = PixelMap(degree, x0, y0, norm, cx, cy, (Int(nx), Int(ny)), NaN, NaN)
    hx, hy = (nx - 1) / (gx - 1) / 2, (ny - 1) / (gy - 1) / 2
    err = [hypot((pm(x, y) .- exact(x, y))...) for x in range(1 + hx, nx - hx; length=gx - 1)
           for y in range(1 + hy, ny - hy; length=gy - 1)]
    PixelMap(degree, x0, y0, norm, cx, cy, (Int(nx), Int(ny)), sqrt(mean(abs2, err)), maximum(err))
end
