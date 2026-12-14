# Matching image detections to Gaia stars: candidate similarity transforms from triangle
# (asterism) matching or, at known scale, from a rotation/flip search with translation voting;
# then an iterative mutual-nearest-neighbour cross-match of all sources with an affine plate
# (pixel → standard coordinates) and a shrinking match radius. Reference-star selection for the
# plate reduction (M4).

"""
    PlateMatch

Result of [`match_gaia`](@ref). The affine plate maps pixel coordinates to standard coordinates
(arcsec) about the tangent point (`ra0`, `dec0`):
`(xi, eta) = affine * [x - x0, y - y0, 1]`, with `affine` a 2×3 matrix.

Fields: `ra0`, `dec0` (degrees), `x0`, `y0` (pixel reference point), `affine`, `pairs`
(detection index, star index into the inputs of `match_gaia`), `residuals` (n×2, observed minus
plate in arcsec, xi and eta), `rms` (per coordinate, arcsec), `scale` (arcsec/px, √|det|),
`rotation` (degrees, see below), `flipped`, `method` (`:triangles` or `:vote`), `ncandidates`
(transforms scored).

The linear part is written as `scale * R(rotation) * F` with `F = diag(-1, 1)` if `flipped` and
`R` the counter-clockwise rotation by `rotation` degrees from the pixel axes to the (xi, eta)
axes. Use the affine matrix itself for anything beyond orientation checks.
"""
struct PlateMatch
    ra0::Float64
    dec0::Float64
    x0::Float64
    y0::Float64
    affine::Matrix{Float64}
    pairs::Vector{Tuple{Int,Int}}
    residuals::Matrix{Float64}
    rms::Float64
    scale::Float64
    rotation::Float64
    flipped::Bool
    method::Symbol
    ncandidates::Int
end

function Base.show(io::IO, m::PlateMatch)
    @printf(io, "PlateMatch(%d pairs, rms=%.3f″, scale=%.5f″/px, rotation=%.2f°%s, %s)",
            length(m.pairs), m.rms, m.scale, m.rotation, m.flipped ? ", flipped" : "", m.method)
end

"""
    nmatch(m::PlateMatch) -> Int

Number of matched pairs.
"""
nmatch(m::PlateMatch) = length(m.pairs)

"""
    pixel_to_tangent(m::PlateMatch, x, y) -> (xi, eta)   # arcsec
    tangent_to_pixel(m::PlateMatch, xi, eta) -> (x, y)
    pixel_to_sky(m::PlateMatch, x, y) -> (ra, dec)       # degrees
    sky_to_pixel(m::PlateMatch, ra, dec) -> (x, y)

Conversions with the affine plate of a [`PlateMatch`](@ref).
"""
function pixel_to_tangent(m::PlateMatch, x::Real, y::Real)
    A = m.affine
    u, v = x - m.x0, y - m.y0
    (A[1, 1] * u + A[1, 2] * v + A[1, 3], A[2, 1] * u + A[2, 2] * v + A[2, 3])
end

function tangent_to_pixel(m::PlateMatch, xi::Real, eta::Real)
    A = m.affine
    u, v = A[:, 1:2] \ [xi - A[1, 3], eta - A[2, 3]]
    (u + m.x0, v + m.y0)
end

pixel_to_sky(m::PlateMatch, x::Real, y::Real) = untangent(pixel_to_tangent(m, x, y)..., m.ra0, m.dec0)
sky_to_pixel(m::PlateMatch, ra::Real, dec::Real) = tangent_to_pixel(m, tangent(ra, dec, m.ra0, m.dec0)...)

"""
    field_radius(nx, ny, scale; margin=1.2) -> degrees

Radius of a Gaia query covering an `nx`×`ny` image at `scale` arcsec/px: half the diagonal times
`margin` (allowing for pointing errors).
"""
field_radius(nx::Integer, ny::Integer, scale::Real; margin::Real=1.2) = hypot(nx, ny) / 2 * scale * margin / 3600

# ------------------------------------------------------------------------------------------------ inputs

_xy(d) = hasproperty(d, :x) ? (Float64(d.x), Float64(d.y)) : (Float64(d[1]), Float64(d[2]))
_brightness(d) = hasproperty(d, :flux) ? Float64(d.flux) : nothing

"""Indices of `dets` ordered from bright to faint (input order if they carry no flux)."""
function _det_order(dets)
    isempty(dets) && return Int[]
    _brightness(first(dets)) === nothing && return collect(eachindex(dets))
    sortperm([_brightness(d) for d in dets]; rev=true)
end

_star_radec(s) = (Float64(s.ra), Float64(s.dec))
_star_mag(s) = hasproperty(s, :phot_g_mean_mag) ? (isnan(s.phot_g_mean_mag) ? Inf : s.phot_g_mean_mag) : 0.0
_star_nparams(s::StarPosition) = s.nparams
_star_nparams(s::GaiaStar) = nparams(s)
_star_nparams(s) = 0

# ------------------------------------------------------------------------------------------------ geometry

"""Similarity (optionally with reflection x → −x) from points P (pixels) to Q: returns
(L::2×2, t, rms). Least squares (Umeyama-type, closed form)."""
function _similarity(P, Q, flip::Bool)
    n = length(P)
    s = flip ? -1.0 : 1.0
    px = [s * p[1] for p in P]; py = [p[2] for p in P]
    qx = [q[1] for q in Q]; qy = [q[2] for q in Q]
    mpx, mpy, mqx, mqy = sum(px) / n, sum(py) / n, sum(qx) / n, sum(qy) / n
    sxx = syy = sxy = syx = spp = 0.0
    for i in 1:n
        ax, ay = px[i] - mpx, py[i] - mpy
        bx, by = qx[i] - mqx, qy[i] - mqy
        sxx += ax * bx + ay * by           # a·b
        sxy += ax * by - ay * bx           # a×b
        spp += ax^2 + ay^2
    end
    spp > 0 || return nothing
    a, b = sxx / spp, sxy / spp            # q ≈ [a −b; b a] p
    L = [a -b; b a] * [s 0; 0 1]
    t = (mqx - (a * mpx - b * mpy), mqy - (b * mpx + a * mpy))
    r2 = 0.0
    for i in 1:n
        ux = L[1, 1] * P[i][1] + L[1, 2] * P[i][2] + t[1] - qx[i]
        uy = L[2, 1] * P[i][1] + L[2, 2] * P[i][2] + t[2] - qy[i]
        r2 += ux^2 + uy^2
    end
    (L, t, sqrt(r2 / n))
end

_apply(L, t, p) = (L[1, 1] * p[1] + L[1, 2] * p[2] + t[1], L[2, 1] * p[1] + L[2, 2] * p[2] + t[2])

"""Grid hash of 2-D points with cell size `h` for radius queries."""
struct _Grid
    h::Float64
    cells::Dict{Tuple{Int,Int},Vector{Int}}
    pts::Vector{NTuple{2,Float64}}
end
function _Grid(pts, h)
    cells = Dict{Tuple{Int,Int},Vector{Int}}()
    for (i, p) in enumerate(pts)
        (isfinite(p[1]) && isfinite(p[2])) || continue          # e.g. failed PSF fits: not in the grid
        push!(get!(cells, (floor(Int, p[1] / h), floor(Int, p[2] / h)), Int[]), i)
    end
    _Grid(h, cells, pts)
end

"""Nearest point of the grid within radius `r` (≤ cell size) of `p`: (index, distance) or (0, Inf)."""
function _nearest(g::_Grid, p, r)
    (isfinite(p[1]) && isfinite(p[2])) || return (0, Inf)
    cx, cy = floor(Int, p[1] / g.h), floor(Int, p[2] / g.h)
    best, dbest = 0, Inf
    for i in cx-1:cx+1, j in cy-1:cy+1
        idx = get(g.cells, (i, j), nothing)
        idx === nothing && continue
        for k in idx
            q = g.pts[k]
            d = hypot(q[1] - p[1], q[2] - p[2])
            d < dbest && d <= r && ((best, dbest) = (k, d))
        end
    end
    best, dbest
end

"""Number of points of P (pixels) that land within r of a point of the grid g under (L, t)."""
function _score(L, t, P, g, r)
    n = 0
    for p in P
        k, _ = _nearest(g, _apply(L, t, p), r)
        n += k > 0
    end
    n
end

# ------------------------------------------------------------------------------------------------ triangles

"""All triangles of the points (indices i<j<k) with invariants (b/a, c/a) of the sorted sides
a ≥ b ≥ c, the vertices ordered opposite to (a, b, c), and the longest side a."""
function _triangles(pts; minratio=0.1)
    n = length(pts)
    tris = Tuple{NTuple{3,Int},Float64,Float64,Float64}[]
    for i in 1:n-2, j in i+1:n-1, k in j+1:n
        v = (i, j, k)
        # side opposite to vertex v[m]
        d = (hypot(pts[j][1] - pts[k][1], pts[j][2] - pts[k][2]),
             hypot(pts[i][1] - pts[k][1], pts[i][2] - pts[k][2]),
             hypot(pts[i][1] - pts[j][1], pts[i][2] - pts[j][2]))
        o = sortperm(collect(d); rev=true)
        a, b, c = d[o[1]], d[o[2]], d[o[3]]
        a > 0 && c / a >= minratio || continue
        push!(tris, ((v[o[1]], v[o[2]], v[o[3]]), b / a, c / a, a))
    end
    sort!(tris; by=t -> t[2])
end

"""Candidate transforms from matched triangles, scored by the number of bright detections that
match; returns (L, t, score, ncandidates)."""
function _triangle_match(P, Q, gQ, Pscore; ntri_det, ntri_star, eps, scale, scale_tol, tol_px, flips)
    Pt = _triangles(P[1:min(ntri_det, end)])
    Qt = _triangles(Q[1:min(ntri_star, end)])
    best = (L=zeros(2, 2), t=(0.0, 0.0), score=0)
    ncand = 0
    (isempty(Pt) || isempty(Qt)) && return (best.L, best.t, best.score, ncand)
    qinv = [t[2] for t in Qt]
    for tp in Pt
        lo = searchsortedfirst(qinv, tp[2] - eps)
        for m in lo:length(Qt)
            tq = Qt[m]
            tq[2] > tp[2] + eps && break
            abs(tq[3] - tp[3]) <= eps || continue
            s = tq[4] / tp[4]
            if scale !== nothing
                abs(s / scale - 1) <= scale_tol || continue
            end
            Pv = [P[i] for i in tp[1]]
            Qv = [Q[i] for i in tq[1]]
            for fl in flips
                sim = _similarity(Pv, Qv, fl)
                sim === nothing && continue
                L, t, rms = sim
                rms <= 0.02 * tq[4] || continue
                ncand += 1
                sc = _score(L, t, Pscore, gQ, tol_px * s)
                sc > best.score && (best = (L=L, t=t, score=sc))
            end
        end
    end
    (best.L, best.t, best.score, ncand)
end

# ------------------------------------------------------------------------------------------------ voting

"""Known scale: rotation (+flip) search with translation voting; returns (L, t, score, ncandidates)."""
function _vote_match(P, Q, gQ, Pscore; scale, angles, flips, tol_px)
    h = 2 * tol_px * scale
    best = (L=zeros(2, 2), t=(0.0, 0.0), score=0)
    ncand = 0
    votes = Dict{Tuple{Int,Int},Int}()
    for fl in flips, θ in angles
        L = scale .* [cosd(θ) -sind(θ); sind(θ) cosd(θ)] * [fl ? -1.0 : 1.0 0.0; 0.0 1.0]
        empty!(votes)
        for p in P
            lp = _apply(L, (0.0, 0.0), p)
            for q in Q
                key = (floor(Int, (q[1] - lp[1]) / h), floor(Int, (q[2] - lp[2]) / h))
                votes[key] = get(votes, key, 0) + 1
            end
        end
        nbest, kbest = 0, (0, 0)
        for (k, n) in votes
            n > nbest && ((nbest, kbest) = (n, k))
        end
        nbest >= 3 || continue
        # refine the translation: mean of the differences in the winning cell and its neighbours
        sx = sy = 0.0; n = 0
        for p in P
            lp = _apply(L, (0.0, 0.0), p)
            for q in Q
                dx, dy = q[1] - lp[1], q[2] - lp[2]
                if abs(dx / h - (kbest[1] + 0.5)) <= 1 && abs(dy / h - (kbest[2] + 0.5)) <= 1
                    sx += dx; sy += dy; n += 1
                end
            end
        end
        t = (sx / n, sy / n)
        ncand += 1
        sc = _score(L, t, Pscore, gQ, tol_px * scale)
        sc > best.score && (best = (L=L, t=t, score=sc))
    end
    (best.L, best.t, best.score, ncand)
end

# ------------------------------------------------------------------------------------------------ refinement

"""Mutual nearest neighbours of all detections (pixels P) and stars (Q) within radius r under the
affine (A: 2×3)."""
function _crossmatch(A, P, gQ, r)
    nearest_star = Dict{Int,Tuple{Int,Float64}}()      # star → (det, dist)
    for (i, p) in enumerate(P)
        x = (A[1, 1] * p[1] + A[1, 2] * p[2] + A[1, 3], A[2, 1] * p[1] + A[2, 2] * p[2] + A[2, 3])
        k, d = _nearest(gQ, x, r)
        k == 0 && continue
        if !haskey(nearest_star, k) || d < nearest_star[k][2]
            nearest_star[k] = (i, d)
        end
    end
    sort!([(v[1], k) for (k, v) in nearest_star])
end

function _fit_affine(P, Q, pairs)
    n = length(pairs)
    X = Matrix{Float64}(undef, n, 3)
    Y = Matrix{Float64}(undef, n, 2)
    for (m, (i, j)) in enumerate(pairs)
        X[m, :] .= (P[i][1], P[i][2], 1.0)
        Y[m, :] .= Q[j]
    end
    C = X \ Y                                          # 3×2
    A = Matrix(permutedims(C))                         # 2×3
    R = Y - X * C
    A, R
end

# ------------------------------------------------------------------------------------------------ driver

"""
    match_gaia(dets, stars, ra0, dec0; scale=nothing, scale_tol=0.05, method=:auto,
               flips=(false, true), angles=0:0.5:359.5, tol=2.0, minradius=1.0, maxradius=nothing,
               ndet=30, nstar=100, ntri_det=12, ntri_star=35, eps=0.01, minmatch=6,
               center=nothing, maxiter=20) -> PlateMatch

Match image sources `dets` to Gaia `stars` near the tangent point (`ra0`, `dec0`) (degrees,
usually the header pointing, see [`frame_pointing`](@ref)) and fit an affine plate.

`dets` are [`Detection`](@ref)s, [`PSFFit`](@ref)s or anything with `x`, `y` (or `(x, y)` tuples);
sources with a `flux` are ranked by it, others are taken in the given order. `stars` are
[`StarPosition`](@ref)s (propagated to the epoch, preferable) or [`GaiaStar`](@ref)s, ranked by G.

Candidate transforms (similarity, with optional flip) come from
- `:triangles`: triangles of the `ntri_det` brightest sources and the `ntri_star` brightest stars
  with matching shape invariants (side ratios within `eps`), repeated with twice these numbers if
  that fails; works for unknown rotation, flip and scale (`scale`, if given, restricts the
  candidates to `scale_tol` relative deviation);
- `:vote`: needs `scale` (arcsec/px): brute force over `angles` (degrees) and `flips` with a 2-D
  histogram of translations.
`:auto` uses triangles and falls back to voting (if `scale` is known) when fewer than `minmatch`
of the `ndet` brightest sources agree. Each candidate is scored by the number of the `ndet`
brightest sources landing within `tol` pixels of one of the `nstar` brightest stars.

The best candidate is refined by an iterative mutual-nearest-neighbour cross-match of *all*
sources and stars with an affine fit; the match radius starts at `maxradius` pixels (default
`3 tol`) and shrinks to `max(3 rms, minradius)` (rms per coordinate). The pixel reference point is
`center` (default: mean source position). Throws an error if no candidate reaches `minmatch`.
"""
function match_gaia(dets, stars, ra0::Real, dec0::Real; scale::Union{Nothing,Real}=nothing, scale_tol::Real=0.05,
                    method::Symbol=:auto, flips=(false, true), angles=0:0.5:359.5, tol::Real=2.0,
                    minradius::Real=1.0, maxradius::Union{Nothing,Real}=nothing, ndet::Integer=30,
                    nstar::Integer=100, ntri_det::Integer=12, ntri_star::Integer=35, eps::Real=0.01,
                    minmatch::Integer=6, center=nothing, maxiter::Integer=20)
    method in (:auto, :triangles, :vote) || throw(ArgumentError("method must be :auto, :triangles or :vote"))
    method == :vote && scale === nothing && throw(ArgumentError("method=:vote needs the plate scale"))
    length(dets) >= 3 && length(stars) >= 3 || error("need at least 3 sources and 3 stars")
    xy = [_xy(d) for d in dets]
    x0, y0 = center === nothing ? (sum(first, xy) / length(xy), sum(last, xy) / length(xy)) : Float64.(center)
    P = [(p[1] - x0, p[2] - y0) for p in xy]
    Q = [tangent(_star_radec(s)..., ra0, dec0) for s in stars]
    pord = _det_order(dets)
    qord = sortperm([_star_mag(s) for s in stars])
    Pb = P[pord[1:min(ndet, end)]]
    Qb = Q[qord[1:min(nstar, end)]]

    # candidate transform; the scoring grid needs the cell size ≥ the match radius
    best, used, ncand = nothing, :none, 0
    if method in (:auto, :triangles)
        smax = scale === nothing ? 100.0 : scale * (1 + scale_tol)      # arcsec/px, for the grid only
        gQ = _Grid(Qb, max(tol * smax, 1e-3))
        # second pass with twice as many sources and stars (crowded with spurious sources, sparse
        # fields, bright stars outside the image)
        for f in (1, 2)
            f == 2 && length(P) <= ntri_det && length(Q) <= ntri_star && break
            L, t, sc, nc = _triangle_match(P[pord], Q[qord], gQ, Pb; ntri_det=f * ntri_det,
                                           ntri_star=f * ntri_star, eps, scale, scale_tol, tol_px=tol, flips)
            ncand += nc
            sc >= minmatch && ((best, used) = ((L, t, sc), :triangles); break)
        end
    end
    if best === nothing && scale !== nothing && method in (:auto, :vote)
        gQ = _Grid(Qb, tol * scale)
        L, t, sc, nc = _vote_match(Pb, Qb, gQ, Pb; scale, angles, flips, tol_px=tol)
        ncand += nc
        sc >= minmatch && ((best, used) = ((L, t, sc), :vote))
    end
    best === nothing && error("match_gaia: no transform with at least $minmatch matching sources " *
                              "($ncand candidates); check pointing, scale, the star list and `tol`")

    L, t, _ = best
    A = [L[1, 1] L[1, 2] t[1]; L[2, 1] L[2, 2] t[2]]
    _refine(A, P, Q, Float64(ra0), Float64(dec0), x0, y0; tol, minradius, maxradius, maxiter, method=used, ncand)
end

"""Iterative mutual-nearest-neighbour cross-match with affine fits and a shrinking radius, from the
start affine `A` (pixel offsets from (x0, y0) → standard coordinates in arcsec)."""
function _refine(A, P, Q, ra0, dec0, x0, y0; tol, minradius, maxradius, maxiter, method, ncand)
    s = sqrt(abs(A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]))
    r = (maxradius === nothing ? 3 * tol : Float64(maxradius)) * s       # arcsec
    rmin = minradius * s
    gQall = _Grid(Q, r)
    pairs = Tuple{Int,Int}[]
    R = zeros(0, 2)
    rms = NaN
    for _ in 1:maxiter
        newpairs = _crossmatch(A, P, gQall, r)
        length(newpairs) >= 3 || error("match_gaia: refinement lost the match ($(length(newpairs)) pairs)")
        A, R = _fit_affine(P, Q, newpairs)
        dof = max(2 * length(newpairs) - 6, 1)
        rms = sqrt(sum(abs2, R) / dof)
        rnew = max(3 * rms, rmin)
        converged = newpairs == pairs && rnew >= r * 0.99
        pairs = newpairs
        r = min(r, rnew)
        converged && break
    end
    # final cross-match at the final radius
    pairs = _crossmatch(A, P, gQall, r)
    A, R = _fit_affine(P, Q, pairs)
    rms = sqrt(sum(abs2, R) / max(2 * length(pairs) - 6, 1))

    Lin = A[:, 1:2]
    flipped = det(Lin) < 0
    LF = flipped ? Lin * [-1.0 0.0; 0.0 1.0] : Lin
    rotation = mod(atand(LF[2, 1] - LF[1, 2], LF[1, 1] + LF[2, 2]), 360.0)
    PlateMatch(ra0, dec0, x0, y0, A, pairs, R, rms, sqrt(abs(det(Lin))), rotation, flipped, method, ncand)
end

# ------------------------------------------------------------------------------------------------ reference stars

"""
    select_reference(m::PlateMatch, dets, stars; fwhm, isolation=3.0, blend_dmag=5.0,
                     min_params=5, ruwe_max=1.4) -> Vector{Int}

Indices into `m.pairs` of matched stars suitable as astrometric references:
- the source is not flagged (`status == :ok` for PSF fits; not `saturated`, not `edge`);
- the Gaia solution has at least `min_params` parameters (5 or 6; `min_params=2` admits
  two-parameter solutions, whose propagated positions rely on the proper-motion prior) and
  `ruwe < ruwe_max` (not required for two-parameter solutions, which have no RUWE);
- isolation: no other source and no other Gaia star (from all of `stars`, placed with the plate)
  within `isolation × fwhm` pixels; Gaia neighbours fainter by more than `blend_dmag` magnitudes
  are ignored. Blended groups are excluded because group fitting is not implemented.

Sources with non-finite positions (failed PSF fits) are never references and take no part in the
isolation test.
"""
function select_reference(m::PlateMatch, dets, stars; fwhm::Real, isolation::Real=3.0, blend_dmag::Real=5.0,
                          min_params::Integer=5, ruwe_max::Real=1.4)
    rlim = isolation * fwhm
    xy = [_xy(d) for d in dets]
    sxy = [sky_to_pixel(m, _star_radec(s)...) for s in stars]
    mags = [_star_mag(s) for s in stars]
    gdet = _Grid(xy, rlim)
    gstar = _Grid(sxy, rlim)
    keep = Int[]
    for (k, (i, j)) in enumerate(m.pairs)
        d, s = dets[i], stars[j]
        hasproperty(d, :status) && d.status != :ok && continue
        all(isfinite, xy[i]) || continue
        hasproperty(d, :saturated) && d.saturated && continue
        hasproperty(d, :edge) && d.edge && continue
        np = _star_nparams(s)
        np >= min_params || continue
        if np != 2
            ruwe = hasproperty(s, :ruwe) ? s.ruwe : NaN
            ruwe < ruwe_max || continue
        end
        _has_neighbour(gdet, xy[i], i, rlim) && continue
        _has_neighbour(gstar, sxy[j], j, rlim; mags, mag=mags[j], dmag=blend_dmag) && continue
        push!(keep, k)
    end
    keep
end

function _has_neighbour(g::_Grid, p, self, r; mags=nothing, mag=0.0, dmag=Inf)
    (isfinite(p[1]) && isfinite(p[2])) || return false
    cx, cy = floor(Int, p[1] / g.h), floor(Int, p[2] / g.h)
    for i in cx-1:cx+1, j in cy-1:cy+1
        idx = get(g.cells, (i, j), nothing)
        idx === nothing && continue
        for k in idx
            k == self && continue
            q = g.pts[k]
            hypot(q[1] - p[1], q[2] - p[2]) <= r || continue
            mags === nothing || mags[k] - mag <= dmag || continue
            return true
        end
    end
    false
end
