# Image basics: robust statistics, background map, source detection.
#
# Pixel convention (FITS): `img[x, y]` with x the first array index (NAXIS1, as read by FITSIO.jl);
# the centre of pixel (i, j) has coordinates (i, j), pixels extend ±0.5 around it.

"""
    robust_stats(v; nsigma=3.0, iter=5) -> (location, scale)

Iteratively σ-clipped median and MAD-based standard deviation (1.4826 MAD) of the finite values
of `v`. Returns `(NaN, NaN)` without finite values.
"""
function robust_stats(v; nsigma::Real=3.0, iter::Integer=5)
    x = Float64[a for a in v if isfinite(a)]
    isempty(x) && return (NaN, NaN)
    m = median(x)
    s = 1.4826 * median(abs.(x .- m))
    for _ in 1:iter
        s > 0 || break
        keep = filter(a -> abs(a - m) <= nsigma * s, x)
        length(keep) == length(x) && break
        x = keep
        m = median(x)
        s = 1.4826 * median(abs.(x .- m))
    end
    (m, s)
end

"""
    Background

Background level and noise (standard deviation per pixel) maps, same size as the image, from
[`background`](@ref).
"""
struct Background
    level::Matrix{Float64}
    rms::Matrix{Float64}
    box::Int
end

"""
    background(img; box=64, nsigma=3.0, filter=3) -> Background

Background map: σ-clipped median and MAD noise ([`robust_stats`](@ref)) in cells of about
`box`×`box` pixels, a `filter`×`filter` median filter over the cell grid (suppresses cells
dominated by bright stars), bilinear interpolation between cell centres, linear extrapolation
beyond the outer centres. The noise per cell is estimated from differences of adjacent pixels
(1.4826 MAD/√2), which is insensitive to gradients and smooth structure. Non-finite pixels are
ignored.
"""
function background(img::AbstractMatrix; box::Integer=64, nsigma::Real=3.0, filter::Integer=3)
    nx, ny = size(img)
    mx, my = max(1, round(Int, nx / box)), max(1, round(Int, ny / box))
    xs = round.(Int, range(0, nx; length=mx + 1))
    ys = round.(Int, range(0, ny; length=my + 1))
    L = fill(NaN, mx, my)
    S = fill(NaN, mx, my)
    for j in 1:my, i in 1:mx
        cell = view(img, xs[i]+1:xs[i+1], ys[j]+1:ys[j+1])
        L[i, j] = first(robust_stats(cell; nsigma=nsigma))
        S[i, j] = _diffnoise(cell)
    end
    gl = first(robust_stats(img; nsigma=nsigma))
    gs = _diffnoise(img)
    replace!(x -> isfinite(x) ? x : gl, L)
    replace!(x -> isfinite(x) && x > 0 ? x : gs, S)
    L, S = _medfilt(L, filter), _medfilt(S, filter)
    cx = [(xs[i] + 1 + xs[i+1]) / 2 for i in 1:mx]
    cy = [(ys[j] + 1 + ys[j+1]) / 2 for j in 1:my]
    Background(_bilinear(L, cx, cy, nx, ny), _bilinear(S, cx, cy, nx, ny), box)
end

"""Noise per pixel from differences of horizontally adjacent pixels: 1.4826 MAD(Δ)/√2."""
function _diffnoise(A)
    d = Float64[]
    for j in axes(A, 2), i in first(axes(A, 1)):last(axes(A, 1))-1
        a, b = A[i, j], A[i+1, j]
        isfinite(a) && isfinite(b) && push!(d, b - a)
    end
    isempty(d) && return NaN
    m = median(d)
    1.4826 * median(abs.(d .- m)) / sqrt(2)
end

"""Median filter of the cell grid; the grid is padded by point reflection (2A[1] − A[1+k]), so that
linear gradients pass unchanged also at the edges."""
function _medfilt(A, w)
    w <= 1 && return A
    h = w ÷ 2
    m, n = size(A)
    P = _oddpad(_oddpad(A, h, 1), h, 2)
    [median(vec(P[i:i+2h, j:j+2h])) for i in 1:m, j in 1:n]
end

"""Pad `A` by `h` along dimension `d` with point reflection about the edge values."""
function _oddpad(A, h, d)
    B = d == 1 ? A : permutedims(A)
    m, n = size(B)
    P = Matrix{Float64}(undef, m + 2h, n)
    for c in 1:n
        P[h+1:h+m, c] = B[:, c]
        for k in 1:h
            P[h+1-k, c] = 2B[1, c] - B[min(1 + k, m), c]
            P[h+m+k, c] = 2B[m, c] - B[max(m - k, 1), c]
        end
    end
    d == 1 ? P : permutedims(P)
end

function _bilinear(G, cx, cy, nx, ny)
    out = Matrix{Float64}(undef, nx, ny)
    ix = [_bracket(cx, x) for x in 1:nx]
    iy = [_bracket(cy, y) for y in 1:ny]
    for j in 1:ny, i in 1:nx
        (i1, i2, tx), (j1, j2, ty) = ix[i], iy[j]
        out[i, j] = (1 - tx) * (1 - ty) * G[i1, j1] + tx * (1 - ty) * G[i2, j1] +
                    (1 - tx) * ty * G[i1, j2] + tx * ty * G[i2, j2]
    end
    out
end

function _bracket(c, x)
    n = length(c)
    n == 1 && return (1, 1, 0.0)
    k = clamp(searchsortedlast(c, x), 1, n - 1)            # outside: linear extrapolation (t < 0 or > 1)
    (k, k + 1, (x - c[k]) / (c[k+1] - c[k]))
end

# ------------------------------------------------------------------------------------------------ detection

"""
    Detection

A detected source: position `x`, `y` (pixels, sub-pixel from the peak of the filtered image),
detection signal-to-noise `snr` of the matched filter, `peak` (maximum background-subtracted
pixel value nearby), `flux` (background-subtracted sum within a radius of one FWHM), and flags
`saturated` (a pixel at or above the saturation level within one FWHM) and `edge` (closer than
two FWHM to the image border).
"""
struct Detection
    x::Float64
    y::Float64
    snr::Float64
    peak::Float64
    flux::Float64
    saturated::Bool
    edge::Bool
end

"""
    detect(img; bkg=background(img), fwhm=3.0, nsigma=5.0, minsep=fwhm, border=2,
           saturation=Inf, passes=1, gain=1.0, sharplim=0.15) -> Vector{Detection}

Source detection with a matched filter: the background-subtracted image is convolved with a
normalised Gaussian of the given `fwhm` (pixels); local maxima of the filtered image whose
signal-to-noise (filtered value / (rms Σk²)) exceeds `nsigma` and that are the highest within
`minsep` pixels are detections. Pixels within `border` of the edge are skipped; non-finite pixels
count as background. Sorted by `flux`, brightest first. Refine positions with [`fit_psf`](@ref).

Single-pixel spikes (hot pixels, single-pixel cosmic-ray hits) are rejected: a source whose brightest pixel
exceeds the mean of its four neighbours by more than a factor 1/`sharplim` (all above background)
is dropped unless it is saturated. A Gaussian star with FWHM 1.5 px has a neighbour ratio of 0.3,
so the default 0.15 keeps all but strongly undersampled stars; `sharplim=0` disables the test.

With `passes=2` the detections of the first pass are fitted with a Gaussian PSF ([`fit_psf`](@ref),
`gain` in e⁻/ADU) and subtracted, and the residual image is searched again: this finds fainter
stars on the wings of brighter ones (which give no separate maximum in the filtered image).
"""
function detect(img::AbstractMatrix; bkg::Background=background(img), fwhm::Real=3.0, nsigma::Real=5.0,
                minsep::Real=fwhm, border::Integer=2, saturation::Real=Inf, passes::Integer=1, gain::Real=1.0,
                sharplim::Real=0.15)
    out = _detect(img, bkg, fwhm, nsigma, minsep, border, saturation, sharplim)
    for _ in 2:passes
        fits = [fit_psf(img, d.x, d.y; fwhm=fwhm, bkg=bkg, gain=gain, saturation=saturation) for d in out]
        res = subtract_psf(img, filter(f -> f.status === :ok, fits))
        new = _detect(res, bkg, fwhm, nsigma, minsep, border, saturation, sharplim)
        # keep new sources that are not residuals of known ones (at least minsep away)
        new = filter(n -> all(o -> hypot(o.x - n.x, o.y - n.y) > max(minsep, 1.0), out), new)
        isempty(new) && break
        out = sort!(vcat(out, new); by=o -> -o.flux)
    end
    out
end

function _detect(img, bkg, fwhm, nsigma, minsep, border, saturation, sharplim)
    nx, ny = size(img)
    d = [isfinite(img[i, j]) ? img[i, j] - bkg.level[i, j] : 0.0 for i in 1:nx, j in 1:ny]
    σk = fwhm / (2 * sqrt(2 * log(2)))
    R = max(1, ceil(Int, 3σk))
    k = [exp(-u^2 / (2σk^2)) for u in -R:R]
    k ./= sum(k)
    c = _conv2(d, k)
    norm = sum(abs2, k)                       # 2-D kernel k kᵀ: Σ K² = (Σ k²)²; σ_conv = rms Σ k²
    snr = c ./ (bkg.rms .* norm)
    r = max(1, round(Int, minsep))
    b = max(border, 1)
    cand = Tuple{Int,Int,Float64}[]
    for j in 1+b:ny-b, i in 1+b:nx-b
        s = snr[i, j]
        s > nsigma || continue
        s == maximum(@view snr[max(1, i - r):min(nx, i + r), max(1, j - r):min(ny, j + r)]) || continue
        push!(cand, (i, j, s))
    end
    sort!(cand; by=t -> -t[3])
    kept = Tuple{Int,Int,Float64}[]
    grid = Dict{Tuple{Int,Int},Vector{Int}}()  # kept candidates by cell of size r: O(n), not O(n²) (noise frames)
    for t in cand                              # flat tops (saturation) give equal maxima: keep the first
        ci, cj = fld(t[1], r), fld(t[2], r)
        near = false
        for gj in cj-1:cj+1, gi in ci-1:ci+1
            for q in get(grid, (gi, gj), ())
                o = kept[q]
                hypot(o[1] - t[1], o[2] - t[2]) <= r && (near = true; break)
            end
            near && break
        end
        near && continue
        push!(kept, t)
        push!(get!(() -> Int[], grid, (ci, cj)), length(kept))
    end
    ra = max(1.0, fwhm)
    out = Detection[]
    for (i, j, s) in kept
        dx = (1 < i < nx) ? _parabola(snr[i-1, j], snr[i, j], snr[i+1, j]) : 0.0
        dy = (1 < j < ny) ? _parabola(snr[i, j-1], snr[i, j], snr[i, j+1]) : 0.0
        x, y = i + dx, j + dy
        flux = 0.0
        peak = -Inf
        ip, jp = i, j
        sat = false
        R2 = ceil(Int, ra)
        for jj in max(1, j - R2):min(ny, j + R2), ii in max(1, i - R2):min(nx, i + R2)
            hypot(ii - x, jj - y) <= ra || continue
            flux += d[ii, jj]
            d[ii, jj] > peak && ((peak, ip, jp) = (d[ii, jj], ii, jj))
            isfinite(img[ii, jj]) && img[ii, jj] >= saturation && (sat = true)
        end
        if sharplim > 0 && !sat && 1 < ip < nx && 1 < jp < ny && peak > 0
            neigh = (d[ip-1, jp] + d[ip+1, jp] + d[ip, jp-1] + d[ip, jp+1]) / 4
            neigh < sharplim * peak && continue                      # hot pixel / cosmic-ray hit
        end
        edge = min(x - 1, y - 1, nx - x, ny - y) < 2fwhm
        push!(out, Detection(x, y, s, peak, flux, sat, edge))
    end
    sort!(out; by=o -> -o.flux)
end

_parabola(a, b, c) = (den = a - 2b + c; den < 0 ? clamp(0.5 * (a - c) / den, -0.5, 0.5) : 0.0)

"""Separable convolution with the 1-D kernel `k` along both axes, zero padding."""
function _conv2(d, k)
    nx, ny = size(d)
    R = (length(k) - 1) ÷ 2
    t = zeros(nx, ny)
    for j in 1:ny, i in 1:nx
        s = 0.0
        for u in max(-R, 1 - i):min(R, nx - i)
            s += k[u+R+1] * d[i+u, j]
        end
        t[i, j] = s
    end
    out = zeros(nx, ny)
    for j in 1:ny, i in 1:nx
        s = 0.0
        for u in max(-R, 1 - j):min(R, ny - j)
            s += k[u+R+1] * t[i, j+u]
        end
        out[i, j] = s
    end
    out
end

