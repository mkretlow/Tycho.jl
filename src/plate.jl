# Plate reduction (M4): standard coordinates of Gaia reference stars as a function of pixel
# position, fitted by generalised least squares with per-star 2×2 covariances (Gaia, propagated and
# projected, plus PSF position errors mapped through the plate) and an additive error floor
# estimated by restricted maximum likelihood. Polynomial plate models (linear six-constant up to degree 5)
# with optional radial-distortion, magnitude, colour and differential-colour-refraction terms (free or
# from a DCRCalibration, per-star zenith direction);
# outlier rejection on the Mahalanobis distance; model selection by BIC. Target positions with
# full covariance.

const PLATE_BASES = (:linear, :quadratic, :cubic)
const PLATE_TERMS = (:radial, :mag, :color, :dcr)

"""Solar Gaia colour BP−RP (Casagrande & VandenBerg 2018: 0.82), the default colour of asteroids."""
const SOLAR_BP_RP = 0.82

"""Polynomial plate models by name; an integer degree 1–5 is accepted as well."""
const PLATE_DEGREES = (linear=1, quadratic=2, cubic=3, quartic=4, quintic=5)

_degree(base::Symbol) = haskey(PLATE_DEGREES, base) ? PLATE_DEGREES[base] :
    throw(ArgumentError("unknown plate model $base (use $(join(keys(PLATE_DEGREES), ", ")) or a degree 1–5)"))
function _base_symbol(b)
    b isa Symbol && (_degree(b); return b)
    b isa Integer && 1 <= b <= 5 && return keys(PLATE_DEGREES)[b]
    throw(ArgumentError("unknown plate model $b (use $(join(keys(PLATE_DEGREES), ", ")) or a degree 1–5)"))
end
_nbase(base::Symbol) = (d = _degree(base); (d + 1) * (d + 2) ÷ 2)

"""
    DCRCalibration(coeffs; cut=Inf, sigma=0.05, label="")

Differential colour refraction law of one telescope, camera and filter: the displacement of a source
of colour `c` (Gaia BP−RP) towards the zenith, per unit tan z, in arcsec,

    R(c) = Σₖ coeffs[k] min(c, cut)^k        (k = 1, 2, …)

(sign convention of Lu et al. 2025: observed − true, positive towards the zenith; red sources are
refracted less, so R decreases with `c`). A constant part is absorbed by the plate. Above `cut` the
displacement stays constant (SDSS uses such cuts in blue bands). `sigma` is the relative uncertainty
of the scale of R, used as the prior width by `fit_plate(...; dcr_mode=:prior)`; it covers the
temperature and pressure dependence (±4 %, Monet et al. 1992) and calibration errors.

Example: 0.8 m f/10 telescope, clear filter, back-illuminated CCD (Lu et al. 2025, MNRAS 542, 1056):
`DCRCalibration([-0.1893, 0.0215])`; after a camera change −0.1703, 0.01887 (Jiang et al. 2026).
"""
struct DCRCalibration
    coeffs::Vector{Float64}
    cut::Float64
    sigma::Float64
    label::String
end
DCRCalibration(coeffs; cut::Real=Inf, sigma::Real=0.05, label::AbstractString="") =
    DCRCalibration(collect(Float64, coeffs), Float64(cut), Float64(sigma), String(label))

"""    (cal::DCRCalibration)(color) -> R in arcsec per unit tan z"""
function (cal::DCRCalibration)(color::Real)
    c = min(Float64(color), cal.cut)
    r, p = 0.0, 1.0
    for a in cal.coeffs
        p *= c
        r += a * p
    end
    r
end

Base.show(io::IO, c::DCRCalibration) =
    print(io, "DCRCalibration(", c.coeffs, isfinite(c.cut) ? ", cut=$(c.cut)" : "", ", sigma=", c.sigma,
          isempty(c.label) ? "" : ", \"$(c.label)\"", ")")

# DCR options of a fit: calibration (or nothing), mode (:free, :prior, :fixed), degree of the free law
const _NODCR = (cal=nothing, mode=:free, degree=1)

function _nterm(t::Symbol, dcr=_NODCR)
    t === :radial && return 1
    t === :mag && return 2
    t === :color && return 2
    t === :dcr && return dcr.cal === nothing ? dcr.degree : dcr.mode === :fixed ? 0 : 1
    throw(ArgumentError("unknown plate term $t (use :radial, :mag, :color or :dcr)"))
end

"""Monomials u^(k−j) v^j by total degree k = 0…d (order 1, u, v, u², uv, v², u³, …)."""
function _base_columns!(row, base, u, v)
    d = _degree(base)
    c = 0
    for k in 0:d, j in 0:k
        c += 1
        row[c] = u^(k - j) * v^j
    end
    row
end

function _monomial_names(d)
    sup = Dict(1 => "", 2 => "²", 3 => "³", 4 => "⁴", 5 => "⁵")
    names = String[]
    for k in 0:d, j in 0:k
        a, b = k - j, j
        push!(names, k == 0 ? "1" : (a > 0 ? "u" * sup[a] : "") * (b > 0 ? "v" * sup[b] : ""))
    end
    names
end

function _param_names(base, terms, dcr=_NODCR)
    b = _monomial_names(_degree(base))
    names = vcat(["xi:" * s for s in b], ["eta:" * s for s in b])
    for t in terms
        t === :radial && push!(names, "radial k")
        t === :mag && append!(names, ["xi:mag", "eta:mag"])
        t === :color && append!(names, ["xi:color", "eta:color"])
        if t === :dcr
            if dcr.cal === nothing
                append!(names, dcr.degree == 1 ? ["dcr"] : ["dcr", "dcr²"])
            elseif dcr.mode !== :fixed
                push!(names, "dcr scale")
            end
        end
    end
    names
end

"""Zenith direction per unit tan z in the tangent plane, (Z_X, Z_Y) = tan z (sin q, cos q), for
(`ra`, `dec`) in degrees; `zen` = (latitude, observed hour angle, ra, observed dec, dec) of the
field centre (NaN: no geometry). Hour angle and declination are offset from the centre's observed
values (Monet et al. 1992; Lu et al. 2025, eq. 2)."""
function _zenith_tangent(zen, ra, dec)
    isnan(zen[1]) && return (0.0, 0.0)
    lat, ha_c, ra_c, dobs_c, dec_c = zen
    h = ha_c - (mod(ra - ra_c + 180, 360) - 180)
    d = dobs_c + (dec - dec_c)
    cz = sind(lat) * sind(d) + cosd(lat) * cosd(d) * cosd(h)
    (cosd(lat) * sind(h) / cz, (sind(lat) * cosd(d) - cosd(lat) * sind(d) * cosd(h)) / cz)
end

"""DCR offset of a star with colour `color` that is not fitted (`:fixed` calibration): −R(c) (Z_X, Z_Y)."""
_dcr_offset(dcr, color, zx, zy) =
    dcr.cal !== nothing && dcr.mode === :fixed ? (r = -dcr.cal(color); (r * zx, r * zy)) : (0.0, 0.0)

"""
    PlateSolution

Result of [`fit_plate`](@ref). Standard coordinates (arcsec) about (`ra0`, `dec0`) are modelled as
polynomials (total degree 1–5, `base`) of the normalised pixel coordinates `u = (x − x0)/norm`, `v = (y − y0)/norm` (separate
coefficients for xi and eta) plus optional terms:
- `:radial`: k ρ² (ξ', η')/R², with (ξ', η') = linear part of the match applied to the pixel offsets
  from `radial_center` (the optical axis; default the pixel reference point), ρ² = ξ'² + η'², R = `radius`;
  only with linear and quadratic bases (cubic and higher polynomials contain it),
- `:mag`: (G − `mag_ref`) per coordinate (magnitude equation),
- `:color`: (BP−RP − `color_ref`) per coordinate,
- `:dcr`: differential colour refraction along the direction to the zenith, tan z (sin q, cos q)
  computed per star (Z_X, Z_Y). Without a calibration: d (BP−RP − `color_ref`) (`dcr_degree=1`,
  parameter "dcr") or additionally d₂ (BP−RP − `color_ref`)² ("dcr²"); with a
  [`DCRCalibration`](@ref) R: −s R(BP−RP) with the scale s fitted ("dcr scale"; `:free`, `:prior`)
  or s = 1 (`:fixed`, no parameter). The zenith distance `zd` and parallactic angle `q` of the
  field centre are stored for reference.

Fields: `base`, `terms`, `names`, `coef`, `cov` (parameter covariance), `floor` (additive error
per coordinate, arcsec, REML estimate), `refs` (indices into `match.pairs` used),
`rejected` (indices rejected as outliers), `residuals` (n×2, catalogue − plate, arcsec), `rms` (per
coordinate, arcsec), `chi2`, `dof`, `bic`, `zeropoint` (G = zeropoint − 2.5 log10 flux, NaN without
fluxes), `comparison` (all candidate models: base, terms, k, bic, floor, rms, n), the geometry
(`ra0`, `dec0`, `x0`, `y0`, `norm`, `radius`, `radial_center`, `linear` 2×2 pixel→arcsec of the match),
the DCR options (`dcr` calibration or `nothing`, `dcr_mode`, `dcr_degree`, `zenith` geometry of the
field centre) and `match`.
"""
struct PlateSolution
    base::Symbol
    terms::Vector{Symbol}
    names::Vector{String}
    coef::Vector{Float64}
    cov::Matrix{Float64}
    floor::Float64
    refs::Vector{Int}
    rejected::Vector{Int}
    residuals::Matrix{Float64}
    rms::Float64
    chi2::Float64
    dof::Int
    bic::Float64
    zeropoint::Float64
    mag_ref::Float64
    color_ref::Float64
    zd::Float64
    q::Float64
    ra0::Float64
    dec0::Float64
    x0::Float64
    y0::Float64
    norm::Float64
    radius::Float64
    radial_center::NTuple{2,Float64}
    linear::Matrix{Float64}
    comparison::Vector{NamedTuple}
    dcr::Union{Nothing,DCRCalibration}
    dcr_mode::Symbol
    dcr_degree::Int
    zenith::NTuple{5,Float64}
    match::PlateMatch
end

_dcrspec(s::PlateSolution) = (cal=s.dcr, mode=s.dcr_mode, degree=s.dcr_degree)

function Base.show(io::IO, s::PlateSolution)
    t = isempty(s.terms) ? "" : "+" * join(s.terms, "+")
    @printf(io, "PlateSolution(%s%s, %d refs, %d rejected, rms=%.3f″, floor=%.3f″, χ²/dof=%.2f)",
            s.base, t, length(s.refs), length(s.rejected), s.rms, s.floor, s.chi2 / max(s.dof, 1))
end

# ------------------------------------------------------------------------------------------------ data

"""Per-reference data for the plate fit."""
struct _RefData
    u::Vector{Float64}
    v::Vector{Float64}
    y::Matrix{Float64}            # n×2 catalogue standard coordinates (arcsec)
    C::Vector{Matrix{Float64}}    # 2×2 known covariance (arcsec²): Gaia + mapped PSF errors
    xa::Vector{Float64}           # linear-plate offsets from the radial centre (for :radial)
    ya::Vector{Float64}
    mag::Vector{Float64}
    color::Vector{Float64}
    zx::Vector{Float64}           # zenith direction per unit tan z (for :dcr)
    zy::Vector{Float64}
end

_pixcov(d) = hasproperty(d, :var_x) ? [d.var_x d.cov_xy; d.cov_xy d.var_y] : zeros(2, 2)

function _refdata(m::PlateMatch, sources, stars, idx, norm, L, rc, zen)
    n = length(idx)
    u, v, xa, ya, zx, zy = zeros(n), zeros(n), zeros(n), zeros(n), zeros(n), zeros(n)
    y = zeros(n, 2)
    C = Vector{Matrix{Float64}}(undef, n)
    mag, color = zeros(n), zeros(n)
    for (k, pk) in enumerate(idx)
        i, j = m.pairs[pk]
        s = stars[j]
        s isa StarPosition || throw(ArgumentError("fit_plate needs StarPositions (use propagate)"))
        x, yy = _xy(sources[i])
        u[k], v[k] = (x - m.x0) / norm, (yy - m.y0) / norm
        t = tangent(s, m.ra0, m.dec0)
        y[k, 1], y[k, 2] = t.xi, t.eta
        Cp = _pixcov(sources[i])
        C[k] = t.cov + L * Cp * L'
        xa[k], ya[k] = L * [x - rc[1], yy - rc[2]]
        mag[k] = s.phot_g_mean_mag
        color[k] = s.bp_rp
        zx[k], zy[k] = _zenith_tangent(zen, s.ra, s.dec)
    end
    _RefData(u, v, y, C, xa, ya, mag, color, zx, zy)
end

"""Design rows (2×k) of one star."""
function _design(base, terms, u, v, xa, ya, mag, color, zx, zy, geo)
    nb = _nbase(base)
    k = 2nb + sum(t -> _nterm(t, geo.dcr), terms; init=0)
    X = zeros(2, k)
    row = zeros(nb)
    _base_columns!(row, base, u, v)
    X[1, 1:nb] .= row
    X[2, nb+1:2nb] .= row
    c = 2nb
    for t in terms
        if t === :radial
            r2 = (xa^2 + ya^2) / geo.radius^2
            X[1, c+1] = xa * r2; X[2, c+1] = ya * r2
            c += 1
        elseif t === :mag
            X[1, c+1] = mag - geo.mag_ref; X[2, c+2] = mag - geo.mag_ref
            c += 2
        elseif t === :color
            X[1, c+1] = color - geo.color_ref; X[2, c+2] = color - geo.color_ref
            c += 2
        else # :dcr
            dcr = geo.dcr
            if dcr.cal === nothing
                f = color - geo.color_ref
                X[1, c+1] = f * zx; X[2, c+1] = f * zy
                c += 1
                if dcr.degree == 2
                    X[1, c+1] = f^2 * zx; X[2, c+1] = f^2 * zy
                    c += 1
                end
            elseif dcr.mode !== :fixed
                f = -dcr.cal(color)
                X[1, c+1] = f * zx; X[2, c+1] = f * zy
                c += 1
            end
        end
    end
    X
end

# ------------------------------------------------------------------------------------------------ GLS

"""GLS fit for a given floor s: returns (coef, cov, r (n×2), chi2, m2lnL, d2 (Mahalanobis²))."""
function _gls(Xs, D::_RefData, sel, s; prior=nothing)
    n = length(sel)
    k = size(Xs[1], 2)
    np = prior === nothing ? 0 : 1
    A = zeros(2n + np, k)
    b = zeros(2n + np)
    Ws = Vector{Matrix{Float64}}(undef, n)
    logdet_sum = 0.0
    for (m, i) in enumerate(sel)
        V = D.C[i] + (s^2 + 1e-12) * I            # jitter: sources without covariances
        F = cholesky(Symmetric(V); check=false)
        issuccess(F) || return nothing
        logdet_sum += logdet(F)
        Linv = inv(F.L)                       # whitening: Linv * V * Linv' = I
        Ws[m] = Linv
        A[2m-1:2m, :] .= Linv * Xs[i]
        b[2m-1:2m] .= Linv * D.y[i, :]
    end
    if prior !== nothing                      # Gaussian prior (mean, sigma) on the last parameter
        A[end, k] = 1 / prior[2]
        b[end] = prior[1] / prior[2]
    end
    Q = qr(A)
    coef = Q \ b
    R = Q.R
    Rinv = inv(UpperTriangular(R))
    cov = Rinv * Rinv'
    r = zeros(n, 2)
    d2 = zeros(n)
    for (m, i) in enumerate(sel)
        ri = D.y[i, :] - Xs[i] * coef
        r[m, :] .= ri
        w = Ws[m] * ri
        d2[m] = sum(abs2, w)
    end
    chi2 = sum(d2)
    m2lnL = chi2 + logdet_sum + 2n * log(2π)
    prior === nothing || (m2lnL += ((coef[k] - prior[1]) / prior[2])^2)
    # restricted likelihood (REML): + log det(XᵀWX), removes the bias of the ML floor estimate
    m2lnL_reml = m2lnL + 2 * sum(log ∘ abs, diag(R))
    (; coef, cov=Matrix(Symmetric(cov)), r, chi2, m2lnL, m2lnL_reml, d2)
end

"""GLS with the floor s fitted by restricted maximum likelihood (REML; grid in log s, golden-section
refinement), or fixed if `floorspec` is a number."""
function _gls_ml(Xs, D, sel, floorspec; prior=nothing)
    floorspec isa Real && return (_gls(Xs, D, sel, Float64(floorspec); prior), Float64(floorspec))
    f0 = _gls(Xs, D, sel, 0.0; prior)
    rms = sqrt(sum(abs2, f0.r) / length(f0.r))
    smax = max(5rms, 1e-6)
    grid = vcat(0.0, exp.(range(log(1e-4 * smax), log(smax); length=40)))
    vals = [(g = _gls(Xs, D, sel, s; prior); g === nothing ? Inf : g.m2lnL_reml) for s in grid]
    k = argmin(vals)
    lo, hi = grid[max(k - 1, 1)], grid[min(k + 1, end)]
    φ = (sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - φ * (b - a), a + φ * (b - a)
    fc, fd = _gls(Xs, D, sel, c; prior).m2lnL_reml, _gls(Xs, D, sel, d; prior).m2lnL_reml
    for _ in 1:40
        if fc < fd
            b, d, fd = d, c, fc
            c = b - φ * (b - a); fc = _gls(Xs, D, sel, c; prior).m2lnL_reml
        else
            a, c, fc = c, d, fd
            d = a + φ * (b - a); fd = _gls(Xs, D, sel, d; prior).m2lnL_reml
        end
    end
    s = (a + b) / 2
    vals[k] < min(fc, fd) && (s = grid[k])
    (_gls(Xs, D, sel, s; prior), s)
end

"""Robust fit: iteratively drop the worst star while its Mahalanobis distance exceeds the
threshold, up to `maxreject` of the stars."""
function _robust(Xs, D, sel, floorspec, thr, maxreject; prior=nothing)
    sel = copy(sel)
    rejected = Int[]
    nmax = floor(Int, maxreject * length(sel))
    while true
        g, s = _gls_ml(Xs, D, sel, floorspec; prior)
        dmax, kmax = findmax(g.d2)
        if dmax > thr && length(rejected) < nmax && length(sel) > 3
            push!(rejected, sel[kmax])
            deleteat!(sel, kmax)
        else
            return g, s, sel, rejected
        end
    end
end

# ------------------------------------------------------------------------------------------------ driver

function _subsets(terms)
    out = [Symbol[]]
    for t in terms
        out = vcat(out, [vcat(o, t) for o in out])
    end
    out
end

"""
    fit_plate(match, sources, stars; refs=nothing, fwhm=nothing, models=(:linear, :quadratic, :cubic),
              terms=(), select_terms=true, time=nothing, site=nothing, atmosphere=Atmosphere(),
              dcr=nothing, dcr_mode=:prior, dcr_degree=1, color_ref=SOLAR_BP_RP,
              floor=:fit, kappa=3.0, maxreject=0.2, minratio=3.0, radial_center=nothing) -> PlateSolution

Plate reduction against Gaia for the pairs of a [`PlateMatch`](@ref) (from [`match_gaia`](@ref)
with the same `sources` and `stars`; `stars` must be [`StarPosition`](@ref)s at the epoch of the
frame).

Reference stars: `refs` (indices into `match.pairs`), by default [`select_reference`](@ref) with
`fwhm` (default: median `fwhm` of the sources). Each star contributes its Gaia position covariance
(projected with [`tangent`](@ref)) plus its pixel covariance (PSF fit) mapped with the linear part
of the match; an additive error floor per coordinate (`floor=:fit`: restricted maximum likelihood, REML; or a
number in arcsec) absorbs centroiding errors not described by the PSF covariances (seeing, unresolved
companions, …). The fit is generalised least squares with 2×2 weights.

Models: every base in `models` (`:linear`, `:quadratic`, `:cubic`, `:quartic`, `:quintic`, or the
degree 1–5; full polynomials in u, v of that total degree with separate coefficients for xi and
eta, i.e. 6, 12, 20, 30, 42 plate constants) combined with every subset of `terms` (or with all `terms` if
`select_terms=false`), see [`PlateSolution`](@ref) for the terms. Stars without BP−RP are not used
when colour terms are present; `color_ref` is the reference colour of the `:color` and free `:dcr`
terms (a number, default solar, or `:median` of the references). Candidates with fewer than
`minratio` equations per parameter are skipped. `radial_center` (pixels) is the centre of the
radial distortion, normally the image centre.

Differential colour refraction (`:dcr`) needs `time` (UTC `DateTime`) and `site`; the zenith
direction tan z (sin q, cos q) is computed per star from the observed hour angle and declination
of the field centre ([`observed_place`](@ref) with `atmosphere`). Without a calibration the colour
law is fitted freely, linear (`dcr_degree=1`) or quadratic (`dcr_degree=2`) in BP−RP, and BIC
decides whether it is kept. With `dcr` = [`DCRCalibration`](@ref) (implies `:dcr`):
- `dcr_mode=:prior` (default): the scale of the calibrated law is fitted with the Gaussian prior
  N(1, `dcr.sigma`) and the term is part of every candidate model;
- `dcr_mode=:fixed`: the calibrated offsets are applied as they are (no parameter; the calibration
  uncertainty is then not propagated to targets);
- `dcr_mode=:free`: the scale is fitted without prior and selected by BIC like other terms.
A single frame constrains a free DCR law only through the colour spread of the references and tan z;
near the meridian and at small zenith distances use a calibration.

Procedure: outlier rejection (stars with Mahalanobis distance above the 2-D equivalent of `kappa`
σ, one at a time, at most `maxreject` of the stars) with the most complex admissible candidate;
selection of the model with the lowest BIC (−2 ln L + k ln N, k including the floor) on the
remaining stars; final rejection and fit with the selected model starting again from all
references.
"""
function fit_plate(m::PlateMatch, sources, stars; refs=nothing, fwhm=nothing, models=PLATE_BASES, terms=(),
                   select_terms::Bool=true, time=nothing, site=nothing, atmosphere::Atmosphere=Atmosphere(),
                   dcr::Union{Nothing,DCRCalibration}=nothing, dcr_mode::Symbol=:prior, dcr_degree::Integer=1,
                   color_ref=SOLAR_BP_RP, floor=:fit, kappa::Real=3.0, maxreject::Real=0.2, minratio::Real=3.0,
                   radial_center=nothing)
    floor === :fit || floor isa Real || throw(ArgumentError("floor must be :fit or a number (arcsec)"))
    dcr_mode in (:free, :prior, :fixed) || throw(ArgumentError("dcr_mode must be :free, :prior or :fixed"))
    dcr_degree in (1, 2) || throw(ArgumentError("dcr_degree must be 1 or 2"))
    color_ref === :median || color_ref isa Real || throw(ArgumentError("color_ref must be a number or :median"))
    dcr !== nothing && dcr_mode === :prior && !(dcr.sigma > 0) &&
        throw(ArgumentError("dcr_mode=:prior needs dcr.sigma > 0 (use :fixed for an exact law)"))
    terms = collect(Symbol, terms)
    dcr !== nothing && !(:dcr in terms) && push!(terms, :dcr)
    foreach(_nterm, terms)
    unique!(terms)
    terms = vcat(filter(!=(:dcr), terms), filter(==(:dcr), terms))   # :dcr last (prior on the last parameter)
    spec = (cal=dcr, mode=dcr_mode, degree=Int(dcr_degree))
    forced_dcr = dcr !== nothing && dcr_mode !== :free && :dcr in terms
    models = map(_base_symbol, collect(models))
    if refs === nothing
        fw = fwhm
        if fw === nothing
            ws = [d.fwhm for d in sources if hasproperty(d, :fwhm) && isfinite(d.fwhm)]
            isempty(ws) && throw(ArgumentError("give `fwhm` or `refs` (sources have no fwhm)"))
            fw = median(ws)
        end
        refs = select_reference(m, sources, stars; fwhm=fw)
    end
    refs = collect(Int, refs)
    needs_color = any(in((:color, :dcr)), terms)
    needs_color && filter!(k -> isfinite(stars[m.pairs[k][2]].bp_rp), refs)
    :mag in terms && filter!(k -> isfinite(stars[m.pairs[k][2]].phot_g_mean_mag), refs)
    length(refs) >= 4 || error("fit_plate: only $(length(refs)) reference stars")

    # zenith geometry of the field centre (for :dcr)
    zd, q = NaN, NaN
    zen = (NaN, NaN, NaN, NaN, NaN)
    if :dcr in terms
        (time isa DateTime && site isa Site) || throw(ArgumentError(":dcr needs `time` (DateTime) and `site`"))
        ra_c, dec_c = pixel_to_sky(m, m.x0, m.y0)
        o = observed_place(ra_c, dec_c, time, site; atmosphere)
        zd = o.zd
        q = rad2deg(ERFA.hd2pa(deg2rad(o.ha), deg2rad(o.dec), deg2rad(site.lat)))
        zen = (site.lat, o.ha, ra_c, o.dec, dec_c)
    end

    L = m.affine[:, 1:2]
    xy = [_xy(sources[m.pairs[k][1]]) for k in refs]
    norm = max(maximum(abs(p[1] - m.x0) for p in xy), maximum(abs(p[2] - m.y0) for p in xy), 1.0)
    rc = radial_center === nothing ? (m.x0, m.y0) : (Float64(radial_center[1]), Float64(radial_center[2]))
    D = _refdata(m, sources, stars, refs, norm, L, rc, zen)
    radius = norm * m.scale
    if :dcr in terms && dcr !== nothing && dcr_mode === :fixed      # calibrated offsets, not fitted
        for i in eachindex(D.u)
            ox, oy = _dcr_offset(spec, D.color[i], D.zx[i], D.zy[i])
            D.y[i, 1] -= ox; D.y[i, 2] -= oy
        end
    end

    mag_ref = :mag in terms ? median(D.mag) : 0.0
    color_ref = !needs_color ? 0.0 : color_ref === :median ? median(D.color) : Float64(color_ref)
    geo = (; radius, mag_ref, color_ref, dcr=spec)
    prior = forced_dcr && dcr_mode === :prior ? (1.0, dcr.sigma) : nothing

    zeropoint = let f = [_brightness(sources[m.pairs[k][1]]) for k in refs]
        ok = [x !== nothing && x > 0 for x in f]
        any(ok) ? median(D.mag[ok] .+ 2.5 .* log10.(Float64.(f[ok]))) : NaN
    end

    # candidates (a calibrated :dcr with :prior/:fixed is part of every candidate)
    selectable = forced_dcr ? filter(!=(:dcr), terms) : terms
    tsets = select_terms ? _subsets(selectable) : [selectable]
    forced_dcr && (tsets = [vcat(t, :dcr) for t in tsets])
    # the radial term k ρ² (ξ′, η′) is a cubic polynomial in the pixel coordinates: it lies in the span of
    # bases of degree ≥ 3 (singular design), so it is only combined with linear and quadratic plates
    cands = [(base=b, terms=t) for b in models for t in tsets if !(:radial in t && _degree(b) >= 3)]
    isempty(cands) && throw(ArgumentError(":radial needs a linear or quadratic plate model (cubic and higher contain it)"))
    nref = length(refs)
    k_of(c) = 2_nbase(c.base) + sum(t -> _nterm(t, spec), c.terms; init=0) + (floor === :fit)
    admissible = filter(c -> 2nref >= minratio * k_of(c), cands)
    isempty(admissible) && error("fit_plate: too few reference stars ($nref) for the candidate models")
    thr = -2 * log(_erfc_scalar(kappa / sqrt(2)))          # χ²(2 dof) quantile equivalent to kappa σ
    design(c) = [_design(c.base, c.terms, D.u[i], D.v[i], D.xa[i], D.ya[i], D.mag[i], D.color[i],
                         D.zx[i], D.zy[i], geo) for i in 1:nref]
    allsel = collect(1:nref)

    cmax = admissible[argmax(map(k_of, admissible))]
    _, _, clean, _ = _robust(design(cmax), D, allsel, floor, thr, maxreject; prior)

    comparison = NamedTuple[]
    best, bestbic = nothing, Inf
    for c in admissible
        2length(clean) >= minratio * k_of(c) || continue
        g, s = _gls_ml(design(c), D, clean, floor; prior)
        bic = g.m2lnL + k_of(c) * log(2length(clean))
        rms = sqrt(sum(abs2, g.r) / max(2length(clean) - (k_of(c) - (floor === :fit)), 1))
        push!(comparison, (base=c.base, terms=c.terms, k=k_of(c), bic=bic, floor=s, rms=rms, n=length(clean)))
        bic < bestbic && ((best, bestbic) = (c, bic))
    end

    Xs = design(best)
    g, s, sel, rej = _robust(Xs, D, allsel, floor, thr, maxreject; prior)
    kfit = k_of(best)
    dof = 2length(sel) - (kfit - (floor === :fit))
    rms = sqrt(sum(abs2, g.r) / max(dof, 1))
    bic = g.m2lnL + kfit * log(2length(sel))
    PlateSolution(best.base, best.terms, _param_names(best.base, best.terms, spec), g.coef, g.cov, s,
                  refs[sel], refs[rej], g.r, rms, g.chi2, dof, bic, zeropoint, mag_ref, color_ref, zd, q,
                  m.ra0, m.dec0, m.x0, m.y0, norm, radius, rc, Matrix(L), comparison,
                  dcr, dcr_mode, Int(dcr_degree), zen, m)
end

_erfc_scalar(x) = 1 - _erf(x)

# ------------------------------------------------------------------------------------------------ targets

"""
    solve_target(sol::PlateSolution, x, y; pixcov=zeros(2, 2), mag=nothing, flux=nothing,
                 color=SOLAR_BP_RP, sigma_color=0.0, include_floor=true, rate=nothing,
                 sigma_time=0.0) -> NamedTuple
    solve_target(sol::PlateSolution, fit::Union{PSFFit,TrailFit}; kw...)

Astrometric position of a target measured at pixel (`x`, `y`) with pixel covariance `pixcov`
(px²): `ra`, `dec` (degrees, ICRS astrometric for the viewpoint of the propagated stars), `xi`,
`eta` (arcsec), `cov_tangent` (2×2 arcsec²) and `cov` (2×2 arcsec² in (α*, δ)), the ADES
uncertainties `rmsRA` (α*), `rmsDec` (arcsec) and correlation `rmsCorr`.

The covariance combines the plate-parameter covariance at the target, the pixel covariance mapped
through the plate, and (if `include_floor`) the fitted error floor, which describes the
unmodelled per-source scatter of the reference stars and applies to the target as well.

The magnitude term needs the target's G magnitude: `mag`, else from `flux` and the reference-star
zero point. Colour terms (`:color`, `:dcr`) use `color` (BP−RP; default solar 0.82). Asteroid
colours spread around it (BP−RP ≈ 0.8–1.4, Jiang et al. 2026); with a clear filter the DCR changes by
≈ 0.1–0.2″ per mag at tan z = 1, so give the measured colour if known, and `sigma_color` (mag) for
its uncertainty: σ_c² (∂ξη/∂c)(∂ξη/∂c)ᵀ is added to the covariance. The DCR direction is
evaluated at the target's position.

For a moving target, `rate` (apparent motion (α*, δ) in arcsec/s, e.g. from an ephemeris) and
`sigma_time` (s) add the along-track variance σ_t² v vᵀ: the uncertainty of the epoch the position
refers to. This covers clock and shutter timing and the shift of the light-weighted mean time
against the mid-exposure time when transparency or seeing change during the exposure. GR40RC,
390 Alma 2026-10-12 (180 s, 33″/h): the along-track O−C scatter implied σ_t ≈ 5 s, while the
cross-track scatter matched the plate covariance.
"""
function solve_target(sol::PlateSolution, x::Real, y::Real; pixcov::AbstractMatrix=zeros(2, 2), mag=nothing,
                      flux=nothing, color::Real=SOLAR_BP_RP, sigma_color::Real=0.0, include_floor::Bool=true,
                      rate=nothing, sigma_time::Real=0.0)
    g = 0.0
    if :mag in sol.terms
        if mag !== nothing
            g = Float64(mag)
        elseif flux !== nothing && flux > 0 && isfinite(sol.zeropoint)
            g = sol.zeropoint - 2.5 * log10(flux)
        else
            throw(ArgumentError("the plate has a magnitude term: give `mag` or `flux`"))
        end
    end
    zx, zy = _zenith_tangent(sol.zenith, pixel_to_sky(sol.match, x, y)...)
    rows(xx, yy, c) = _plate_rows(sol, xx, yy, g, c, zx, zy)
    position(xx, yy, c) = ((X, o) = rows(xx, yy, c); X * sol.coef + o)
    c0 = Float64(color)
    X, _ = rows(x, y, c0)
    xi, eta = position(x, y, c0)
    # pixel covariance through the local Jacobian of the fitted plate (numerical)
    h = 1e-3
    J = hcat((position(x + h, y, c0) - position(x - h, y, c0)) ./ 2h,
             (position(x, y + h, c0) - position(x, y - h, c0)) ./ 2h)
    C = X * sol.cov * X' + J * pixcov * J'
    include_floor && (C += sol.floor^2 * I)
    if sigma_color > 0
        hc = 1e-3
        jc = (position(x, y, c0 + hc) - position(x, y, c0 - hc)) ./ 2hc
        C += sigma_color^2 * (jc * jc')
    end
    ra, dec = untangent(xi, eta, sol.ra0, sol.dec0)
    Jt = _tangent_jacobian(ra, dec, sol.ra0, sol.dec0)
    if sigma_time > 0
        rate === nothing && throw(ArgumentError("sigma_time needs the target's `rate` (α*, δ in arcsec/s)"))
        w = Jt * [Float64(rate[1]), Float64(rate[2])]
        C += sigma_time^2 * (w * w')
    end
    C = Matrix(Symmetric(C))
    Cr = Jt \ C / Jt'
    Cr = (Cr + Cr') / 2
    sra, sdec = sqrt(Cr[1, 1]), sqrt(Cr[2, 2])
    (; ra, dec, xi, eta, cov_tangent=C, cov=Cr, rmsRA=sra, rmsDec=sdec, rmsCorr=Cr[1, 2] / (sra * sdec))
end

_radial_offsets(sol, x, y) = Tuple(sol.linear * [x - sol.radial_center[1], y - sol.radial_center[2]])

"""Design rows (2×k) and fixed DCR offset of the plate at pixel (`x`, `y`) for magnitude `g`, colour `c`
and zenith direction (`zx`, `zy`)."""
function _plate_rows(sol::PlateSolution, x, y, g, c, zx, zy)
    spec = _dcrspec(sol)
    geo = (; radius=sol.radius, mag_ref=sol.mag_ref, color_ref=sol.color_ref, dcr=spec)
    X = _design(sol.base, sol.terms, (x - sol.x0) / sol.norm, (y - sol.y0) / sol.norm,
                _radial_offsets(sol, x, y)..., g, c, zx, zy, geo)
    o = :dcr in sol.terms ? collect(_dcr_offset(spec, c, zx, zy)) : zeros(2)
    X, o
end

"""
    pixel_to_tangent(sol::PlateSolution, x, y; mag=sol.mag_ref, color=SOLAR_BP_RP) -> (xi, eta)
    tangent_to_pixel(sol::PlateSolution, xi, eta; mag, color) -> (x, y)
    pixel_to_sky(sol::PlateSolution, x, y; mag, color) -> (ra, dec)
    sky_to_pixel(sol::PlateSolution, ra, dec; mag, color) -> (x, y)

Conversions with a fitted plate: standard coordinates (arcsec) about (`sol.ra0`, `sol.dec0`), or
ICRS astrometric places (degrees), for a source of G magnitude `mag` and colour `color` (BP−RP);
both only matter for plates with magnitude, colour or DCR terms. The defaults (the plate's
reference magnitude, so the magnitude term vanishes, and the solar colour) give the geometric
map for a typical solar-system target, as used for frame-to-frame maps ([`pixel_map`](@ref)).
For target positions with uncertainties use [`solve_target`](@ref).

The inverse runs Newton iterations on the forward model, started from the affine plate of the match.
"""
function pixel_to_tangent(sol::PlateSolution, x::Real, y::Real; mag=nothing, color::Real=SOLAR_BP_RP)
    g = mag === nothing ? sol.mag_ref : Float64(mag)
    zx, zy = _zenith_tangent(sol.zenith, pixel_to_sky(sol.match, x, y)...)
    X, o = _plate_rows(sol, x, y, g, Float64(color), zx, zy)
    v = X * sol.coef + o
    (v[1], v[2])
end

function tangent_to_pixel(sol::PlateSolution, xi::Real, eta::Real; mag=nothing, color::Real=SOLAR_BP_RP)
    p = collect(sky_to_pixel(sol.match, untangent(xi, eta, sol.ra0, sol.dec0)...))
    f(q) = collect(pixel_to_tangent(sol, q[1], q[2]; mag, color)) .- [xi, eta]
    h = 1e-3
    for _ in 1:20
        r = f(p)
        J = hcat((f(p .+ [h, 0]) .- f(p .- [h, 0])) ./ 2h, (f(p .+ [0, h]) .- f(p .- [0, h])) ./ 2h)
        dp = J \ r
        p .-= dp
        maximum(abs, dp) < 1e-9 && break
    end
    (p[1], p[2])
end

pixel_to_sky(sol::PlateSolution, x::Real, y::Real; kw...) = untangent(pixel_to_tangent(sol, x, y; kw...)..., sol.ra0, sol.dec0)
sky_to_pixel(sol::PlateSolution, ra::Real, dec::Real; kw...) =
    tangent_to_pixel(sol, tangent(ra, dec, sol.ra0, sol.dec0)...; kw...)

solve_target(sol::PlateSolution, f::Union{PSFFit,TrailFit}; kw...) =
    solve_target(sol, f.x, f.y; pixcov=_pixcov(f), flux=f.flux, kw...)

"""
    plate_residuals(sol::PlateSolution) -> Vector{NamedTuple}

Per reference star used in the fit: pair index `k`, source and star indices, residuals `dxi`,
`deta` (catalogue − plate, arcsec).
"""
function plate_residuals(sol::PlateSolution)
    [(k=k, source=sol.match.pairs[k][1], star=sol.match.pairs[k][2], dxi=sol.residuals[m, 1],
      deta=sol.residuals[m, 2]) for (m, k) in enumerate(sol.refs)]
end
