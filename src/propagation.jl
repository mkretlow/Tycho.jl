# Epoch propagation of Gaia astrometry: rigorous uniform space motion as defined for the Gaia
# catalogue (Gaia DR3 documentation, Sect. 4.1.7; Butkevich & Lindegren 2014, A&A 570, A62), light-
# time effects neglected as in the Gaia astrometric model. Covariances are propagated with the
# Jacobian of the transformation (central differences in local tangent coordinates), optionally
# including the annual parallax for a given observer.
#
# Parameter vector and units throughout: (α*, δ, ϖ, μα*, μδ, μr) with position offsets α*, δ in mas,
# ϖ in mas, proper motions and μr = v_r ϖ / A_v in mas/yr.

"""
    StarPosition

A star propagated to an observation epoch. `ra`, `dec` in degrees (barycentric direction, or the
direction seen from the observer when parallax was applied: see `observer`), position covariance in
mas² (`var_ra` for α*), parallax and proper motions at the epoch (mas, mas/yr), photometry copied
from the catalogue. `nparams` is the number of Gaia astrometric parameters (2, 5, 6).
"""
struct StarPosition
    source_id::Int64
    epoch::Float64
    ra::Float64
    dec::Float64
    var_ra::Float64
    cov_radec::Float64
    var_dec::Float64
    parallax::Float64
    pmra::Float64
    pmdec::Float64
    phot_g_mean_mag::Float64
    bp_rp::Float64
    ruwe::Float64
    nparams::Int
    observer::Symbol
end

"""
    poscov(p::StarPosition) -> Matrix{Float64}

2×2 position covariance (α*, δ) in mas².
"""
poscov(p::StarPosition) = [p.var_ra p.cov_radec; p.cov_radec p.var_dec]

function Base.show(io::IO, p::StarPosition)
    @printf(io, "StarPosition(%d, epoch %.4f, ra=%.7f°, dec=%+.7f°, σ=(%.3f, %.3f) mas, G=%.3f, %s)",
            p.source_id, p.epoch, p.ra, p.dec, sqrt(p.var_ra), sqrt(p.var_dec), p.phot_g_mean_mag, p.observer)
end

# ------------------------------------------------------------------------------------------------ covariance

_z(x) = isnan(x) ? 0.0 : x

"""
    covariance(star::GaiaStar; pm_prior=10.0) -> Matrix{Float64}

6×6 covariance of (α*, δ, ϖ, μα*, μδ, μr) at the reference epoch in mas and mas/yr. The radial
proper motion μr = v_r ϖ / A_v is used only if a radial velocity is given and ϖ > 0; then
C[i,6] = C[i,3] μr/ϖ and C[6,6] = (μr/ϖ)² C[3,3] + (ϖ σ_vr / A_v)² (Gaia DR3 documentation).
Otherwise μr = 0 is fixed (zero variance).

Two-parameter solutions have no parallax and proper motion: ϖ = μ = 0 with zero parallax variance
and an isotropic proper-motion prior of `pm_prior` mas/yr (default 10, conservative), so that the
position uncertainty grows away from the reference epoch.
"""
function covariance(s::GaiaStar; pm_prior::Real=10.0)
    C = zeros(6, 6)
    C[1, 1] = s.ra_error^2
    C[2, 2] = s.dec_error^2
    C[1, 2] = C[2, 1] = _z(s.ra_dec_corr) * s.ra_error * s.dec_error
    if _has_5p(s)
        σ = (s.ra_error, s.dec_error, s.parallax_error, s.pmra_error, s.pmdec_error)
        ρ = ((1, 3, s.ra_parallax_corr), (1, 4, s.ra_pmra_corr), (1, 5, s.ra_pmdec_corr),
             (2, 3, s.dec_parallax_corr), (2, 4, s.dec_pmra_corr), (2, 5, s.dec_pmdec_corr),
             (3, 4, s.parallax_pmra_corr), (3, 5, s.parallax_pmdec_corr), (4, 5, s.pmra_pmdec_corr))
        for i in 3:5
            C[i, i] = σ[i]^2
        end
        for (i, j, r) in ρ
            C[i, j] = C[j, i] = _z(r) * σ[i] * σ[j]
        end
        pmr = _pmr(s)
        if pmr != 0
            k = pmr / s.parallax
            for i in 1:5
                C[i, 6] = C[6, i] = C[i, 3] * k
            end
            C[6, 6] = k^2 * C[3, 3] + (s.parallax * _z(s.radial_velocity_error) / AV)^2
        end
    else
        C[4, 4] = C[5, 5] = Float64(pm_prior)^2
    end
    C
end

_has_5p(s::GaiaStar) = !isnan(s.parallax) && !isnan(s.pmra) && !isnan(s.pmdec)
_pmr(s::GaiaStar) = _has_5p(s) && !isnan(s.radial_velocity) && s.parallax > 0 ?
                     s.radial_velocity * s.parallax / AV : 0.0

# ------------------------------------------------------------------------------------------------ space motion

_r(ra, dec) = (cos(ra) * cos(dec), sin(ra) * cos(dec), sin(dec))
_p(ra) = (-sin(ra), cos(ra), 0.0)
_q(ra, dec) = (-cos(ra) * sin(dec), -sin(ra) * sin(dec), cos(dec))
_dot(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
_lin(a, x, b, y) = (a[1] * x + b[1] * y, a[2] * x + b[2] * y, a[3] * x + b[3] * y)
_scale(a, x) = (a[1] * x, a[2] * x, a[3] * x)
_add(a, b) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
_unit(a) = _scale(a, 1 / sqrt(_dot(a, a)))
_radec(u) = (mod(atan(u[2], u[1]), 2π), atan(u[3], hypot(u[1], u[2])))

"""
Uniform space motion over `t` years from (ra0, dec0) [rad], plx0 [mas], pmra0, pmdec0, pmr0
[mas/yr]; then the parallactic displacement for the observer at barycentric position `b` [au].
Returns the direction `v` seen by the observer, the barycentric direction `u`, and plx, pmra, pmdec,
pmr at the epoch (mas, mas/yr; proper motions in the local frame of `u`).
"""
function _motion(ra0, dec0, plx0, pmra0, pmdec0, pmr0, t, b)
    r0 = _r(ra0, dec0)
    pm0 = _scale(_lin(_p(ra0), pmra0, _q(ra0, dec0), pmdec0), MAS)        # rad/yr
    pmr = pmr0 * MAS
    pm2 = _dot(pm0, pm0)
    f = 1 / sqrt(1 + 2pmr * t + (pm2 + pmr^2) * t^2)
    u = _scale(_add(_scale(r0, 1 + pmr * t), _scale(pm0, t)), f)
    plx = plx0 * f
    pmvec = _scale(_add(_scale(pm0, 1 + pmr * t), _scale(r0, -pm2 * t)), f^3)
    pmr1 = (pmr + (pm2 + pmr^2) * t) * f^2
    ra, dec = _radec(u)
    pmra = _dot(_p(ra), pmvec) / MAS
    pmdec = _dot(_q(ra, dec), pmvec) / MAS
    v = b === nothing ? u : _unit(_add(u, _scale(b, -plx * MAS)))
    v, u, plx, pmra, pmdec, pmr1 / MAS
end

"""Barycentric position of the observer [au] for `observer` (`:barycenter`, `:geocenter` or a vector)."""
function _observer_position(observer, t)
    observer === :barycenter && return nothing
    if observer === :geocenter
        d1, d2 = _tt_parts(t)
        _, pvb = ERFA.epv00(d1, d2)                # TT used for TDB (difference < 2 ms)
        return (pvb[1][1], pvb[1][2], pvb[1][3])
    end
    length(observer) == 3 || throw(ArgumentError("observer must be :barycenter, :geocenter or a 3-vector [au]"))
    (Float64(observer[1]), Float64(observer[2]), Float64(observer[3]))
end
_observer_symbol(o) = o isa Symbol ? o : :custom

# ------------------------------------------------------------------------------------------------ propagation

"""
    propagate_astrometry(star::GaiaStar, t; observer=:geocenter, pm_prior=10.0)
        -> (; ra, dec, parallax, pmra, pmdec, pmr, cov, epoch)

Propagate the astrometric parameters of `star` to `t` (UTC `DateTime` or Julian epoch in TT) by
rigorous uniform space motion, and their 6×6 covariance (see [`covariance`](@ref)) with the
Jacobian of the transformation. `ra`, `dec` in degrees, `parallax` in mas, proper motions and
`pmr` (radial proper motion) in mas/yr, `cov` in mas and mas/yr with ra* offsets.

`observer` selects the viewpoint of the returned position: `:barycenter` (Gaia's barycentric
direction), `:geocenter` (annual parallax applied with ERFA's Earth ephemeris, default; the
topocentric part is below 0.05 mas for every star), or a barycentric position vector in au.
"""
function propagate_astrometry(s::GaiaStar, t; observer=:geocenter, pm_prior::Real=10.0)
    ep = julian_epoch(t)
    b = _observer_position(observer, t)
    _propagate(s, ep, b, pm_prior)
end

function _propagate(s::GaiaStar, ep, b, pm_prior)
    dt = ep - s.ref_epoch
    ra0, dec0 = deg2rad(s.ra), deg2rad(s.dec)
    plx0 = _has_5p(s) ? s.parallax : 0.0
    pmra0 = _has_5p(s) ? s.pmra : 0.0
    pmdec0 = _has_5p(s) ? s.pmdec : 0.0
    pmr0 = _pmr(s)
    v, u, plx, pmra, pmdec, pmr = _motion(ra0, dec0, plx0, pmra0, pmdec0, pmr0, dt, b)
    ra, dec = _radec(v)
    C0 = covariance(s; pm_prior=pm_prior)
    J = _jacobian(ra0, dec0, (plx0, pmra0, pmdec0, pmr0), dt, b, v)
    C = J * C0 * J'
    (; ra=rad2deg(ra), dec=rad2deg(dec), parallax=plx, pmra=pmra, pmdec=pmdec, pmr=pmr, cov=(C + C') / 2, epoch=ep)
end

"""
Jacobian ∂(α*, δ, ϖ, μα*, μδ, μr)_t / ∂(α*, δ, ϖ, μα*, μδ, μr)_0 by central differences; position
perturbations as tangent-plane offsets at the input, position outputs as gnomonic offsets about the
nominal output direction `vref`.
"""
function _jacobian(ra0, dec0, x0, dt, b, vref)
    r0, p0, q0 = _r(ra0, dec0), _p(ra0), _q(ra0, dec0)
    ra_ref, dec_ref = _radec(vref)
    pref, qref = _p(ra_ref), _q(ra_ref, dec_ref)
    function g(dx)
        r = _unit(_add(r0, _scale(_lin(p0, dx[1], q0, dx[2]), MAS)))
        ra, dec = _radec(r)
        v, _, plx, pmra, pmdec, pmr = _motion(ra, dec, x0[1] + dx[3], x0[2] + dx[4], x0[3] + dx[5], x0[4] + dx[6], dt, b)
        w = _dot(vref, v)
        (_dot(pref, v) / w / MAS, _dot(qref, v) / w / MAS, plx, pmra, pmdec, pmr)
    end
    J = zeros(6, 6)
    h = 1.0                                         # mas, mas/yr: the map is nearly linear on this scale
    for j in 1:6
        e = ntuple(k -> k == j ? h : 0.0, 6)
        gp = g(e)
        gm = g(_scale6(e, -1))
        for i in 1:6
            J[i, j] = (gp[i] - gm[i]) / 2h
        end
    end
    J
end
_scale6(e, x) = ntuple(k -> e[k] * x, 6)

"""
    propagate(star::GaiaStar, t; observer=:geocenter, pm_prior=10.0) -> StarPosition
    propagate(stars::AbstractVector{GaiaStar}, t; kw...) -> Vector{StarPosition}

Position of Gaia stars at `t` (UTC `DateTime` or Julian epoch in TT) with propagated position
covariance; see [`propagate_astrometry`](@ref) for the method and the `observer` options.
"""
function propagate(s::GaiaStar, t; observer=:geocenter, pm_prior::Real=10.0)
    _position(s, _propagate(s, julian_epoch(t), _observer_position(observer, t), pm_prior), observer)
end

function propagate(stars::AbstractVector{GaiaStar}, t; observer=:geocenter, pm_prior::Real=10.0)
    ep = julian_epoch(t)
    b = _observer_position(observer, t)
    [_position(s, _propagate(s, ep, b, pm_prior), observer) for s in stars]
end

function _position(s::GaiaStar, a, observer)
    StarPosition(s.source_id, a.epoch, a.ra, a.dec, a.cov[1, 1], a.cov[1, 2], a.cov[2, 2],
                 _has_5p(s) ? a.parallax : NaN, _has_5p(s) ? a.pmra : NaN, _has_5p(s) ? a.pmdec : NaN,
                 s.phot_g_mean_mag, s.bp_rp, s.ruwe, nparams(s), _observer_symbol(observer))
end
