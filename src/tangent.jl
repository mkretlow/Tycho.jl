# Gnomonic (tangent-plane) projection: standard coordinates xi, eta (arcsec) about a tangent point
# (ra0, dec0), the inverse, and the projection of StarPosition covariances into the tangent plane.

"""
    tangent(ra, dec, ra0, dec0) -> (xi, eta)

Gnomonic projection of (`ra`, `dec`) about the tangent point (`ra0`, `dec0`), all in degrees:
standard coordinates `xi` (towards east) and `eta` (towards north) in arcsec. Throws a `DomainError`
for points 90° or more from the tangent point.
"""
function tangent(ra::Real, dec::Real, ra0::Real, dec0::Real)
    dra = deg2rad(ra - ra0)
    sd, cd = sincosd(dec)
    sd0, cd0 = sincosd(dec0)
    cdra = cos(dra)
    w = sd * sd0 + cd * cd0 * cdra
    w > 0 || throw(DomainError((ra, dec), "point is 90° or more from the tangent point"))
    xi = cd * sin(dra) / w
    eta = (sd * cd0 - cd * sd0 * cdra) / w
    (rad2deg(xi) * 3600, rad2deg(eta) * 3600)
end

"""
    untangent(xi, eta, ra0, dec0) -> (ra, dec)

Inverse of [`tangent`](@ref): standard coordinates in arcsec about (`ra0`, `dec0`) to `ra`, `dec`
in degrees (`ra` in [0, 360)).
"""
function untangent(xi::Real, eta::Real, ra0::Real, dec0::Real)
    x, y = deg2rad(xi / 3600), deg2rad(eta / 3600)
    sd0, cd0 = sincosd(dec0)
    denom = cd0 - y * sd0
    ra = ra0 + rad2deg(atan(x, denom))
    dec = rad2deg(atan(sd0 + y * cd0, hypot(x, denom)))
    (mod(ra, 360.0), dec)
end

"""
    tangent(p::StarPosition, ra0, dec0) -> (; xi, eta, cov)

Standard coordinates (arcsec) of a propagated star and its position covariance in the tangent plane
(2×2, arcsec²), obtained with the Jacobian of the projection from the star's local (α*, δ) offsets.
Close to the tangent point the Jacobian is the identity; at 1° it differs by about 3e-4.
"""
function tangent(p::StarPosition, ra0::Real, dec0::Real)
    xi, eta = tangent(p.ra, p.dec, ra0, dec0)
    J = _tangent_jacobian(p.ra, p.dec, ra0, dec0)
    C = poscov(p) ./ 1e6                                   # mas² → arcsec²
    V = J * C * J'
    (; xi, eta, cov=(V + V') / 2)
end

"""∂(xi, eta) / ∂(α*, δ) of the gnomonic projection at (ra, dec), dimensionless."""
function _tangent_jacobian(ra, dec, ra0, dec0)
    ra_r, dec_r, ra0_r, dec0_r = deg2rad.((ra, dec, ra0, dec0))
    r, p, q = _r(ra_r, dec_r), _p(ra_r), _q(ra_r, dec_r)
    r0, p0, q0 = _r(ra0_r, dec0_r), _p(ra0_r), _q(ra0_r, dec0_r)
    w = _dot(r0, r)
    xi, eta = _dot(p0, r) / w, _dot(q0, r) / w
    # d(xi) = (p0·dr − xi r0·dr)/w with dr = p dα* + q dδ
    [(_dot(p0, p) - xi * _dot(r0, p)) / w  (_dot(p0, q) - xi * _dot(r0, q)) / w
     (_dot(q0, p) - eta * _dot(r0, p)) / w (_dot(q0, q) - eta * _dot(r0, q)) / w]
end
