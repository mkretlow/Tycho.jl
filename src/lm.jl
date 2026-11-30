# Levenberg–Marquardt for small weighted least-squares problems (PSF and trail fits).

"""
    levmar(res, p0; maxiter=100, ftol=1e-10, xtol=1e-10) -> (; p, cov, chi2, niter, converged)

Minimise Σ res(p)² where `res` returns the weighted residual vector (data − model)/σ. Marquardt
damping with the diagonal of JᵀJ, forward-difference Jacobian during the iterations, central
differences for the final covariance (JᵀJ)⁻¹ (unscaled: correct if the σ are the true errors).
Non-finite residuals count as a failed step.
"""
function levmar(res, p0::AbstractVector{<:Real}; maxiter::Integer=100, ftol::Real=1e-10, xtol::Real=1e-10)
    p = Float64.(p0)
    r = res(p)
    χ2 = _ssq(r)
    isfinite(χ2) || return (; p, cov=fill(NaN, length(p), length(p)), chi2=χ2, niter=0, converged=false)
    λ = 1e-3
    converged = false
    it = 0
    while it < maxiter
        it += 1
        J = _jac(res, p, r; central=false)
        A = J' * J
        g = J' * r
        D = Diagonal(max.(diag(A), 1e-12))
        accepted = false
        while λ < 1e12
            step = try
                -((A + λ * D) \ g)
            catch
                λ *= 10
                continue
            end
            pn = p .+ step
            rn = res(pn)
            χn = _ssq(rn)
            if isfinite(χn) && χn <= χ2
                small = all(abs.(step) .<= xtol .* (abs.(p) .+ xtol))
                p, r = pn, rn
                dχ = χ2 - χn
                χ2 = χn
                λ = max(λ / 10, 1e-12)
                accepted = true
                (dχ <= ftol * max(χ2, 1e-300) || small) && (converged = true)
                break
            end
            λ *= 10
        end
        accepted || (converged = true; break)     # no downhill step: at the minimum within precision
        converged && break
    end
    J = _jac(res, p, r; central=true)
    cov = try
        inv(Symmetric(J' * J))
    catch
        fill(NaN, length(p), length(p))
    end
    (; p, cov=Matrix(cov), chi2=χ2, niter=it, converged)
end

_ssq(r) = (s = sum(abs2, r); isfinite(s) ? s : Inf)

function _jac(res, p, r; central)
    J = Matrix{Float64}(undef, length(r), length(p))
    for k in eachindex(p)
        h = 1e-6 * max(abs(p[k]), 1e-2)
        q = copy(p)
        q[k] += h
        rp = res(q)
        if central
            q[k] = p[k] - h
            rm = res(q)
            J[:, k] .= (rp .- rm) ./ (2h)
        else
            J[:, k] .= (rp .- r) ./ h
        end
    end
    J
end
