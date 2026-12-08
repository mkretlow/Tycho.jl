# Measuring positions

Images are `img[x, y]` matrices in the FITS pixel convention (pixel centres at integer
coordinates, x = NAXIS1).

## Background and detection

[`background`](@ref) estimates the sky level and noise on a grid of cells (σ-clipped medians,
noise from differences of adjacent pixels), median-filters the grid and interpolates bilinearly.

[`detect`](@ref) convolves the background-subtracted image with a Gaussian of the expected FWHM
(matched filter) and keeps local maxima above `nsigma`. Single-pixel spikes are rejected
(`sharplim`): hot pixels and single-pixel cosmic-ray hits, which otherwise dominate the bright end
of the detection list on frames without dark subtraction. With `passes=2` the first-pass sources
are fitted and subtracted and the residual image is searched again for companions on the wings of
brighter stars.

## PSF fits

[`fit_psf`](@ref) fits a pixel-integrated Gaussian, elliptical Gaussian or Moffat [Moffat1969](@citep)
profile plus a constant background by Levenberg–Marquardt [Levenberg1944, Marquardt1963](@citep)
([`levmar`](@ref)) with the noise model
σ² = σ_bg² + model/gain, model-based weights in a second pass, and saturated pixels excluded.
The result, [`PSFFit`](@ref), carries the 2×2 position covariance (scaled by χ²_red when larger
than 1), which the plate reduction propagates. Fits whose width collapses below `minfwhm` get the
status `:narrow`.

## Trailed sources

[`fit_trail`](@ref) fits a Gaussian convolved with a line segment [Veres2012](@citep): midpoint,
length, angle, flux, width and background. For uniform motion the midpoint is the position at
mid-exposure.
