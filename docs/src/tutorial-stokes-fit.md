<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Can a tiny fitting residual hide a large crest error?

Fit the potential of a steep Stokes wave and use a point between samples
to decide whether the reconstructed crest velocity can be trusted.

## Predict the height difference

Run all five steps in one Julia session with `SteadyWaterWaves` and
`Arblib` available. Choose deep water, wavenumber and gravity equal to
one, and steepness ``k H_w / 2 = 0.40``. The crest should stand ``0.8``
above the trough.

The change of variables in [Stokes1880](@cite), p. 315, makes the physical
coordinates functions of the potential and streamfunction. Here the solver
uses the conformal description of [Clamond2018b](@cite), pp. 497–498.
With clustering set to one its series uses the strip angle ``q``
directly. Keep the mean ``m`` and the first 320 positive cosine
coefficients ``Y_j``. At the surface the horizontal displacement is
``X(q)-q=\sum_j Y_j\sin(jq)`` and the height is
``m+\sum_j Y_j\cos(jq)``. Only odd modes contribute to the height
difference between ``q=0`` and ``q=\pi``.

[tut_stokes_fit-1](@example)

The bounds below apply to this finite map and its prescribed trace
``c(X(q)-q)``, where ``c`` is the phase speed. Errors in solving the
steady wave and truncating its series are outside this comparison.
See [contour](@manual) for the map and [bounds](@manual) for the cover.

## Check a fit at two points on the crest line

Start with 24 sines and 192 equally spaced physical abscissae. Symmetry
leaves 95 independent samples on the open half-period. The endpoints
have zero potential. Invert ``X(q)`` at each sample and fit the surface
values by least squares. The modal equation and its sensitivity to high
modes are discussed in [Dommermuth1987](@cite), p. 271, equation (2.9a).

At the crest the vertical velocity vanishes by symmetry. At conformal
depth ``b`` below it, put ``J(b)=\sum_j jY_j e^{-jb}``. The map gives
the horizontal velocity ``cJ(b)/(1+J(b))`` directly. To reach a specified
physical height, solve for ``b`` on the crest line. The height derivative
is ``-(1+J(b))``, so the absolute height residual bounds the remaining
error in ``b``. The code includes that uncertainty in the velocity.

[tut_stokes_fit-2](@example)

Compare the crest error with the uniform bound. Half a unit lower, use
the bound at that depth. Changing depth changes both quantities.

## Test a point the fit never saw

Use 48 sines on the same 192-point grid to get a reference error.
Keep those 48 sines and reduce the grid to 100 points. This gives 49
independent equations, one more than the number of unknowns. The
floating-point fit reports agreement to about fifteen decimal places
at the samples. The factor ``e^{jz}`` amplifies high modes near a crest,
and differentiation contributes a further factor ``j``.

[tut_stokes_fit-3](@example)

The ninth point of the independent 4096-point cover lies strictly
between the crest and the first positive fitting abscissa. There the
potential residual exceeds ``0.004``. The separate velocity calculation
at the crest finds an error near ``0.218``. The crest error on the 192-point
grid was only about ``1.2\times10^{-10}``.

## Keep the modes and add observations

Change only the fitting grid to 384 points. The new upper bound for
the continuous residual falls below one millionth of a verified lower
bound for the old one. Both fits use the same verification cover.

[tut_stokes_fit-4](@example)

[More samples suppress the residual peaks.](@animation:anim-stokes-adverse)

Follow the peaks between nodes as the number of fitting points grows
from 100 to 384. Intermediate grids can give larger errors than their
neighbours. For the depth comparison, use Corollary 3.2 of
[Kresin2010](@cite). The ball estimate scales as
``4R\sqrt{1+S^2}/(\pi s)`` at vertical depth ``s`` with
slope bound ``S``. The strip in [thm-strip](@manual) damps short
waves exponentially. A direct comparison on an interior contour
avoids taking derivatives of the surface mismatch.

## Choose a bound for a submerged probe

A conformal depth of one half puts the contour at most ``0.855``
vertical units below the local surface. A probe at depth ``7/8``
therefore lies below it. Check the clearance before using
[thm-contour](@manual). Depth is measured downwards from the surface,
in units of the wavelength divided by ``2\pi``.

[tut_stokes_fit-5](@example)

The table gives velocity error bounds in units of ``\sqrt{g/k}``.
Each printed upper endpoint rounds outwards. The decision uses the
ball directly as in [sec-decision](@manual). Only the contour certifies
the requested ``10^{-13}`` tolerance here. A result of `:refine` leaves
open the possibility that the same velocity already meets the tolerance.
Before applying this test to a measured or fitted wave, verify the period
and length scaling, the vertical datum, the fitting versus cover resolution,
the contour clearance condition ``G_c \leqslant \mathrm{depth}``, and that
`decision` resolves your target tolerance.
