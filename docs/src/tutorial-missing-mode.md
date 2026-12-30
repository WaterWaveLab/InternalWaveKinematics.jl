<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# How deep must a probe sit to pass a velocity test?

Omit a single cosine from the potential and decide whether the resulting
velocity error is small enough at the surface, at depth and on a shallow bed.

## Predict the error by hand

Run the five steps in order in one Julia session with `Arblib` available
(a core dependency of `InternalWaveKinematics.jl`). Use a horizontal period
of ``2\pi``, with ``z`` positive upwards and the flat surface at ``z=0``.
The prescribed surface potential is ``\cos x`` and the trial is zero.
The deep-water mode of [Dommermuth1987](@cite), equation (2.11), gives
the missing potential ``e^z\cos x``. Its two velocity components have
combined length ``e^z``. Predict a speed error of one on the surface
and ``e^{-1}`` one unit down.

The maximum principle in [Axler2001](@cite), p. 7, carries the surface
residual bound ``R=1`` into the water as explained in [bounds](@manual).
The surface collar uses the oscillation ``D=2``, first derivative bound
``D_1=1`` and second derivative bound ``A=1``. Its vertical bound
``2\sqrt{DA}`` gives a speed bound of ``\sqrt{1+8}=3``. At depth one
the interior disc gives ``4/\pi``. Check all three predictions with the
192-bit ball arithmetic of [Johansson2017](@cite).

[tut_missing_mode-1](@example)

## Decide at two depths

The disc radius in [lem-ball-radius](@manual) equals the vertical depth
for a flat surface. The sharp gradient estimate of [Kresin2010](@cite),
Corollary 3.2, gives the bound in [thm-ball](@manual). At a tolerance
of ``1.3`` it settles the depth-one question. The disc bound is
``4R/(\pi s)`` at depth ``s``. It suffices from about ``0.9794``
downwards. Try the two depths ``0.97`` and ``0.98`` on either side.
The surface bound leaves the question open even though the exact error
is one.

Differentiate the same mode once more. Its Hessian has eigenvalues
``\pm e^z``, so its norm at depth one is again ``e^{-1}``. Compare
this with the general bound ``8/\pi`` from [thm-hessian](@manual).

[tut_missing_mode-2](@example)

## Find where the collar hits the bed

A collar is a layer just below the free surface where a barrier controls
the vertical derivative. Give the slope and absolute second derivative the
conservative bounds ``S=Q=1`` and keep ``D=2`` and ``A=1`` fixed.
The best unrestricted width in [prop-collar](@manual) is about
``0.719``. Reduce the available thickness ``H`` to one eighth.
The barrier now extends through the bed, outside its domain of validity.

[tut_missing_mode-3](@example)

## Recover a valid bound and prove a failure

Use [lem-collar](@manual) to compare the two barrier terms. The solver
chooses a width strictly below ``H`` and balances the terms by adjusting
the exponential rate. Check the strict inequality before printing any
rounded widths. The two terms agree to within ``2^{-150}``.

[tut_missing_mode-4](@example)

[A shallow bed narrows the collar.](@animation:anim-shallow-collar)

Follow the width ``\delta`` and vertical bound ``B_z`` in normalized units as
the water shallows for second-derivative bounds ``Q=0,1,10`` at oscillation
``D=2``, together with a fourth curve at ``Q=1`` and smaller oscillation
``D=0.001``. Once the bed limits the collar, its width shrinks with the water
thickness and the vertical bound rises.

Return to the deep-water surface. At a tighter tolerance of ``0.9``
the exact error supplies a lower bound of one. This proves failure.
The upper bound alone still gives `:refine`. See [sec-decision](@manual)
for the comparison rules and [Rump2010](@cite), p. 292, for the
principle of verifying the assumptions behind a numerical conclusion.

## Put the bed velocity in metres per second

Keep the flat surface and put the bed one unit below it. Reversing the
trial and trace changes only the sign of the error. The bed condition
changes the vertical factor to ``\cosh(z+1)/\cosh(1)`` by equation
(2.12) of [Dommermuth1987](@cite). Predict zero vertical velocity and
a maximum horizontal error of ``1/\cosh(1)`` there.
The strip estimate in [thm-strip](@manual) attains this value.

[tut_missing_mode-5](@example)

For a wavelength of 50 m the length unit is ``50/(2\pi)`` metres.
Use gravity ``9.81`` m/s² and velocity unit ``\sqrt{9.81(50/(2\pi))}``
m/s. The code checks the conversion again with exact decimal inputs
enclosed in balls. The bed bound of about 5.726 m/s certifies a
6 m/s tolerance. At 5 m/s the upper bound alone leaves the test open.
The horizontal velocity at ``x=\pi/2`` supplies the matching lower bound
on the maximum speed error and proves failure. Before applying these bounds
to measured data, verify the spatial period, the vertical datum and depth,
the physical velocity conversion `scale`, the sampling cover resolution, and
that `decision` returns `:pass` (never declare `:fail` without a certified
positive lower bound).
