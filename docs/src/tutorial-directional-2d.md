<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Where is the crest when waves cross?

Locate a crest between grid points, detect a product that would alias,
and decide whether a three-dimensional velocity meets a physical tolerance.

## Predict the speed of an oblique mode

Run all five steps in one Julia session with `Arblib` available. Start in deep water with
horizontal periods ``2\pi`` and a flat surface. Omit the unit potential
``\cos(x+y)``. Its wavevector has length ``\sqrt{2}``, so equation
(2.11) of [Dommermuth1987](@cite) gives the vertical factor
``e^{\sqrt{2}z}``. The two horizontal components and the upward
component together give speed ``\sqrt{2}e^{\sqrt{2}z}``.

[tut_directional_2d-1](@example)

At depth one the exact error is about ``0.344``. The general gradient
bound from [Kresin2010](@cite), Corollary 3.2, gives ``3/2``. Compare
[thm-ball](@manual) with [thm-hessian](@manual), which gives
``20/(3\sqrt{3})`` for the velocity gradient. Sharpness concerns all
bounded harmonic errors on a ball. A single mode can fall well below
either bound.

## Find a crest missed by the grid

Use metres and seconds from here on. Set the periods to ``4\pi`` and
``2\pi`` metres. Write the oblique phase as ``\theta=x/2+y`` and
prescribe the elevation in metres as
``0.12\sin(x/2)+0.08\sin y-0.04\cos\theta``.
All three contributions reach their maxima at ``(\pi,\pi/2)``.
The predicted height is 0.24 m. The grid of 18 points in each direction
misses that point by half a cell along each axis.

The signed spectrum includes each coefficient and its conjugate at
the opposite index. The subdivision in [sec-crest](@manual) discards
a rectangle only when its best possible height falls below a known
sample. Check that the remaining boxes cover the predicted crest.

The trial potential is ``e^{\kappa z}\cos\theta`` with
``\kappa=\sqrt{5}/2`` and unit amplitude in m²/s. Its vertical velocity
at the probe ``z=-0.25`` m under the crest is negative. To give the
trial a small, known mismatch, prescribe the surface trace with the
exponential replaced by its degree-six Taylor polynomial at
``\kappa\eta``. The function `d2_trace` forms this fixed input by
direct convolution. The verification degree can now change independently.

[tut_directional_2d-2](@example)

## Catch an aliased product

One multiplication by the surface extends the retained index range
from seven to eight along each axis. On a grid of 16 points the signed
indices eight and minus eight give identical samples. Change only the
first grid size from 18 to 16. The strict product rule in
[sec-horner](@manual) rejects the ambiguous calculation with an
`ErrorException` naming the aliasing condition.

[tut_directional_2d-3](@example)

Return to the valid grid. At degree four the Taylor remainder (`trunc`) accounts
for more than half the residual bound (`R`). The returned fields `D1` and `D2`
bound the horizontal gradient norm and the absolute Laplacian of the
residual. See [two-dimensional](@manual) and [prop-losses](@manual)
for their separate error terms (`dropped`, `trunc`, `far`, and `extra`).

## Resolve the residual and the pressure

Raise the verification degree to twelve, double the sampling density
for the residual and refine its possible maxima twice. The bound on
the Taylor tail falls below ``10^{-12}``. The remaining mismatch comes
chiefly from the prescribed degree-six trace.

The maximum residual here can also be found by hand. The absolute
elevation never exceeds 0.24 m. Each omitted term reaches its largest
magnitude at the crest, where ``\cos\theta=-1``. All terms there have
the same sign. With ``a=0.24\kappa``, the maximum is
``e^a-\sum_{j=0}^{6}a^j/j!``. Check that the lower and upper bounds
bracket this value.

To test acceleration, let the phase become ``\theta-t`` on the fixed
graph, with angular frequency one radian per second. The Eulerian
potential rate at time zero has a sine in place of the cosine.
Certify that trace separately. This manufactured flow tests the
material derivative and Bernoulli pressure in [acceleration](@manual).
A freely evolving gravity wave would also need the surface conditions
in [Dommermuth1987](@cite), equations (2.2a,b).

[tut_directional_2d-4](@example)

[The crest lies between the sample points of the 18 by 18 grid.](@animation:anim-directional-2d)

Follow the rectangles as they close around the crest missed by the 18 by 18
certification grid. Between integer subdivision levels, each box endpoint is
interpolated as a convex combination of consecutive enclosing levels so the
displayed box still contains the crest; independently of the subdivision, the
right-hand panels scan successive transverse sections through the same fixed
wave, using a fourth-order reconstruction of the full exponential trace
sampled on a 48 by 36 grid (which hits the crest directly).

The probe lies 0.49 m below the crest. Here `density=2` refines a
numerical grid, whereas `density=1025` sets the fluid density in kg/m³.
The dynamic pressure excludes the hydrostatic contribution.

## Test a sampled field in physical units

Now sample the full exponential trace on a 13 by 13 grid. Reconstruct
a fourth-order field using the truncation of [West1987](@cite), p. 11805.
The vertical coordinate increases upwards from still water. The
velocity gradient uses incompressibility to obtain its final diagonal
entry, so a zero trace checks consistency by construction.

[tut_directional_2d-5](@example)

The separate bound from [`certify_field`](@ref) certifies a velocity
tolerance of 0.02 m/s for the supplied snapshot. The rectangular
periods already carry physical units, so [`decision`](@ref) needs no
additional conversion. Errors in sampling the original continuous
wave and in any preceding time evolution lie outside this guarantee.
Before applying this workflow to measured directional seas, verify both
horizontal periods, the vertical datum and depth, the no-aliasing grid
counts `N_i > 2(B_i + E_i)`, the Taylor degree so `trunc` stays well
below `R`, and that `decision` returns `:pass`.
