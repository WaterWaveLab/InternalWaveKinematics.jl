<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# What does a certificate say about an evolving wave?

Advance a periodic wave, decide whether its reconstructed velocity error meets a `1 mm/s` tolerance on one saved snapshot, and verify a separate acceleration and pressure enclosure against a known harmonic field.

## Follow a crest for a quarter period

Run all five steps in one Julia session with `HighOrderSpectral` and
`Arblib` available. Loading the surface solver activates the extension.
Use a period of `2π m` in space, gravity `1 m/s²` and deep water.
Initialise the steady wave of [Clamond2018b](@cite), sections 5.3 to 5.5,
at steepness `kH_w/2 = 0.12`. With phase speed `c`, the crest should
advance from zero to `π/2` in time `π/(2c)`.

The evolution uses the elevation and surface potential of
[Zakharov1968](@cite) with the order-seven truncation of [West1987](@cite).
Check the nearest of the 65 nodes and sample a probe `0.25 m` below
still water using the native `cutoff = 32` modal trial that is certified in
the next step. The pressure excludes the hydrostatic contribution.

[tut_hos_certification-1](@example)

## Keep the snapshot fixed

Reconstruct this same state at orders three, five and seven using the
flat traces of [Dommermuth1987](@cite), equations (2.5) to (2.12).
Keep the native 32 positive modes in each case. The 512 cover nodes
serve a different purpose. Together with an analytic strip estimate,
they enclose the trace mismatch between samples.

Use the ball arithmetic of [Johansson2017](@cite) at 192 bits.
The first output bounds the continuous potential residual `R` in m²/s.
The second bounds the velocity error at the surface in m/s.
See [bounds](@manual) for the passage from one quantity to the other.

[tut_hos_certification-2](@example)

The comparison measures reconstruction error for the supplied Fourier
data. Errors already present in the initial state or introduced by the
time integrator require a separate convergence study.

## Expose upward amplification

Start a fresh wave at steepness `0.25`. Reconstruct it from still water
with every mode on the padded grid. Products of surface harmonics
generate frequencies well beyond the native band. Upward continuation
multiplies each mode by `exp(κz)` in deep water. A large upper bound
leaves the tolerance unresolved, so the decision is `:refine`.

[tut_hos_certification-3](@example)

## Compare three repairs

First change only the cutoff. Then keep that cutoff and move the plane
to the highest sampled node. Finally fit 24 sines to the symmetric wave
and check the fit against the same continuous graph. Compare the residual
and velocity columns in each pair. See [sec-recovery-plane](@manual).

The acceleration calculation needs a second trace for the Eulerian
rate `χ = φₜ`. Use a separate test with known data on a flat surface,
`φ = exp(z) sin(x−t)/4` and `χ = −exp(z) cos(x−t)/4` at time zero.
These are prescribed harmonic data. The trials use amplitude `255/1024`
in place of `1/4` so that the enclosure has a measurable width.

[tut_hos_certification-4](@example)

[The modulated wave group travels for one carrier period. The velocity and pressure samples follow the moving surface. The velocity error bound under the highest sampled node is computed afresh from each snapshot.](@animation:anim-hos-evolution)

The animation evolves a separate `4π m` carrier wave of steepness `0.24`
modulated by the envelope `0.8 − 0.2 cos(x/2)` to show how the highest sampled
column changes with time; plotted coordinates are rounded for display, while the
certified velocity error bound along the marked column applies to the retained
modal field (excluding Taylor-sampler roundoff), with the top level evaluated
directly at surface depth `s = 0`. Each frame uses its own surface data.
The interior gradient estimate of [Kresin2010](@cite), Corollary 3.2,
controls the velocity error. The second derivative estimate in
[thm-hessian](@manual) controls the velocity gradient. Their roles in
the acceleration and pressure bounds are given in [prop-kinematics](@manual).

## Test containment and choose a tolerance

At `x = 1/3` and `z = −1` put `b = exp(−1)/4`. The exact velocity is
`(b cos(x), b sin(x))`. The convective term contributes `b²` upwards.
Add the Eulerian acceleration `(b sin(x), −b cos(x))` and use the same
density and pressure gauge as in the certificate. Evaluate these
expressions independently at 256 bits and check that every resulting
interval lies inside its certified enclosure.

[tut_hos_certification-5](@example)

The factor of one thousand converts m/s to mm/s. The bound resolves
the tolerance of two millimetres per second. A tighter tolerance of
one millimetre per second calls for refinement. For an observed wave,
verify the length scale, bed depth, density, pressure gauge and rate
data before applying [acceleration](@manual).
