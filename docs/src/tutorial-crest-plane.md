<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which plane gives a reliable velocity inside a crest?

Choose a reference plane by testing the same submerged probe against a steady wave whose velocity can be computed independently.

## Predict the first two coefficients

Run the five steps in one Julia session with `SteadyWaterWaves` and
`WaterWaveBase` available. Use metres and seconds, with height measured
upwards from still water. Start with a cosine of wavenumber `k` above a
flat bed at `−d`. Its vertical profile follows [Dommermuth1987](@cite),
p. 271, equations (2.11) and (2.12).

For horizontal graphs at heights `a` and `b`, the exact multiplier is
`cosh(k(d+b)) / cosh(k(d+a))`. Set `a = 0` and expand in `b`.
The first two corrections are `bk tanh(kd)` and `(bk)²/2`. The second
must be positive. Equation (23) of [Bateman2003](@cite), p. 82, repeats
the target height in a mixed product. Here that subtracts an extra
`(bk tanh(kd))²`. See [prop-h2](@manual) for the corrected recursion.

[tut_crest_plane-1](@example)

## Put a probe above still water

The change of variables described by [Stokes1880](@cite), p. 314, makes
the steady free boundary accessible in potential coordinates. Use the
conformal solver of [Clamond2018b](@cite), sections 5.3 to 5.5, as an
independent reference. Set the wavenumber and gravity to one and choose
steepness `kH_w/2 = 0.30`. The probe lies `0.1 m` below the crest, still
about `0.252 m` above still water.

Sample the elevation and surface potential at 65 equally spaced nodes.
The reconstruction uses the expansion of [West1987](@cite), pp. 11805–11806.
The travelling wave gives the Eulerian potential rate
`−cu + c²/2 − B`, where `B` is the Bernoulli head stored by
`SteadyWaterWaves`. The dynamic pressure per unit density is
`−φₜ − (u²+w²)/2`. The material acceleration in the horizontal direction
is `(u−c)∂u/∂x + w∂u/∂z`. Symmetry makes this component vanish on the crest
line, so also test the nonzero vertical acceleration.

[tut_crest_plane-2](@example)

Order seven meets the absolute tolerance `1e-5` for velocity, potential
rate and dynamic pressure per unit density in the chosen units.
The vertical acceleration involves an additional derivative. Increasing
the order to nine brings that component within the same numerical tolerance.

## Change only the reference height

Keep the data, order and probe fixed. A harmonic of wavenumber `κ`
continued from still water to height `z > 0` acquires the factor `exp(κz)`.
This amplifies errors in the shortest waves. The size of the resulting
error depends on floating-point arithmetic. See [sec-recovery-plane](@manual).

[tut_crest_plane-3](@example)

The finite-depth test in this step concerns a different limit. Scale
both graph heights by a parameter `λ`. For source height `1.5 m`, depth
`1 m` and wavenumber `2 rad/m`, the nearest denominator zero gives a
radius below one, so the series cannot reach `λ = 1` for a distinct
target. In deep water the single-mode multiplier is an entire exponential
in `λ`. See [prop-radius](@manual) and [transfer](@manual).

## Recover the velocity and pressure

Restore the highest sampled node as the reference. The probe now lies
below that plane, so the exponential factor decays. Check three orders
and sample each column from `−3 m` to the local surface. The `WaterWaveBase`
call `subsurface_kinematics` multiplies the specific dynamic pressure by the
seawater density `1025 kg/m³` to return Pascals. See [fast](@manual) for both interfaces.

[tut_crest_plane-4](@example)

[The probe moves up the crest line of one steady wave. Compare the reconstructed velocities with the conformal profile as the probe crosses still water. The two reference planes use identical surface samples.](@animation:anim-crest-plane)

## Find the first obstructing pole

The examples of [Wilkening2015](@cite), pp. 190–193, equations (3.23)–(3.25)
and Figure 7, illustrate how complex singularities limit a horizontal series
even along a smooth surface. For the periodic packet in [sec-packet](@manual)
and the local Taylor disc test in [cor-disc](@manual), the pole at
`ℓ + i z_p = π/4 + 0.12i` clears the neighbouring lower crest. A Taylor series
centred at vertical step `l` below the higher crest (reserving `d` for still-water
depth) must span a disc of radius `l`. The returned `value` is squared distance
to the pole minus squared radius, in square metres.

[tut_crest_plane-5](@example)

The critical upward step is approximately [pole_d_crit](@number) metres. A negative
clearance places the pole inside the disc. A positive clearance excludes
this particular pole. Check all periodic images and other singularities
before using a local series. For measured data, also check the period,
the vertical datum, the units, whether the sampling grid resolves the crest,
and that the surface residual bound passes your target tolerance.
