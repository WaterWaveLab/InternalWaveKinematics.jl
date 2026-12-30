// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#show raw.where(block:true): set par(leading:0.36em)

= Five experiments with submerged probes <experiments>

Each experiment starts with a prediction that can be made on paper. Run its five steps in order in one Julia session. The examples use `InternalWaveKinematics` together with `SteadyWaterWaves` for a steady reference wave, `HighOrderSpectral` for time evolution, `WaterWaveBase` for observations and `Arblib` for enclosures. A fresh session between experiments is optional.

== Which plane gives a reliable velocity inside a crest? <exp-crest>

=== Predict the first two coefficients

A cosine of wavenumber $k$ travels from the plane $a$ to the plane $b$ above a bed at $-d$. Its multiplier is $cosh(k(d+b))/cosh(k(d+a))$ by the vertical modes of @Dommermuth1987. Put $a=0$. The first two corrections in powers of $b$ are $b k tanh(k d)$ and $(b k)^2/2$. The second must be positive. Equation (23) of @Bateman2003 subtracts an extra $(b k tanh(k d))^2$ in this example. Compare the signs before looking at the full sum in @prop-h2.

#example("tut_crest_plane-1")

=== Put a probe above still water

Use metres and seconds with gravity and wavenumber set to one. The deep-water wave of @Clamond2018b has steepness $k H_w/2=0.30$. A probe $0.1$ m below its crest still stands about $0.252$ m above still water. Take the conformal velocity there as a reference and reconstruct from just 65 surface values by the expansion of @West1987.

The travelling wave gives $phi_t=-c u+c^2/2-B$ with phase speed $c$ and Bernoulli head $B$ in the gauge of `SteadyWaterWaves`. Subtract half the squared speed from $-phi_t$ for the dynamic pressure per unit density. Symmetry makes the horizontal acceleration $(u-c)u_x+w u_z$ vanish under the crest. The vertical component gives a more demanding test.

#example("tut_crest_plane-2")

The seventh order suffices for velocity, potential rate and pressure per unit density at an absolute tolerance of $10^(-5)$ in the chosen units. Vertical acceleration needs another spatial derivative and reaches that tolerance at order nine.

=== Change only the reference height

A deep-water mode of wavenumber $kappa$ gains a factor $exp(kappa z)$ on the way up from still water. Keep the probe and the expansion order fixed. Even roundoff in a short wave can dominate the answer in @sec-recovery-plane.

#example("tut_crest_plane-3")

The amplified velocity error from the still-water plane exceeds $10^8$~m/s, although its exact digits depend on floating-point rounding and compiler optimisation.

The second test here concerns a separate limit. Multiply both graph heights by $lambda$. At depth one the nearest denominator zero puts the radius below one for a source at $1.5$ and wavenumber two. For a distinct target the series cannot reach $lambda=1$. The deep-water exponential is entire by @prop-radius.

=== Recover the velocity and pressure

Restore the highest sampled node as the reference. Check that the error falls at each successive order. Sample the water from $-3$ m up to the local surface and use a density of $1025$ kg/m³ to compare the pressure in pascals with the result per unit density in @fast.

#example("tut_crest_plane-4")

#animation("anim-crest-plane", caption:[The probe moves up the crest line of one steady wave. Compare the reconstructed velocities with the conformal profile as the probe crosses still water. The two reference planes use identical surface samples. The arrows use the crest plane at order seven. The scale for $u$ is logarithmic above 0.5~#box[m/s].], width:100%, placement:none) <fig-anim-crest-plane>

=== Find the first obstructing pole

The horizontal series studied by @Wilkening2015 can diverge on a regular part of a graph. The vertical disc test in @sec-packet uses a different field. Its pole at horizontal offset $ell=pi/4$ and height $0.12$ clears the lower crest. A disc centred a vertical step $l$ below the higher crest needs radius $l$ to reach it. Subtract the squared radius from the squared distance to the pole as in @cor-disc.

#example("tut_crest_plane-5")

The sign changes at a step $l$ of approximately #number("pole_d_crit") metres. A negative value puts the pole inside. A positive value excludes only this pole. Check all periodic images and any other singularities.

For a measured wave, verify the period, vertical datum and units. Check that the grid resolves the crest and that the velocity error bound from the surface residual meets the probe tolerance.

== How deep must a probe sit to pass a velocity test? <exp-missing>

=== Predict the error by hand

Reverse the trial and the trace in @first-wave. The missing potential $exp(z)cos x$ gives a velocity error of magnitude $exp(-s)$ at depth $s$. The maximum principle of @Axler2001 gives a uniform potential bound of one. The surface discrepancy has oscillation $D=2$ and derivative bounds $D_1=D_2=1$, with $A=D_2$. The flat collar gives vertical bound $2 sqrt(D A)$ and hence speed bound $sqrt(1+8)=3$. At depth one expect $4/pi$ instead. Use the ball arithmetic of @Johansson2017 at 192 bits.

#example("tut_missing_mode-1")

=== Decide at two depths

For a flat surface the disc in @lem-ball-radius has radius $s$. The gradient bound of @Kresin2010 is $4/(pi s)$, which first meets a tolerance of $1.3$ at about $0.9794$. Try a depth on either side. For the Hessian compare the exact norm $exp(-s)$ with $8/pi$ at depth one from @thm-hessian.

#example("tut_missing_mode-2")

The larger bound at the surface leaves the question open even though the exact error is only one.

=== Find where the collar hits the bed

Take $S=1$ as a slope bound and $Q=1$ as a bound on $|eta''|$. Keep $D=2$ and $A=1$. The unrestricted optimum in @prop-collar is about $0.719$. Reduce the available water thickness $H$ to one eighth. The proposed barrier now extends through the bed.

#example("tut_missing_mode-3")

=== Recover a valid bound and prove a failure

Choose a width $delta<H$ and balance the two terms of @lem-collar by adjusting the exponential rate. Check the strict clearance before rounding the width for display. Then return to the deep-water example. A lower bound of one proves failure at tolerance $0.9$ by @sec-decision. The upper bound alone leaves the question open.

#example("tut_missing_mode-4")

#animation("anim-shallow-collar", caption:[A shallow bed narrows the collar. Follow the width $delta$ and the vertical derivative bound $B_z$ as $H$ decreases, with $D=2$ and $D_1=A=S=1$. Each $Q$ bounds $|eta''|$. The fourth curve repeats $Q=1$ at the smaller oscillation $D=0.001$. The widths nearly coincide once the bed limits all four collars.], width:100%, placement:none) <fig-anim-shallow-collar>

=== Put the bed velocity in metres per second

Put the bed one unit below still water. The mode now has vertical factor $cosh(z+1)/cosh(1)$ by @Dommermuth1987. At the bed the vertical velocity vanishes and the maximum horizontal error is $1/cosh(1)$. The strip estimate in @thm-strip attains that value.

#example("tut_missing_mode-5")

For a wavelength of 50 m the length unit is $50/(2pi)$ metres and the velocity unit is $sqrt(9.81 times 50/(2pi))$ m/s. The maximum error of about $5.726$ m/s meets a tolerance of $6$ m/s. At $5$ m/s use the value at $x=pi/2$ as a matching lower bound to prove failure.

For measured data, verify the period, datum, bed depth and velocity conversion in @sec-period-scales. Refine the sampling cover until `decision` gives `:pass` or an independent lower bound proves failure.

== Can a tiny fitting residual hide a large crest error? <exp-stokes>

=== Predict the height difference

Set gravity and wavenumber to one and take a deep-water wave of steepness $k H_w/2=0.40$. The crest should stand $0.8$ above the trough. Use the potential coordinates of @Stokes1880 and the conformal description of @Clamond2018b. With no clustering, the strip angle $q$ gives the displacement $X(q)-q=sum_j Y_j sin(j q)$ and height $m+sum_j Y_j cos(j q)$. Only odd indices contribute to the height difference between $q=0$ and $q=pi$.

#example("tut_stokes_fit-1")

Keep this finite map with 320 positive modes and prescribe the trace $c(X(q)-q)$. The following bounds concern these data. Solving the steady wave and truncating its map introduce separate errors.

=== Check a fit at two points on the crest line

Start with 24 sines and 192 equally spaced physical abscissae. The potential vanishes at both ends of a half period. Symmetry leaves 95 independent observations. Invert the map at each abscissa and fit by least squares.

At conformal depth $b$ on the crest line put $J(b)=sum_j j Y_j exp(-j b)$. The horizontal velocity is $c J(b)/(1+J(b))$ and the vertical component vanishes. The height derivative is $-(1+J(b))$. Positivity of the retained coefficients makes the absolute height residual an upper bound on the remaining error in $b$. Include this uncertainty when comparing velocities.

#block(breakable:false)[
#example("tut_stokes_fit-2")
]

Compare the crest error with the uniform bound. Half a unit lower compare the error with its own depth bound.

=== Test a point the fit never saw

Raise the mode count to 48 and compare fits on 192 and 100 points. The coarser grid leaves 49 independent equations for 48 unknowns. In the modal expansion of @Dommermuth1987 the factor $exp(j z)$ amplifies high modes near the crest. Differentiating introduces another factor $j$.

#example("tut_stokes_fit-3")

The ninth point of the independent cover lies between the crest and the first positive fitting abscissa. The absolute discrepancy there exceeds $0.004$ despite agreement to about fifteen decimal places at the fitting points. The crest velocity error is about $0.218$.

=== Keep the modes and add observations

Use 384 fitting points and keep the same verification cover of 4096 points. Compare the new upper bound with a verified lower bound from the coarse fit. This comparison proves a reduction by more than a factor of one million.

#example("tut_stokes_fit-4")

#animation("anim-stokes-adverse", caption:[More samples suppress the residual peaks. The left panels show the discrepancy near the crest on the independent cover. The right panels compare the ball and contour bounds at depth $7/8$ as the number of fitting points increases. Intermediate fits need not improve monotonically.], width:100%, placement:none) <fig-anim-stokes-adverse>

=== Choose a bound for a submerged probe

The ball estimate uses $4R sqrt(1+S^2)/(pi s)$ at vertical depth $s$ with slope bound $S$. The strip estimate in @thm-strip damps short waves exponentially. A direct comparison on a conformal contour avoids differentiating the surface mismatch. At conformal depth one half the contour lies less than $0.855$ vertical units below the local surface. The probe at $7/8$ therefore clears it as required by @thm-contour.

#example("tut_stokes_fit-5")

The bounds round outwards in units of $sqrt(g/k)$. The ball bound is about #number("contour_ratio_drop") times the contour bound. Only the contour resolves the tolerance of $10^(-13)$.

For a fitted wave, check the physical period, length unit and elevation datum. Test the fit on an independent cover. Verify $G_c lt.eq.slant s$ and the wider strip condition $E<1$ before comparing the contour bound with the velocity tolerance.

== What does a certificate say about an evolving wave? <exp-hos>

=== Follow a crest for a quarter period

Use `HighOrderSpectral` with a spatial period of $2pi$ m, gravity of one m/s² and deep water. Initialise the wave of @Clamond2018b at steepness $0.12$. A crest travelling at speed $c$ should reach $x=pi/2$ at time $pi/(2c)$. Evolve the elevation and surface potential of @Zakharov1968 at order seven following @West1987. Find the closest of the 65 nodes to the predicted crest. Use `cutoff=32` and sample at $x=pi/2$, $0.25$ m below still water.

#example("tut_hos_certification-1")

=== Keep the snapshot fixed

Vary the order of the flat traces in @Dommermuth1987 and use `cutoff=32` at each order to retain the native 32 positive modes. The 512 cover nodes and the strip estimate of @bounds enclose the trace mismatch between samples. The first row gives potential residual bounds in m²/s. The second gives surface velocity error bounds in m/s.

#example("tut_hos_certification-2")

The bound compares the retained modal field with the harmonic solution for the supplied Fourier data. Initialisation and time integration require their own convergence tests.

=== Expose upward amplification

Start a fresh wave at steepness $0.25$ and keep every mode on the padded grid. Products of surface harmonics generate short waves beyond the original band. Continuing these modes upwards from still water amplifies their errors. A large upper bound leaves the tolerance unresolved.

#example("tut_hos_certification-3")

=== Compare three repairs

First restrict the trial to the native band with `cutoff=32`. Then move that band to the highest sampled plane. Finally fit 24 sines to the symmetric wave. Test each trial against the same continuous trace.

For acceleration use a separate test on a flat surface. Prescribe $phi=exp(z)sin(x-t)/4$ and its Eulerian rate $chi=-exp(z)cos(x-t)/4$ at time zero. Replace both amplitudes by $255/1024$ in the trials so that the enclosures in @prop-kinematics have measurable widths.

#block(breakable:false)[
#example("tut_hos_certification-4")
]

#animation("anim-hos-evolution", caption:[The modulated wave group travels for one carrier period. The velocity and pressure samples follow the moving surface. The velocity error bound under the highest sampled node uses the retained modes of each snapshot.], width:100%, placement:none) <fig-anim-hos-evolution>

The moving group uses a separate carrier of steepness $0.24$ on a double period. Multiply its initial elevation and potential by $0.8-0.2 cos(x/2)$. The highest sampled column may change from frame to frame. The pressure excludes the hydrostatic contribution. Both the samples and the bound use `cutoff=32`. The plotted coordinates are rounded for display. The bound uses the unrounded geometry with $s=0$ at the surface. It covers the modal velocity error and excludes the separate Taylor sampling error and floating-point roundoff.

=== Test containment and choose a tolerance

At $x=1/3$ and $z=-1$ put $b=exp(-1)/4$. The exact velocity is $(b cos x,b sin x)$. Add the upward convective term $b^2$ to the Eulerian acceleration $(b sin x,-b cos x)$. The dynamic pressure is $1025(b cos x-b^2/2)$ Pa. Evaluate each quantity independently at 256 bits and check containment.

#example("tut_hos_certification-5")

Converting to millimetres per second settles the tolerance of two and leaves the tolerance of one open. For observations, verify the length scale, bed depth, density, pressure gauge and rate data before using @acceleration.

== Where is the crest when waves cross? <exp-directional>

=== Predict the speed of an oblique mode

Start with two horizontal periods of $2pi$ and a flat surface in deep water. Omit $cos(x+y)$ from the potential. Its wavevector has length $sqrt(2)$, so the vertical factor of @Dommermuth1987 gives speed error $sqrt(2)exp(sqrt(2)z)$. At depth one the exact error is about $0.344$. The ball bound of @Kresin2010 is $3/2$. Compare this with the distinct Hessian constant $20/(3 sqrt(3))$ in @thm-hessian.

#example("tut_directional_2d-1")

=== Find a crest missed by the grid

Use metres and seconds from now on. Set the horizontal periods to $4pi$ and $2pi$ metres. With phase $theta=x/2+y$ prescribe
$ eta=0.12 sin(x/2)+0.08 sin y-0.04 cos theta. $
All three contributions reach their maxima at $(pi,pi/2)$. The height is $0.24$ m, yet a grid of 18 points per direction misses the crest by half a cell along both axes. Include both signs of each frequency in the spectrum. Check that the enclosing rectangle from @sec-crest covers this point after five subdivisions.

The trial $exp(kappa z)cos theta$ has $kappa=sqrt(5)/2$ and unit potential amplitude in m²/s. Its vertical velocity at $z=-0.25$ m under the crest is negative. Prescribe the surface data by replacing the exponential with its degree-six polynomial at $kappa eta$. Form this trace by direct convolution so that the verification degree can change independently.

#block(breakable:false)[
#example("tut_directional_2d-2")
]

=== Catch an aliased product

Multiplying by the surface extends the index range from seven to eight. On a grid of 16 points, indices eight and minus eight are indistinguishable. Change just the first grid size to test @eq-no-alias. On the valid grid the degree-four Taylor remainder accounts for over half the residual bound.

#example("tut_directional_2d-3")

The terms `D1` and `D2` enclose the horizontal gradient norm and the absolute Laplacian of the discrepancy, respectively. Their separate losses appear in @prop-losses.

=== Resolve the residual and the pressure

Raise the verification degree to twelve, double the sampling density and refine possible maxima twice. The Taylor tail now falls below $10^(-12)$. To find the actual mismatch use $abs(eta) lt.eq.slant 0.24$. At the crest $cos theta=-1$ and every omitted term attains its largest magnitude with the same sign. With $a=0.24 kappa$ the maximum absolute mismatch is
$ exp(a)-sum_(j=0)^6 a^j/(j!). $
Check that the computed bounds enclose this number. For the material derivative prescribe phase $theta-t$ on the fixed graph. At time zero the rate has a sine in place of the cosine. Certify this trace separately. A freely evolving gravity wave would also have to satisfy the free-surface equations in @foundations.

The analytic trial gives a separate check at the probe. Put $F_*=exp(-kappa/4)$ for its vertical factor at $z=-1/4$. At phase $pi$ both horizontal velocities and the vertical Eulerian acceleration vanish. The vertical velocity is $w=-kappa F_*$ and $partial_z w=-kappa^2 F_*$. Their product gives the upward material acceleration $kappa^3 F_*^2$. The dynamic pressure is $-rho_w w^2/2$ since the potential rate vanishes there. These values test the trial at the centre of the enclosures. The radii account for its mismatch with the prescribed traces.

#example("tut_directional_2d-4")

#animation("anim-directional-2d", caption:[The crest lies between the sample points of the 18 by 18 grid. The middle panels magnify the boxes around the crest and give their widths in metres. The dashed line marks each section. The speed contours use the full exponential trace sampled on a finer grid of 48 by 36 points.], width:100%, placement:none) <fig-anim-directional-2d>

The four static panels show the exact subdivision boxes at levels 0, 2, 4 and 7. The online animation interpolates smoothly between consecutive integer levels. Each interpolated endpoint is a convex combination of the corresponding endpoints of two enclosing boxes, so the intermediate box still contains the crest. The transverse coordinate changes with the section, independently of the subdivision.

=== Test a sampled field in physical units

Sample the full exponential trace on a grid of 13 by 13 points. Reconstruct the field to fourth order following @West1987. Incompressibility supplies the final diagonal entry of the velocity gradient, so a zero trace checks consistency by construction.

#example("tut_directional_2d-5")

The probe lies $0.49$ m below the crest. In the residual calculation `density=2` refines a grid. In the pressure calculation `density=1025` specifies kg/m³. The velocity tolerance of $0.02$ m/s holds for the supplied snapshot. Errors in sampling the underlying continuous flow remain outside that guarantee.

For a measured directional sea, verify both periods, the datum and the bed depth. Check the grid counts against @eq-no-alias. Raise the degree until `trunc` is small compared with $R$, then check that `decision` returns `:pass` in physical units.
