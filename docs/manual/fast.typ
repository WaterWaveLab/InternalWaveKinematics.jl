// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Fast subsurface reconstruction <fast>

A probe needs the velocity at one point. A load calculation may need it at many levels along a moving water column. Both calculations can reuse one snapshot, `field = kinematics(problem, eta, psi)`. The choice of recovery plane affects how errors in the surface data reach every one of these points.

== Choosing the recovery plane <sec-recovery-plane>

In the expansion of @Dommermuth1987 and @West1987 let $phi_m$ be the flat trace of graph degree $m-1$ on $z=0$. The first trace is $phi_1=psi$. With the indexing of @prop-h2 we have $phi_m=xi_(m-1)$. At order $M$, transferring to height $z_*$ by the corrected recurrence of @Bateman2003 in @sec-h2 gives
$ phi_"plane" (bold(x), z_*) = sum_(m=1)^M sum_(j=0)^(M-m) frac(z_*^j,j!) V_j phi_m (bold(x)). $ <eq-fast-plane-transfer>
Here $V_j$ takes the $j$th vertical derivative at zero. The power of the height and the factorial occur only once. With horizontal wavevector $xi$ write $kappa=|xi|$. For each retained mode the multiplier from $z_*$ to $z$ is
$ cases(frac(cosh(kappa(z+d)),cosh(kappa(z_*+d))) & quad "at finite depth", exp(kappa(z-z_*)) & quad "in deep water"). $ <eq-fast-vertical-factor>
Factoring out the leading exponential avoids overflow in the hyperbolic quotient. At the bed $w=0$. Just above it, `expm1` preserves the small difference $1-exp(-2 kappa(z+d))$ in the vertical derivative.

At finite depth the inversion uses the still-water origin. In deep water at orders $M>1$ the code translates the origin to $z_*$ and inverts the trace on $eta-z_*$ directly. The exponential multiplier splits into a product under translation, so the common shift cancels degree by degree. This avoids subtracting large intermediate terms. At order one the only flat trace is $psi$.

The default `reference = :crest` sets $z_*$ to the largest sampled elevation. Every wet height on those columns is at or below the plane. A crest between nodes can be higher. Supply a verified upper bound as `reference` to cover such points too. With `reference = 0` an upward step amplifies short waves by $exp(kappa z)$ in deep water and by the hyperbolic quotient in @eq-fast-vertical-factor at finite depth.

With `unsteady = true`, supply `eta_t` and `psi_t` together or let the surface equations determine them. The rate $psi_t$ follows the moving surface, while $chi=phi_t$ is the Eulerian rate at fixed physical position. Their relation is
$ psi_t=chi(bold(x),eta)+w(bold(x),eta) eta_t. $
When computing these rates, `truncation = :west` truncates both surface equations consistently at order $M$ as in @West1987, while `:dommermuth_yue` retains the full products of the truncated vertical velocity as in @Dommermuth1987.

The code differentiates the truncated field at fixed physical position. It holds the inversion origin fixed during differentiation and accounts for motion of both the target trace and its normalising profile. At tied sampled crests the right derivative of $z_*$ is the largest $eta_t$ among the maximising nodes.

== Sampling points, grids and sections <sec-sampling>

Let $N_i$ count nodes along axis $i$, $N=product_i N_i$ and $L_z$ count requested levels. Write $cal(G)$ for the horizontal array shape, $N_1$ on a line or $(N_1,N_2)$ on a rectangle. The table uses `f` for the field, `h` for the levels and `x` for a periodic horizontal tuple `(x,)` or `(x,y)`.

#block(breakable:false)[
  #set text(size:9.5pt)
  #table(columns:(auto,auto,1fr), align:left, stroke:none, inset:4pt,
    table.hline(stroke:0.7pt+navy),
    table.header([Call],[Shape],[Outside the water]),
    table.hline(stroke:0.35pt+navy),
    [`kinematic_point(f, x, z)`],[One sample],[Raises `DomainError`],
    [`kinematic_grid(f, h)`],[$cal(G) times L_z$],[Marks dry nodes],
    [`kinematic_grid!(out, f, h)`],[$cal(G) times L_z$],[Same flags in `out`],
    [`kinematic_surface(f)`],[$cal(G)$],[All nodes are wet],
    [`kinematic_section(f, h; axis=i)`],[$N_i times L_z$],[As for the grid],
    table.hline(stroke:0.7pt+navy))
]

The default `geometry = :planes` uses fixed heights. Dry nodes have `wet == false` and `NaN` for the available field values. With `geometry = :terrain` each fraction from zero to one runs from a finite `bottom` to the local surface. Choose a bottom between the bed and the lowest sampled elevation. The bed is the default, so deep water needs an explicit lower level. A section fixes the transverse `index` and stores one temporary layer. The field owns reusable transform buffers. Give concurrent grid evaluations separate fields.

For a surface or terrain layer the code groups wet heights into slabs. Let $z_r$ be the centre plane and $h$ the longest absolute step. For $h>0$ the finite sum is tested on four circles of radii $B$ equal to $5h/4$, $2h$, $4h$ and $8h$. For a quantity with circle bound $M_B$, @eq-taylor gives the remainder $M_B q^(p+1)/(1-q)$ with $q=h/B$. The automatic search favours the lowest candidate degree meeting `atol` for all components and stops at degree 80. The default tolerance is the square root of machine epsilon.

With both `plane` and `degree` automatic, a failed test bisects a slab when its midpoint is distinct from its endpoints. A single point with `method = :taylor` can instead move the centre towards the target. A fixed plane or degree disables these retries. Inspect the reported remainder because the requested tolerance may then be missed.

For fixed shape order, Taylor degree and slab count per level, the `Float32` and `Float64` transforms in FFTW cost $O(L_z N log N)$ across the grid. The direct separable transforms for `Double64` and `BigFloat` cost $O(L_z N sum_i N_i)$ arithmetic operations.

== Material acceleration and the WaterWaveBase interface <sec-fast-interface>

Point and grid samples report the potential and velocity. They carry no acceleration. For an unsteady field, `kinematic_acceleration(field, x, z)` returns `velocity`, `eulerian`, `convective`, `total` and `gradient`. The material acceleration in @eq-acceleration is
$ bold(a)=frac(D bold(u),D t)=nabla phi_t+(nabla bold(u)) bold(u). $ <eq-fast-material-accel>
Analytic differentiation of the modes gives a symmetric velocity gradient of zero trace up to roundoff.

An unsteady sample also gives `phi_t` and `sample.dynamic_pressure`. The latter is $p_"dyn"/rho_w$ in m²/s². Both entries are `nothing` without time data. For an iterable of points the call `subsurface_velocity(field, points)` returns velocity tuples with the upward component last. Each record returned by `subsurface_kinematics(field, points)` includes velocity, material acceleration and `pressure` in Pa. The latter includes the density, which defaults to `field.density`. By @eq-pressure,
$ p_"dyn"=rho_w (-phi_t-frac(abs(bold(u))^2,2)). $
Both calls also accept a problem, an `(eta, psi)` state and the points. Loading `HighOrderSpectral` enables `kinematics(problem, state)` for a live wave snapshot.

== Reading finite-field and conditional physical indicators <sec-fast-indicators>

Without `strip`, `sample.indicator.physical` is `false`. The truncation indicators account for modes omitted by `cutoff` and the vertical Taylor remainder in exact arithmetic. Direct evaluation of all modes gives zero truncation error even when the recovered field is poor. The separate `order_increment` measures the last retained order's velocity contribution.

A strip bound on the true plane trace and bounds on retained coefficient errors activate the estimates of @thm-modal. Supply `width` and `potential` in `strip`. The default `coefficient_error` is zero, so include any errors in the retained coefficients explicitly.

#block(breakable:false)[
For a flat surface in deep water the four samples below represent $psi(x)=cos x$ exactly in the Fourier basis. The strip bound follows from $|cos(x+i y)| lt.eq.slant cosh(1)<2$ for $|y| lt.eq.slant 1$. The retained coefficients are exact in this example.

```julia
using InternalWaveKinematics
psi = [1.0, 0.0, -1.0, 0.0]
band = (width=1.0, potential=2.0, coefficient_error=0.0)
f = kinematics(2pi, zeros(4), psi; order=1, strip=band)
sample = kinematic_point(f, (0.0,), -1.0)
@show sample.indicator.physical sample.indicator.velocity
```
]

A physical point estimate on a local disc also requires `method = :taylor` and a fixed `plane` inside the strip. Supply the disc `radius`, `potential` and `velocity` with the target strictly inside. The strip bounds derivative errors and the disc bounds the remaining series. For an unsteady field include `time_potential` in the relevant bounds and allow for `time_coefficient_error` in the strip. An unsteady strip without `time_potential` gives infinite rate and pressure indicators.

These physical indicators are conditional on the supplied data and exclude roundoff. For an outward enclosure of the velocity error of the retained harmonic trial, use `certify_field(field)` or, with a live spectral problem and state, `certify_hos(problem, state)`. The estimates in @bounds and @two-dimensional exclude both sampling roundoff and errors in the preceding evolution.
