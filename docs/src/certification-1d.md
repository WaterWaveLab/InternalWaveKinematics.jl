<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Guaranteed 1D velocity bounds

Enclose the continuous surface residual over one spatial period in ball arithmetic and convert it into guaranteed pointwise velocity bounds from the free surface to the bed.

Every one-dimensional bound runs in arbitrary-precision midpoint-radius ball arithmetic (`Arblib`, [Johansson2017](@cite)) after normalizing horizontal lengths by ``L / (2 \pi)`` so the period is ``2 \pi``. See [bounds](@manual) for every step of the proofs.

## Sharp interior balls and the surface collar

For any wet point at vertical distance ``s > 0`` beneath a surface of maximum slope ``S``, the reflected domain contains an open disc of radius ``\rho \geqslant s / \sqrt{1 + S^2}``; see [lem-ball-radius](@manual). Applying the sharp harmonic gradient estimate of [Kresin2010](@cite) yields the interior velocity bound

```math
|\nabla e(x, \eta(x) - s)| \leqslant \frac{4 R \sqrt{1 + S^2}}{\pi s},
```

where the constant ``4 / \pi`` cannot be lowered for general bounded harmonic functions; see [thm-ball](@manual).

Up to and on the free surface ``s = 0``, [`collar_bound`](@ref) constructs an exponential barrier across a thin layer ``\eta(x) - \delta < z < \eta(x)`` of thickness ``0 < \delta < H_{\min}`` using an admissible oscillation bound ``D \geqslant \max r - \min r`` (such as ``D = 2 R``), residual gradient bound ``D_1``, residual second-derivative bound ``A = D_2``, surface slope bound ``S``, and second-derivative bound ``Q \geqslant \max |\eta''|``. If ``D = 0`` or ``A = 0``, the periodic residual is constant and the velocity error vanishes identically. Otherwise (``D, A > 0``), whenever the open-layer optimum ``\delta_{\star} = \ln(1 + \gamma_{\star} / a) / \gamma_{\star}`` with ``a = \sqrt{A / D}`` and ``\gamma_{\star} = Q + a`` clears the bed, the vertical error obeys ``B_z^{\star} = Q D + 2 \sqrt{D A}``; otherwise the code shrinks ``\delta`` strictly inside ``(0, H_{\min})`` and bisects the monotone balancing equation in `Arb` arithmetic before combining components in quadrature ``\sqrt{(D_1 + S B_z)^2 + B_z^2}``; see [lem-collar](@manual) and [prop-collar](@manual).

## Continuous cover, outward rounding, and decisions

Construct a surface with [`eulerian`](@ref) or [`conformal_surface`](@ref), certify single-valuedness ``X'(q) > 0`` and positive water depth with [`prepare`](@ref InternalWaveKinematics.prepare), and call [`certify_1d`](@ref) with positive analytic strip width ``\sigma`` to bound ``R``, ``D_1``, ``D_2``, and the uniform surface velocity error `graph`. Query normalized depth ``s`` (measured in units of ``L / (2 \pi)``) with [`bounds_at_depth`](@ref), which returns the minimum of the collar, interior ball, and conformal strip bounds. When working on a physical period ``L \neq 2 \pi`` with ``k_0 = 2 \pi / L``, multiply every length (``z``, ``\eta``, ``d``, ``s``, and strip depths) by ``k_0``: in `r = certify_field(f)`, the potential ``\phi`` stays unscaled, so convert physical depth ``s_{\mathrm{m}}`` via `b = bounds_at_depth(r.cert, r.depth_scale * s_m).best`, obtain the SI velocity upper bound via `upper_bound(b * r.velocity_scale)` (whereas `r.graph_physical` is already in metres per second), and test a physical tolerance `tol_mps` via `decision(b, tol_mps; scale = r.velocity_scale)`; by contrast, [`conformal_surface`](@ref) scales both lengths and potential by ``k_0`` so velocity stays in physical units; see the period-scaling conversion table in [symbols](@manual) and decision rules in [sec-decision](@manual). Convert any `Arb` bound to `Float64` strictly outward with [`upper_bound`](@ref) and [`lower_bound`](@ref), and never claim `:fail` from an upper bound alone without a guaranteed positive lower bound.
