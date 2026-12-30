<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Conformal strip and interior contour bounds

Tighten subsurface velocity bounds beneath steep one-dimensional waves by propagating residuals across a conformal strip or evaluating velocity errors directly on an interior contour.

Plain interior ball bounds decay only algebraically like ``1 / s`` with depth ``s`` and can overestimate the true velocity error by two orders of magnitude beneath nearly limiting crests. When a one-dimensional wave comes from a holomorphic conformal map following [Clamond2018b](@cite), pp. 495–498, [`strip_bound`](@ref) damps each strip mode exponentially with conformal depth, while [`contour_bound`](@ref) samples the velocity mismatch directly on an interior contour to give one uniform bound valid on and below that contour. See [contour](@manual) for every proof.

## Conformal metric and strip attenuation

Constructing a surface with [`conformal_surface`](@ref) stores the supplied conformal strip depth ``D_c`` (infinite in deep water) and prescribed potential trace ``\psi(X(q)) = c (X(q) - q)``. Calling [`prepare`](@ref InternalWaveKinematics.prepare) subsequently certifies positive horizontal derivative ``X'(q) > 0`` and bounds the minimum conformal metric factor ``m_1`` and vertical depth conversion ``m_2``; see [lem-metric](@manual). Because the harmonic error ``e(Z)`` remains harmonic on the rectangular strip ``-D_c < \mathrm{Im}\, w < 0``, each positive mode ``j`` attenuates by ``\cosh(j (D_c - b)) / \cosh(j D_c)`` (or ``\exp(-j b)`` in deep water) at conformal depth ``b``. Calling [`strip_bound`](@ref) sums these attenuated amplitudes and unresolved tail in `Arb` arithmetic; see [thm-strip](@manual).

## Direct velocity bounds on an interior contour

For steep waves such as nearly limiting Stokes profiles with positive cosine amplitudes ``Y_j > 0``, ``c > 0``, a sine trial, ``0 < b < D_c``, even positive ``N = n``, and positive Laurent degree ``K``, evaluating the velocity mismatch directly along an interior horizontal conformal line ``\mathrm{Im}\, w = -b`` avoids differentiating a noisy surface residual altogether. Put ``r_j = \exp(-2 j D_c)`` (zero in deep water), ``a_j = Y_j / (1 - r_j)``, ``p_j = a_j \exp(-j b)``, ``t_j = a_j r_j \exp(j b)``, ``\delta_c = \sum_j j (p_j + t_j)``, and on the half-width sub-strip ``\tau = b / 2``, ``E = \sum_j j (p_j \exp(j \tau) + t_j \exp(-j \tau))``. Calling [`contour_bound`](@ref) verifies map injectivity ``m_1 > 0``, ``\delta_c < 1``, ``E < 1``, and the guaranteed physical clearance

```math
G_c = b + \frac{\sum_j (Y_j - p_j + t_j)}{\sqrt{1 - \delta_c^2}} \leqslant \mathrm{depth},
```

bounds the analytic Laurent tail ``T`` on the sub-strip of half-width ``b / 2``, samples the maximum nodal complex velocity mismatch ``S_c`` across ``N`` nodes on the contour, checks ``\theta = (\exp(1) \pi K / (2 N))^2 < 1``, and returns the fixed uniform bound ``(S_c + T) / (1 - \theta) + T`` valid everywhere on and below the admitted contour (requiring no further decay claim below it); see [lem-clearance](@manual) and [thm-contour](@manual). On the steep Stokes benchmark at ``k H_w / 2 = 0.40`` and depth ``7 / 8`` in [sec-verify-stokes](@manual), this reduces the interior velocity bound by a factor of [contour_ratio_drop](@number) relative to the sharp ball estimate.
