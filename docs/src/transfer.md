<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Convergence of modal and graph transfers

Separate the three limits that govern fast subsurface kinematics: the horizontal Fourier ceiling, the local vertical Taylor disc, and the shape-expansion radius of graph-to-graph transfer.

Three distinct analytic obstructions control whether a fast subsurface expansion converges beneath a steep crest. See [transfer](@manual) for all proofs, explicit tail constants, and the periodic pole example.

## Modal ceiling and vertical Taylor discs

If the potential trace on a reference plane ``z = z_r`` extends holomorphically to the complex horizontal strip ``|\mathrm{Im}\, x| < \sigma`` with bound ``M``, truncating the flat-bed harmonic sum beyond wavenumber index ``K`` obeys an explicit geometric tail bound in both one and two horizontal dimensions; see [thm-modal](@manual). The exact modal ceiling is ``z_r + \sigma_{\star}``, where ``\sigma_{\star} = -\mathrm{limsup}_{|\xi_j| \to \infty} (\log |\hat{f}_j|) / |\xi_j|`` (distinct from any certified analytic strip half-width ``\sigma \leqslant \sigma_{\star}``). Shifting the reference plane from ``z_r`` to ``z_r'`` multiplies each Fourier coefficient by ``C_k(z_r')``, shifting ``\sigma_{\star}`` by ``-(z_r' - z_r)`` and keeping the ceiling ``z_r + \sigma_{\star}`` invariant across every admissible plane below the troughs; see [prop-ceiling](@manual).

A local vertical Taylor transfer about a point ``(x_0, z_r)`` tests instead the open complex disc of radius ``l = z_c - z_r`` reaching the crest at height ``z_c`` (reserving ``d`` for still-water depth). By [cor-disc](@manual), a singularity at horizontal offset ``ℓ`` and height ``z_p`` (i.e., ``ℓ + i z_p``) enters that disc precisely when

```math
ℓ^2 + (z_p - z_c)^2 + 2 l (z_p - z_c) < 0.
```

Evaluate this criterion directly with [`disc_criterion`](@ref). On the periodic pole packet in [sec-packet](@manual) inspired by [Wilkening2015](@cite), pp. 190–193, a singularity above a neighbouring lower crest halts horizontal Fourier summation everywhere across the period while leaving a local vertical Taylor disc convergent below the critical step and divergent already at the critical step itself.

## Corrected Bateman–Swan–Taylor graph transfer

Let ``V_j`` denote the vertical-derivative multiplier on ``z = 0`` (symbol ``k^j`` for even ``j`` or deep water, ``k^j \tanh(k d)`` for odd ``j`` at finite depth) and write ``E_j(f) u = (f^j / j!) V_j u``. Transferring harmonic data from a source graph ``z = \eta_1(x)`` (index 1) to a target graph ``z = \eta_2(x)`` (index 2) via the ``H_2`` operator of [Bateman2003](@cite), pp. 78 to 83, requires first inverting source evaluation onto the flat plane to obtain ``\xi_m`` and then evaluating on the target:

```math
\xi_0 = \psi, \quad \xi_m = -\sum_{j=1}^m E_j(\eta_1) \xi_{m-j}, \quad H_{2,m} \psi = \sum_{j=0}^m E_j(\eta_2) \xi_{m-j}.
```

Printed Eqs. (21b), (22), and (23) of [Bateman2003](@cite), p. 82, contain three distinct misprints: equation (21b) omits the factorial in ``(m - n)!`` and prints ``\tan`` in place of ``\tanh``; equation (22) defines an auxiliary sum with the target elevation that cancels every positive degree and yields ``-\psi`` at degree zero; and equation (23) repeats the target in the quadratic mixed product. Implementing the corrected recurrence in [`h2_transfer`](@ref) restores both the exact linear coefficient ``b k \tanh(k d)`` and the exact quadratic coefficient ``(b k)^2 / 2`` for a single mode transferred from ``\eta_1 = 0`` to ``\eta_2 = b``; see [prop-h2](@manual).

At finite depth ``d``, even for one mode of wavenumber ``k`` between distinct constant elevations ``a \neq 0`` and ``b \neq a``, source inversion possesses the finite convergence radius

```math
|\lambda_0| = \frac{\sqrt{d^2 + \pi^2 / (4 k^2)}}{|a|},
```

computed by [`transfer_radius`](@ref); see [prop-radius](@manual). Equal graphs ``b = a`` cancel denominator poles in the composite transfer ``H_2`` only (returning the identity), whereas source inversion itself still sees the pole at ``a \neq 0``. For general analytic periodic graphs in one horizontal dimension, [thm-wiener](@manual) proves explicit weighted Wiener-norm convergence bounds complementing the Sobolev analysis of [Nicholls2009](@cite).
