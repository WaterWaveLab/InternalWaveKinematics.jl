<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Two-dimensional bounds and crest enclosures

Certify velocity errors, enclose global free-surface crests, and evaluate ball-arithmetic velocities of a harmonic trial beneath doubly periodic short-crested water waves.

In two horizontal dimensions, surface elevation and harmonic trial potentials are represented as signed Fourier dictionaries over a doubly periodic rectangle of periods ``2 \pi ℓ_1`` and ``2 \pi ℓ_2``, following the periodic physical-wavevector convention of [Nicholls2009](@cite) and arbitrary-precision interval transforms in `Arblib` ([Johansson2017](@cite)). See [two-dimensional](@manual) for all proofs of the alias-free Horner convolution and remainder accounting.

## Doubly periodic geometry and Horner certification

Calling [`geometry`](@ref) with node counts `(N₁, N₂)` (passed as argument `Q`, reserving mathematical ``Q`` for ``\max |\Delta_x \eta|``) certifies uniform bounds on ``|\eta|``, surface slope ``S``, Laplacian ``Q``, and positive minimum water thickness ``H_{\min} > 0`` across the full continuous cell by combining nodal `Arb` DFT values with exact second-moment cell padding; see [lem-cell](@manual). Calling [`certify_2d`](@ref) requires the prescribed surface potential trace to lie inside the working mode band ``B`` and evaluates the vertical profile of every retained harmonic mode on ``z = \eta(x, y)`` by Horner expansion of degree `degree` in powers of ``\eta`` on an alias-free product grid satisfying

```math
N_i > 2 (B_i + E_i), \quad i = 1, 2,
```

where ``B_i`` and ``E_i`` are the directional half-widths of the working band and elevation spectrum; see [sec-horner](@manual). When forming real harmonic fields with `arbspectrum` or [`certify_2d`](@ref), supplying matching explicit conjugate pairs `Dict((m, n) => c / 2, (-m, -n) => conj(c) / 2)` for both the prescribed trace and the trial avoids asymmetric cancellation loss and can tighten bounds substantially. Every discarded product mode (`dropped`), vertical Taylor remainder (`trunc`), out-of-band trial mode (`far`), and user remainder (`extra`) is tracked rigorously via absolute Fourier moments ``(M_0, M_1, M_2)`` bounding value, gradient length, and absolute Laplacian; see [prop-losses](@manual).

## Sharp 3D interior balls, density covers, and crest enclosure

Setting `density = 2` or higher evaluates the frozen-direction stationary gradient and Laplacian covers to tighten ``D_1``, ``D_2``, and the collar bound `graph`; see [prop-frozen](@manual). At vertical depth ``s > 0`` below the surface, [`atdepth`](@ref) combines the uniform collar bound with the sharp three-dimensional harmonic gradient estimate of [Kresin2010](@cite),

```math
|\nabla e(x, y, \eta(x, y) - s)| \leqslant \frac{3 R \sqrt{1 + S^2}}{2 s},
```

where ``3 / 2`` is optimal on a three-dimensional ball; see [thm-ball](@manual). Use [`crest_enclosure`](@ref) to cover all global maximizers of ``\eta`` in one enclosing rectangle modulo the periods and one certified height interval (together with the surviving cell count, without claiming separate maxima are isolated individually), and use [`gradient`](@ref) to evaluate ball-arithmetic velocities ``(u, v, w)`` of the supplied harmonic trial at a given position (verifying wetness and adding the reconstruction error bound separately); see [sec-crest](@manual).
