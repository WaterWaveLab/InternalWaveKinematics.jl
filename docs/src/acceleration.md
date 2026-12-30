<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Certified velocity gradients, acceleration, and pressure

Extend rigorous surface-residual certification from velocities to velocity gradients, Lagrangian material accelerations, and Bernoulli dynamic pressures at any interior depth.

Wave-load formulas on offshore piles and submerged bodies depend on fluid acceleration and dynamic pressure as much as on velocity. Bounding both quantities rigorously requires sharp second-derivative estimates on harmonic balls together with a second residual bound on the Eulerian potential rate ``\chi = \partial_t \phi``. See [acceleration](@manual) for complete proofs of every constant.

## Sharp two- and three-dimensional harmonic Hessian bounds

For a harmonic error ``e`` satisfying ``|e| \leqslant R`` on an open ball of radius ``\rho`` around an interior point ``P``, twice differentiating the Poisson integral representation of [Axler2001](@cite), p. 12, at the centre and integrating over the boundary sphere proves the sharp operator 2-norm Hessian bounds, respectively in two-dimensional fluid (one-dimensional waves) and three-dimensional fluid (two-dimensional waves):

```math
\lVert \nabla^2 e(P) \rVert_2 \leqslant \frac{8 R}{\pi \rho^2}, \quad \lVert \nabla^2 e(P) \rVert_2 \leqslant \frac{20 R}{3 \sqrt{3} \rho^2}.
```

Both constants ``8 / \pi \approx 2.5465`` and ``20 / (3 \sqrt{3}) \approx 3.8490`` are attained for bounded harmonic functions on a ball by the discontinuous boundary data ``R\,\mathrm{sgn}(\cos 2\theta)`` in 2D and ``R\,\mathrm{sgn}(3 \cos^2 \theta - 1)`` in 3D, and approached arbitrarily closely by smooth approximations for continuous boundary data; see [thm-hessian](@manual). Evaluate these guaranteed bounds with [`hessian_bound_1d`](@ref) and [`hessian_bound_2d`](@ref).

## Propagating two residuals to acceleration and pressure

Given a certified potential residual (`cert_phi`, giving velocity error ``\epsilon_u`` and Hessian error ``\epsilon_H``) and a certified Eulerian potential-rate residual (`cert_chi`, giving rate error ``R_{\chi}`` and Eulerian acceleration error ``\epsilon_t`` in the same Bernoulli gauge), the triangle inequality yields guaranteed pointwise bounds on the Lagrangian material acceleration error ``\epsilon_a`` and Bernoulli dynamic pressure error ``\epsilon_p``:

```math
\epsilon_a = \epsilon_t + G \epsilon_u + U \epsilon_H + \epsilon_u \epsilon_H, \quad
\epsilon_p = \rho_w \left(R_{\chi} + \left(U + \frac{\epsilon_u}{2}\right)\epsilon_u\right),
```

where ``U`` bounds the trial speed ``|\nabla \tilde{\phi}|`` and ``G`` bounds ``\lVert \nabla^2 \tilde{\phi} \rVert_2``; see [prop-kinematics](@manual). Compute all enclosures in `Arb` arithmetic with [`certify_kinematics_1d`](@ref) and [`certify_kinematics_2d`](@ref). Because one-dimensional certificates normalize horizontal lengths by ``k_0 = 2 \pi / L`` while leaving ``\phi`` unchanged in [`certify_field`](@ref), scale both the Eulerian rate trace and its trial by ``1 / k_0^2`` before calling [`certify_kinematics_1d`](@ref) when ``L \neq 2 \pi``, then multiply returned velocities by ``k_0``, Hessians, potential rates, and pressures by ``k_0^2``, and accelerations by ``k_0^3`` (see the period-scaling conversion table in [symbols](@manual)); two-dimensional certificates already operate in physical units.
