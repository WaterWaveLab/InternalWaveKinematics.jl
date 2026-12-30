<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Formulation and flat-bed reflection

State the periodic water-wave Laplace problem and show why the surface residual controls the interior potential error everywhere in the fluid.

Given a smooth single-valued periodic free surface ``z = \eta(x)`` above a flat impermeable bed at ``z = -d`` (or deep water ``d = \infty``, where both the exact potential and every trial potential remain bounded as ``z \to -\infty``) and a surface velocity potential ``\psi(x)``, the interior potential solves Laplace's equation with Dirichlet data on the free surface and homogeneous Neumann data on the bed, following [Craig1993](@cite), p. 74, equations (2.1)–(2.3). See [foundations](@manual) for the complete formulation and proofs.

## Boundary-value problem and error residual

Any admissible harmonic trial potential ``\tilde{\phi}`` that already satisfies ``\Delta \tilde{\phi} = 0`` in the water and ``\partial_z \tilde{\phi}(x, -d) = 0`` on the bed (or boundedness at depth when ``d = \infty``) produces a harmonic error ``e = \phi - \tilde{\phi}`` whose surface trace is the computable residual

```math
r(x) = \psi(x) - \tilde{\phi}(x, \eta(x)).
```

Because ``\partial_z e = 0`` on ``z = -d``, even reflection across the flat bed extends ``e`` harmonically to the doubled periodic domain ``-2d - \eta(x) < z < \eta(x)`` (adapting the odd Dirichlet reflection of [Axler2001](@cite), Theorem 4.12, p. 68, as proved in [lem-reflection](@manual)). By the maximum principle of [Axler2001](@cite), p. 7, on this extended domain (and the floor-removal argument for bounded deep-water fields, excluding unbounded harmonic errors such as ``e = z``), ``|e(x, z)| \leqslant R := \max |r|`` holds at every wet point; see [lem-reflection](@manual). Similarly, subharmonicity of ``|\nabla e|^2`` implies that the maximum velocity error throughout the fluid is bounded by its maximum on the free surface; see [prop-gradient-maximum](@manual).

## Eulerian rates, material acceleration, and dynamic pressure

Along the nonlinear free-surface equations of [Zakharov1968](@cite), pp. 190–191, under constant atmospheric surface pressure in the zero Bernoulli gauge, the Eulerian time derivative ``\chi = \partial_t \phi`` is itself harmonic with flat-bed Neumann condition (or boundedness at depth) and surface value ``\chi(x, \eta) = -g \eta - |\nabla \phi|^2 / 2``. Once ``\phi`` and ``\chi`` are recovered, the fluid velocity vector is ``\nabla \phi``, the Lagrangian material acceleration vector is

```math
a = \partial_t (\nabla \phi) + (\nabla^2 \phi) \nabla \phi = \nabla \chi + (\nabla^2 \phi) \nabla \phi,
```

and the dynamic pressure relative to still-water hydrostatic pressure is ``p_{\mathrm{dyn}} = \rho_w (-\chi - |\nabla \phi|^2 / 2)``, where ``\rho_w`` is the fluid density. Subtracting ``\rho_w g z`` yields the gauge pressure relative to atmospheric pressure. See [sec-rates](@manual) for the gauge conventions.
