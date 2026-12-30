<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose the kinematics formulation

Select the reconstruction and error-bounding formulation that matches the geometry, depth, and level of rigour required beneath the free surface.

All formulations solve the periodic flat-bed or deep-water Laplace boundary-value problem in one or two horizontal dimensions for an inviscid, incompressible, irrotational fluid. Fast reconstruction recovers interior potentials, velocities, Eulerian and Lagrangian accelerations, and dynamic pressures from surface data in floating-point or extended precision. Guaranteed bounds enclose the continuous surface residual in arbitrary-precision ball arithmetic (`Arblib`, [Johansson2017](@cite)) and convert it into pointwise velocity and velocity-gradient error bounds without needing a reference solution; pairing a certified potential with an independent certified Eulerian potential-rate trace in the same Bernoulli gauge (including any allowance for a reconstructed surface speed, [sec-rate-residual](@manual)) further encloses material acceleration and dynamic pressure. See [foundations](@manual) and [bounds](@manual) for the derivations.

[iwk-crest-modal](@model)

[iwk-vertical-taylor](@model)

[iwk-residual-bounds](@model)

[iwk-conformal-contour](@model)

[iwk-hessian-kinematics](@model)

## Decide between fast indicators and guaranteed enclosures

Start with crest-referenced modal or Taylor reconstruction (`reference = :crest`) when evaluating dense grids or time series from `HighOrderSpectral.jl` or another surface solver. Switch to `certify_1d`, `certify_2d`, `certify_field`, or `certify_hos` whenever a crest velocity must satisfy a guaranteed engineering tolerance, and pair a certified potential with a certified Eulerian potential rate via `certify_kinematics_1d` or `certify_kinematics_2d` whenever acceleration or dynamic pressure requires a rigorous enclosure. For a direct comparison on steep waves, run [the crest-plane experiment](tutorial-crest-plane.md) and [the steep-Stokes adverse-fit experiment](tutorial-stokes-fit.md).
