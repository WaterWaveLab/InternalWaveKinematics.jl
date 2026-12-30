<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names and conventions

Look up arguments, units, coordinate conventions, and error guarantees for every public type and function in InternalWaveKinematics.jl.

Use the symbols in [symbols](@manual) and the full index in [names](@manual). Fast crest-referenced reconstruction follows the corrected graph-transfer recurrence of [Bateman2003](@cite) and the High-Order Spectral vertical traces of [Dommermuth1987](@cite) and [West1987](@cite). Guaranteed pointwise error bounds combine the harmonic maximum principle of [Axler2001](@cite) (with even Neumann flat-bed reflection proved in [lem-reflection](@manual)), sharp ball gradient bounds [Kresin2010](@cite), surface collar barriers, interior conformal contours, and midpoint-radius ball arithmetic [Johansson2017](@cite).

[waves](@notation)

[bounds](@notation)

## Package overview

```@docs
InternalWaveKinematics.InternalWaveKinematics
```

## Fast kinematics and WaterWaveBase interface

```@docs
KinematicsProblem
KinematicField
KinematicSample
KinematicIndicator
kinematics
kinematic_point
kinematic_acceleration
kinematic_grid
kinematic_grid!
kinematic_surface
kinematic_section
subsurface_velocity
subsurface_kinematics
```

## Graph transfer, convergence criteria, and modal fitting

```@docs
h2_transfer
transfer_radius
disc_criterion
modal_fit
```

## One-dimensional certified bounds

```@docs
Harmonics
Surface
eulerian
conformal_surface
InternalWaveKinematics.prepare
certify_1d
bounds_at_depth
strip_bound
contour_bound
hessian_bound_1d
certify_kinematics_1d
```

## Two-dimensional certified bounds

```@docs
ModeKey
Geometry
geometry
certify_2d
atdepth
crest_enclosure
gradient
arbspectrum
hessian_bound_2d
certify_kinematics_2d
```

## Collar barrier, outward rounding, decisions, and bridges

```@docs
collar_bound
decision
upper_bound
lower_bound
certify_field
certify_hos
```
