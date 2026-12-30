# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    InternalWaveKinematics

Fast high-precision subsurface wave kinematics and rigorous interval-arithmetic
error bounds beneath one- and two-dimensional periodic water waves over a flat
bed or deep water.

Horizontal coordinates are periodic on `[0, Lx)` (1D) or `[0, Lx) x [0, Ly)`
(2D), with vertical coordinate `z` pointing upwards from still water `z = 0` to
the free surface `z = η(x)` above a flat bed at `z = -d` (`d > 0` or `d = Inf`).

The library combines two complementary layers under one mathematical grammar.
The fast layer builds generic-precision (`Float32`, `Float64`, `Double64`, and
`BigFloat`) crest-referenced modal and vertical Taylor reconstructions of
velocity potential, velocity, Eulerian and Lagrangian acceleration, and
Bernoulli dynamic pressure, following the corrected graph-transfer recurrence
of [Bateman, Swan and Taylor (2003)](@cite:Bateman2003) and the High-Order
Spectral traces of [Dommermuth and Yue (1987)](@cite:Dommermuth1987) and
[West et al. (1987)](@cite:West1987), with `WaterWaveBase` integration
(`subsurface_velocity`, `subsurface_kinematics`) and an automatic package
extension for `HighOrderSpectral.jl`. The rigorous layer works in
arbitrary-precision ball arithmetic (`Arblib`, [Johansson (2017)](@cite:Johansson2017))
to enclose the continuous surface potential residual and convert it into
guaranteed pointwise bounds on subsurface velocity and its gradient (the
potential Hessian). Certified acceleration and dynamic pressure bounds also
require an independently enclosed Eulerian potential-rate trace in the same
gauge. At a flat bed the zero normal derivative permits even reflection,
an adaptation of the odd reflection for zero Dirichlet data in Theorem 4.12
of [Axler et al. (2001)](@cite:Axler2001). The estimates use sharp interior
gradient bounds [Kresin and Maz’ya (2010)](@cite:Kresin2010), surface collar
barriers, conformal strips and interior contours. Comparing the bounds with
a tolerance gives one of three decisions (`:pass`, `:fail`, `:refine`).

```jldoctest
julia> using InternalWaveKinematics

julia> flat = prepare(eulerian(Harmonics([0]), Harmonics([0]), Inf), 256);

julia> cert = certify_1d(flat, Harmonics([0, 1]); σ = 1);

julia> decision(bounds_at_depth(cert, 1).best, 13 // 10)
:pass
```
"""
module InternalWaveKinematics

import Arblib
using Arblib: Arb, Acb, ArbPoly, AcbPoly, AcbVector,
    lbound, ubound, abs_lbound, abs_ubound, midpoint
import FFTW
using LinearAlgebra: mul!, qr, qr!, opnorm, UpperTriangular, I, norm
using PrecompileTools: @setup_workload, @compile_workload
import WaterWaveBase as B
import WaterWaveBase: subsurface_velocity, subsurface_kinematics

# Fast and high-precision subsurface kinematics
export KinematicsProblem, KinematicField, KinematicSample, KinematicIndicator
export kinematics, kinematic_point, kinematic_acceleration
export kinematic_grid, kinematic_grid!, kinematic_surface, kinematic_section
export h2_transfer, transfer_radius, disc_criterion, modal_fit
export subsurface_velocity, subsurface_kinematics

# Rigorous ball-arithmetic certification (1D, 2D, collar, contour, acceleration/pressure)
export Harmonics, Surface, eulerian, conformal_surface, prepare
export certify_1d, bounds_at_depth, strip_bound, contour_bound
export hessian_bound_1d, certify_kinematics_1d
export ModeKey, Geometry, geometry, certify_2d, atdepth, crest_enclosure, gradient, arbspectrum
export hessian_bound_2d, certify_kinematics_2d
export collar_bound, decision, upper_bound, lower_bound, certify_field, certify_hos

include("fast/transforms.jl")
include("fast/traces.jl")
include("fast/field.jl")
include("fast/transfer.jl")
include("fast/sampling.jl")
include("fast/interface.jl")

include("certified/collar.jl")
include("certified/one_dimensional.jl")
include("certified/contour.jl")
include("certified/two_dimensional.jl")
include("certified/decision.jl")
include("certified/bridge.jl")
include("certified/show.jl")

include("fast/precompile.jl")

end
