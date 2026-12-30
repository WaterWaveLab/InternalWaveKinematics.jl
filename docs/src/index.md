<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# InternalWaveKinematics.jl

Recover water velocity, material acceleration and dynamic pressure beneath periodic waves and bound the error at a submerged probe.

The free surface and its velocity potential determine the instantaneous flow under the assumptions in [the formulation](formulation.md). A probe inside a crest can sit above still water. The choice of recovery plane then matters, as the following steady wave of [Clamond2018b](@cite) illustrates.

[The same steep wave is reconstructed from two horizontal planes. The left panel follows horizontal velocity under the crest on a scale that is linear up to 0.5 and logarithmic above it. The right panel compares the velocity error at a probe one tenth of a length unit below it as the expansion order increases.](@drawing:crest-plane-overview)

## Install the library

Use Julia 1.10 or later. From a source checkout start Julia with `julia --project=.` and run `import Pkg; Pkg.instantiate()` for core reconstruction and certification, or stack `docs/tutorial-env` via `make tutorials` (after instantiating `docs/tutorial-env/Project.toml` with the WaterWaveLab registry or local sibling packages) to run the tutorials using `SteadyWaterWaves` and `HighOrderSpectral`. To install by name, add any missing registries and create a shared environment.

```text
import Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("iwk"; shared=true)
Pkg.add(["InternalWaveKinematics", "WaterWaveBase", "HighOrderSpectral",
         "SteadyWaterWaves", "DoubleFloats", "Arblib"])
```

Start Julia with `julia --project=@iwk`. Only `InternalWaveKinematics` is needed for the first example.

## Decide whether a missing wave matters

Prescribe zero potential on a flat deep-water surface. Give the trial a unit cosine it should not contain. In units with period `2π` the exact speed error is `exp(−s)` at vertical depth `s`. The harmonic extension follows [Dommermuth1987](@cite). The interior gradient estimate of [Kresin2010](@cite) uses only a bound on the surface mismatch. See [first-wave](@manual) for both calculations.

```jldoctest
using InternalWaveKinematics

flat = prepare(eulerian(Harmonics([0]), Harmonics([0]), Inf), 256)
cert = certify_1d(flat, Harmonics([0, 1]); σ = 1)
at_one = bounds_at_depth(cert, 1)
println((; R = upper_bound(cert.R),
           surface = upper_bound(cert.graph),
           depth_one = upper_bound(at_one.best),
           at_depth_one = decision(at_one.best, 13 // 10),
           at_surface = decision(cert.graph, 13 // 10)))

# output
(R = 1.0000000000000004, surface = 3.000000000000001, depth_one = 1.273239544735163, at_depth_one = :pass, at_surface = :refine)
```

[missing-mode-summary](@table)

The surface discrepancy is bounded by [missing_mode_R](@number). The surface speed bound is [missing_mode_collar](@number). At depth one the speed and Hessian bounds are [missing_mode_depth1](@number) and [missing_mode_hessian1](@number). A speed tolerance of `1.3` is met at the probe. The larger surface bound asks for refinement. Only a lower bound on the same speed error can prove failure.

## Choose a reconstruction

For the steady wave on the cover (units of inverse wavenumber and unit gravity, matching the first tutorial), the order-seven velocity error a tenth of a unit below the crest is about [crest_err_ref_crest](@number) with `reference = :crest` and about [crest_err_ref_zero](@number) (Julia 1.13.6; about `4.515 × 10⁸` on Julia 1.10.14) with `reference = 0`. Downward evaluation attenuates short waves. Check the continuous surface mismatch to bound any error in the recovered coefficients.

[models](@models)

## Repeat the experiments

For a five-minute decision using only the core dependencies, begin by [following a missing mode into shallow water](tutorial-missing-mode.md). Then try [moving the recovery plane](tutorial-crest-plane.md) and [the steep Stokes wave](tutorial-stokes-fit.md) to see how a fit can fail between its nodes. Continue with [a moving spectral wave](tutorial-hos-certification.md) and [a directional sea](tutorial-directional-2d.md).

Compare the [verification results](verification.md), consult the [reference](reference.md) for the calls and use [symbols](@manual) for units. The guarantees apply to the supplied snapshot over a flat bed or in deep water. They do not bound errors accumulated while evolving that snapshot.
