<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# InternalWaveKinematics.jl

Reconstruct subsurface fluid velocities, material accelerations, and Bernoulli dynamic pressures beneath periodic nonlinear water waves, and compute rigorous pointwise error bounds from the surface data alone.

The fast engine builds crest-referenced modal and vertical Taylor reconstructions in one or two horizontal dimensions and generic floating-point precision (`Float32`, `Float64`, `Double64`, `BigFloat`), following the corrected graph-transfer recurrence of Bateman, Swan, and Taylor (2003) and the High-Order Spectral vertical traces of Dommermuth and Yue (1987) and West and coauthors (1987). The rigorous engine encloses the continuous surface potential residual in arbitrary-precision ball arithmetic (`Arblib`, Johansson 2017) and converts it into guaranteed pointwise upper bounds on velocity and velocity gradient (Hessian) via the harmonic maximum principle of Axler, Bourdon, and Ramey (2001) with even flat-bed reflection, sharp interior ball estimates (Kresin and Maz'ya 2010), surface collar barriers, conformal strip and interior contour bounds, and exact three-way decisions (`:pass`, `:fail`, `:refine`). Pairing a certified potential with an independent certified Eulerian potential-rate trace in the same Bernoulli gauge (including any surface-speed allowance) further encloses Lagrangian acceleration and dynamic pressure.

## Install

Use Julia 1.10 or later. From a source checkout start Julia with `julia --project=.` and run `import Pkg; Pkg.instantiate()` for core fast reconstruction and rigorous certification; running the tutorials that use `SteadyWaterWaves` and `HighOrderSpectral` additionally requires instantiating `docs/tutorial-env/Project.toml` (with `WaterWaveRegistry` or local sibling checkouts) and running `make tutorials`. For installation by name, add any missing registries and create a shared environment.

```julia
import Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("iwk"; shared=true)
Pkg.add(["InternalWaveKinematics", "WaterWaveBase", "HighOrderSpectral",
         "SteadyWaterWaves", "DoubleFloats", "Arblib"])
```

Start the installed environment with `julia --project=@iwk`. Core fast reconstruction and rigorous 1D and 2D bounds require only `InternalWaveKinematics`. Loading `HighOrderSpectral` activates the automatic `HighOrderSpectral` snapshot extension (`kinematics(problem, state)` and `certify_hos(problem, state)`).

## First calculation: crest reconstruction and guaranteed bound

Under a flat deep-water surface with zero prescribed potential, giving the trial a spurious unit cosine mode produces an exact maximum speed error of `exp(−1) ≈ 0.3679` at depth one. The interior ball bound `4 / π ≈ 1.2732` bounds that error from above and passes a tolerance of `1.3`, while at the surface the collar gives `3` and asks for refinement.

```julia
using InternalWaveKinematics

flat = prepare(eulerian(Harmonics([0]), Harmonics([0]), Inf), 256)
cert = certify_1d(flat, Harmonics([0, 1]); σ = 1)
at_one = bounds_at_depth(cert, 1)
println((; R = upper_bound(cert.R),
           surface = upper_bound(cert.graph),
           depth_one = upper_bound(at_one.best),
           at_depth_one = decision(at_one.best, 13 // 10),
           at_surface = decision(cert.graph, 13 // 10)))
```

For fast subsurface reconstruction of any periodic surface snapshot `(eta, psi)` in one or two horizontal dimensions, construct a `KinematicField` with the default `reference = :crest` recovery plane and query scattered points, horizontal planes, terrain-following levels, vertical sections, or `WaterWaveBase` verbs (`subsurface_velocity`, `subsurface_kinematics`).

```julia
using InternalWaveKinematics

n = 65
x = collect(0:n-1) .* (2pi / n)
eta = 0.04 .* cos.(x)
psi = 0.08 .* sin.(x)
field = kinematics((2pi,), eta, psi; depth = 2.0, order = 5, unsteady = true)
pt = kinematic_point(field, (0.0,), -0.2)
acc = kinematic_acceleration(field, (0.0,), -0.2)
println((; u = pt.u, w = pt.w, p_dyn_over_rho = pt.dynamic_pressure, a = acc.total))
```

## Tutorials and mathematical manual

Read or run the five progressive, assertion-checked tutorials (with scripts in `docs/examples/`; for a five-minute decision using only root dependencies, start with tutorial 2):

1. [Choosing the recovery plane beneath a steep crest](https://waterwavelab.org/docs/InternalWaveKinematics/tutorial-crest-plane.html) (`reference = :crest` versus still-water `reference = 0`, corrected Bateman–Swan–Taylor `H2` transfer, and material acceleration; requires `SteadyWaterWaves` and `WaterWaveBase`).
2. [Enclosing a missing mode and shallow-water collars](https://waterwavelab.org/docs/InternalWaveKinematics/tutorial-missing-mode.html) (1D certification, sharp `4 R / (π ρ)` interior estimate, bed-limited collar bisection, and three-way decisions; root dependencies only).
3. [Exposing an adverse fit on steep Stokes waves](https://waterwavelab.org/docs/InternalWaveKinematics/tutorial-stokes-fit.html) (nodal residual below `10⁻¹⁵` hiding large inter-node crest errors, refined modal fitting, and interior conformal contour gain; requires `SteadyWaterWaves`).
4. [Certifying High-Order Spectral snapshots, acceleration, and pressure](https://waterwavelab.org/docs/InternalWaveKinematics/tutorial-hos-certification.html) (live coupling with `HighOrderSpectral.jl`, `certify_hos`, and certified interior Hessian, Lagrangian acceleration, and dynamic-pressure bounds; requires `HighOrderSpectral`).
5. [Two-dimensional directional waves and crest enclosures](https://waterwavelab.org/docs/InternalWaveKinematics/tutorial-directional-2d.html) (short-crested 2D waves, `crest_enclosure`, alias-free Horner certification, `3 R / (2 ρ)` interior velocity bounds, and `20 R / (3√3 ρ²)` 3D Hessian bounds; root dependencies only).

The [rendered model catalogue](https://waterwavelab.org/docs/InternalWaveKinematics/models.html) and [bibliography](docs/refs.bib) record the verified primary sources for every equation, theorem, and correction. The [mathematical manual (PDF)](https://waterwavelab.org/docs/InternalWaveKinematics/manual.pdf) and its [Typst source](docs/manual/manual.typ) provide every proof in full, synchronized with the [online documentation](https://waterwavelab.org/docs/InternalWaveKinematics/). Read the [rendered reference](https://waterwavelab.org/docs/InternalWaveKinematics/reference.html) for all signatures and the [verification summary](https://waterwavelab.org/docs/InternalWaveKinematics/verification.html) (alongside [VALIDATION.md](VALIDATION.md)) for the test and cross-check record.

## Citation, contributors, and licence

Cite Dr. Denys Dutykh, InternalWaveKinematics.jl, version 0.1.0, WaterWaveLab, using [CITATION.cff](CITATION.cff). This library builds on joint research with Dr. Odin Gramstad and Dr. Christopher Lawrence (DNV AS, Høvik, Norway); see [CONTRIBUTORS.md](CONTRIBUTORS.md). Distributed under the [GNU Affero General Public License, version 3 only](LICENSE), with optional commercial licensing described in [COMMERCIAL.md](COMMERCIAL.md) and voluntary support in [SUPPORT.md](SUPPORT.md).
