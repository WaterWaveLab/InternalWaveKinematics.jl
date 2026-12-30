// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= What can the probe tell us? <first-wave>

A velocity prediction and a bound on its error answer different questions. Begin with an example for which we know both. Use a period of $2pi$, put the surface at $z=0$ and measure depth $s$ downwards.

== A wrong potential that we can check

Prescribe a zero surface potential and deliberately try $tilde(phi)=exp(z)cos x$. This deep-water mode of @Dommermuth1987 is harmonic and decays at depth. The true potential $phi$ vanishes by @lem-reflection. Write $e=phi-tilde(phi)$ for the error and $r(x)=e(x,0)$ for its surface residual. At $z=-s$ we obtain
$ r=-cos x, quad nabla e=exp(-s)(sin x,-cos x), quad abs(nabla e)=exp(-s). $
The two squared trigonometric factors add to one. The error is independent of horizontal position. The Hessian has diagonal entries $plus.minus exp(-s)cos x$ and off-diagonal entries $exp(-s)sin x$. Squaring the matrix gives $exp(-2s)I$, so its operator norm is also $exp(-s)$ in these units.

Now ignore that special solution and use only the surface discrepancy. The period is already scaled to the convention of `certify_1d`. The first `Harmonics` entry is the mean and the next is the first cosine amplitude. The argument `σ` gives a positive half-width for estimating the unsampled Fourier tail.

#block(breakable:false)[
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
]

The residual bound is #number("missing_mode_R"). The velocity bound on the surface is #number("missing_mode_collar") and the one at depth one is #number("missing_mode_depth1"). The latter comes from the sharp ball estimate of @Kresin2010. The Hessian bound at the same probe is #number("missing_mode_hessian1") by @thm-hessian. The printed decimals describe the scale of the bounds. Use the enclosed values for decisions.

The outcome `:pass` means that every compatible error at the probe meets the tolerance. The outcome `:refine` at the surface leaves the question open. To prove `:fail` we need a lower bound on this same error. For example the exact surface speed error is one, so `decision(1, cert.graph, 9//10)` returns `:fail`. The first argument here comes from the exact solution.

== Move the probe into a crest

A useful second test is the steady wave on the cover. The method of @Clamond2018b gives an independent velocity at the probe, which is still above mean water level. Sample the surface elevation and its potential at 65 equally spaced abscissas. Keep both arrays fixed and vary just the recovery height.

#block(breakable:false)[
```julia
using InternalWaveKinematics
import SteadyWaterWaves as SW
wave = SW.ssgw(Inf, 0.30; nodes=512)
data = SW.sample_uniform(wave, (0:64) .* (2pi / 65))
z = wave.crest - 0.1
ref = SW.bulk_fields(wave, 0.0, z).velocity
function probe_error(plane)
    f = kinematics((2pi,), data.eta, data.psi;
                   depth=Inf, order=7, reference=plane)
    p = kinematic_point(f, (0.0,), z)
    hypot(p.u - ref[1], p.w - ref[2])
end
@assert z > 0 && probe_error(:crest) < 1e-5
@assert probe_error(0) > 1e6
```
]

On Julia 1.13.6 the measured errors are approximately #number("crest_err_ref_crest") from the crest plane and #number("crest_err_ref_zero") from still water. For a deep-water harmonic of wavenumber $k$ the lift from $z_*$ to $z$ multiplies its amplitude by $exp(k(z-z_*))$. Upward evaluation amplifies errors at short wavelengths. Downward evaluation attenuates them. Choosing `reference = :crest` removes that amplification at wet points below the reference plane. An inaccurate recovery of the coefficients themselves remains possible. The continuous residual tests that separate question.

== Choose a calculation

Use the first two formulas below to evaluate a field. Choose a residual bound when a tolerance matters, or a conformal estimate if a strip map is available. For pressure and material acceleration a second trace supplies the Eulerian rate. The detailed hypotheses and examples follow in the corresponding chapters.

#models()
