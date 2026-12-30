// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= How accurately can we recover the flow? <verification>

A small difference at a surface node, a small error at one submerged probe and an upper bound over the entire water column answer three different questions. The following comparisons keep the data fixed while changing the reconstruction or the way its error is measured.

== Hold the wave fixed <sec-verify-crest>

Take the deep-water Stokes wave of @first-wave with steepness $k H_w/2=0.30$. Use the conformal solution of @Clamond2018b as an independent reference and compare the velocity vectors at the same point, $0.1$ below the crest. Each row uses the same 65 surface samples. Order $M$ retains graph powers through $M-1$. The table reports approximate velocity errors on Julia 1.13.6 in units of $sqrt(g/k)$.

#numbers-table("crest-plane-orders", compact:true)

Read down the column for the crest plane. Raising the order reduces the error. The other column shows the cost of evaluating upwards from still water. The exponential weight of an error at wavenumber $k$ is $exp(k z)$ in that calculation. High frequencies can dominate even if they are nearly invisible in the data. The last still-water error varied from about $4.27 times 10^8$ to $4.52 times 10^8$ across the two Julia versions tested, while the crest error agreed to the digits shown. The instability of this finite reconstruction does not by itself establish divergence of the exact series. The proof for an infinite series uses @prop-ceiling.

== Change one sign or move one pole <sec-verify-transfer>

Take the source at zero and transfer $cos(2x)$ to a constant height $b$ over unit depth. By @prop-h2 the quadratic correction is $2 b^2$. Equation (23) of @Bateman2003, p. 82, subtracts an extra $4b^2 tanh^2(2)$, changing its sign. Agreement at zero and at first order would miss the error.

#drawing("h2-transfer-comparison", caption:[A single cosine tests the sign of the quadratic term and the convergence of the full series. The left panel compares the two expansions with exact transfer. The right panel shows absolute errors at target height 0.1 for two source heights at unit depth and one in deep water.], width:100%, placement:none) <fig-h2-transfer-comparison>

For this mode at unit depth, @prop-radius predicts convergence from $a=0.6$ and divergence from $a=1.5$ to $b=0.1$. The deep-water multiplier is entire. The plot compares its partial sums from $a=1.5$ with $exp(-2.8)$ at 70 decimal digits.

The vertical disc test in @sec-packet complements the horizontal example of @Wilkening2015. Its critical upward step is approximately #number("pole_d_crit"). At the exact critical step the nearest pole lies on the Taylor circle and its terms already fail to tend to zero.

== Look between the observations <sec-verify-stokes>

Fit a sine series to a deep-water Stokes wave using the map of @Clamond2018b. The fitting nodes are equally spaced in physical position. The nodal column gives the `Float64` fitting residual. The bound $R$ uses a separate cover of 4096 nodes over the full period. The collar also uses two derivatives.

#block(breakable:false)[
The ball and contour bounds apply at vertical depth $s=7/8$ after the clearance test of @lem-clearance. The length, velocity and potential units are $1/k$, $sqrt(g/k)$ and $sqrt(g/k)/k$. The nodal discrepancy and $R$ refer to potential. The last three columns bound velocity error.

#numbers-table("stokes-certification", compact:true)
]

For the adverse fit the largest fitting discrepancy is approximately #number("stokes_adverse_nodal"), yet the continuous upper bound is approximately #number("stokes_adverse_R"). A large upper bound alone would leave the matter undecided. The experiment in @exp-stokes evaluates a separate point between samples and establishes a large discrepancy there. Oversampling the same trial space reduces the continuous upper bound to about #number("stokes_refined_R"). The factor comparing the ball bound with the contour bound is about #number("contour_ratio_drop"). Neither number measures the error of the steady surface data.

== Test the constants where equality is possible <sec-verify-sharp>

#block(breakable:false)[
The cosine in @first-wave need not saturate a ball estimate. Instead take the sign of the second directional derivative of the Poisson kernel of @Axler2001 on the boundary of a unit ball. The contributions add in absolute value. The construction in @thm-hessian gives $8/pi$ in the plane and $20/(3 sqrt(3))$ in space, about #number("hessian_const_1d") and #number("hessian_const_2d") respectively.

#numbers-table("hessian-sharpness", compact:true)
]

These are centre estimates with unit potential bound and unit radius. A bound $R$ and a radius $rho$ multiply each constant by $R/rho^2$. At 192 bits the computed extremal field and the returned bound each differ from the formula by less than $2^(-140)$. The equality cases in @thm-hessian establish sharpness.

== Distinguish resolution from precision <sec-verify-precision>

The automated tests pass on Julia 1.10.14 and Julia 1.13.6. They compare individual harmonic modes, flat-bed flux, the two representations of the same trial, moving-wave kinematics and the enclosures at submerged points. The following check isolates arithmetic precision from spatial resolution.

An upper bound of one third is below a tolerance of $1/3+2^(-100)$. At a precision of 64 bits the enclosures overlap. The arithmetic of @Johansson2017 preserves that uncertainty. Form both inputs again at 192 bits and the comparison succeeds.

```julia
using InternalWaveKinematics
using Arblib: Arb
function compare_bits(bits)
    setprecision(Arb, bits) do
        decision(Arb(1//3), 1//3 + 1//(big(2)^100))
    end
end
@assert compare_bits(64) == :refine
@assert compare_bits(192) == :pass
```

Increasing the precision of a previously rounded datum cannot reconstruct lost information. More precision cannot cure an aliased product either. In a directional calculation use @eq-no-alias before refining the crest search. For the example in @exp-directional the verification run uses seven subdivision levels. The tutorial uses five. After seven levels the approximate endpoints in metres are #number("dir2d_crest_lo") and #number("dir2d_crest_hi"). The horizontal box must enclose the crest location as well.
