// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Subsurface wave kinematics and guaranteed error bounds",
  opening: [
    How accurately can we predict the speed of the water just below a steep crest? Two calculations can use the same surface measurements and give very different answers. The choice of the plane from which we reconstruct the flow matters most where a probe comes closest to the crest.

    #drawing("crest-plane-overview", caption:[The same steep wave is reconstructed from two horizontal planes. The left panel follows horizontal velocity under the crest on a scale that is linear up to 0.5~m/s and logarithmic above it. The right panel compares the velocity error at a probe 0.1~m below the crest as the expansion order increases.], width:100%, placement:none) <fig-crest-plane-overview>

    The wave of @Clamond2018b has steepness $k H_w/2=0.30$, where $H_w$ is the trough-to-crest height. We set the fundamental wavenumber to $k=1$~rad/m and gravity to $g=1$~m/s², measuring lengths in metres and speeds in metres per second.

    I warmly thank Dr. Odin Gramstad and Dr. Christopher Lawrence of DNV AS, Høvik, Norway, for our joint research on the reconstruction of water particle velocities and the accuracy of these predictions.
  ],
  verso: [
    #text(size:17pt, weight:"bold")[One missing wave, two decisions]

    Consider a flat surface in deep water. Two harmonic potentials differ there by a single cosine of amplitude one and wavenumber one. The speed error at depth $s$ is exactly $exp(-s)$. We can therefore test what a bound based on the surface alone tells us.

    #numbers-table("missing-mode-summary", compact:true)

    The table compares exact errors with upper bounds for velocity and its spatial gradient. At depth one the velocity bound $4/pi$ is less than $1.3$. At the surface the bound is three. The same tolerance therefore gives a definite answer at the probe and asks for refinement at the surface, even though the exact error is acceptable at both points. The calculation in @first-wave reproduces both decisions.

    #v(3mm)
    #text(size:15pt, weight:"bold")[What the surface guarantees]

    The residual is the difference between the prescribed potential and the trace of the trial potential. Here its maximum magnitude is one. The maximum principle in @foundations carries that bound into the water. To bound velocity we must also differentiate. A disc of radius $s$ fits below this flat surface at depth $s$, so the interior estimate in @bounds limits the velocity error by $4/(pi s)$. At the surface the disc shrinks to a point. The estimate there uses derivatives of the residual in a thin layer of water.

    For the steep wave on the cover, `reference = :crest` keeps the probe below the recovery plane. The short waves then decay on the way to the probe. The residual tests the quality of the recovered coefficients. Both checks concern the supplied surface data. Any error already in those data needs separate study.
  ],
  guide: [
    Start with the two probes in @first-wave. The boundary data in @foundations lead to the three convergence tests in @transfer and the evaluation methods in @fast.

    We correct the high-order transfer recurrences of @Bateman2003 and @West1987, prove the sharp harmonic Hessian constants $8/pi$ and $20/(3 sqrt(3))$, optimise the bed-limited collar and enclose doubly periodic crests by subdivision.

    For a guaranteed error use @bounds on a line, @two-dimensional on a rectangle or @contour for a conformal wave. The additional data for acceleration and pressure are in @acceleration.

    Compare the measured errors in @verification and repeat the five experiments in @experiments. The units are in @symbols and the calls and sources in @names.
  ],
)

#include "first-wave.typ"
#include "foundations.typ"
#include "transfer.typ"
#include "fast.typ"
#include "bounds.typ"
#include "two-dimensional.typ"
#include "contour.typ"
#include "acceleration.typ"
#include "verification.typ"
#include "tutorials.typ"
#include "notation.typ"

= Calls and sources <names>
#reference()
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
