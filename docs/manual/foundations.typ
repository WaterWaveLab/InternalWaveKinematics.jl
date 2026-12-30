// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= What the surface tells us <foundations>

A missed short wave can dominate the velocity at the surface and be almost invisible one metre below it. To see why, take a flat surface in deep water and miss just the potential $R cos(k x)$, with $k>0$. Its harmonic extension, in the basis of #cite(<Dommermuth1987>, form:"prose"), is
$ e=R exp(k z) cos(k x), quad
  (e_x,e_z)=k R exp(k z)(-sin(k x),cos(k x)). $
The two second derivatives cancel in Laplace's equation. Squaring and adding the velocity components gives $|nabla e|=k R exp(-k s)$ at depth $s=-z$. The same surface error can therefore mean very different things at a probe.

#figure(
  box(width:146mm,height:57mm)[
    #let wine = rgb("8E2A3F")
    #let teal = rgb("007F86")
    #let grid-ink = rgb("C7CDD4")
    #set text(size:10pt)
    #place(top+left,dx:4mm,dy:0mm)[Speed error $abs(nabla e) ell/R$]
    #for (level, value) in ((4,[$16$]),(2,[$4$]),(0,[$1$]),(-2,[$1/4$]),(-4,[$1/16$])) {
      let y = 25mm - level*4.6mm
      place(top+left,dx:0mm,dy:y - 1.6mm,box(width:13mm,align(right,value)))
      place(top+left,line(start:(15mm,y),end:(100mm,y),stroke:0.35pt+grid-ink))
    }
    #for j in range(5) {
      let x = 15mm + j*21.25mm
      place(top+left,line(start:(x,6.6mm),end:(x,43.4mm),stroke:0.35pt+grid-ink))
      place(top+left,dx:x - 4mm,dy:45mm,box(width:8mm,align(center,([$0$],[$1/8$],[$1/4$],[$3/8$],[$1/2$]).at(j))))
    }
    #place(top+left,dx:32mm,dy:51mm)[Depth $s/(ell ln 2)$]
    #let profiles = (
      (1,0,(paint:navy,thickness:1.1pt)),
      (4,2,(paint:wine,thickness:1.1pt,dash:"dashed")),
      (16,4,(paint:teal,thickness:1.2pt,dash:"dash-dotted")))
    #for (j,info) in profiles.enumerate() {
      let (k,a,pen) = info
      let y = 13mm + j*10mm
      place(top+left,line(start:(15mm,25mm - a*4.6mm),end:(100mm,25mm - (a - k/2)*4.6mm),stroke:pen))
      place(top+left,line(start:(107mm,y),end:(119mm,y),stroke:pen))
      place(top+left,dx:121mm,dy:y - 1.5mm,[$k ell = #k$])
    }
  ],
  caption:[Three exact deep-water modes with equal potential amplitudes. On this logarithmic scale the slope measures the decay rate. The shortest wave initially contributes the largest speed error and falls below both longer waves before the right edge.],
) <fig-decay>

Here $ell$ is a reference length. For example the two extreme curves cross when $16 exp(-16s/ell)=exp(-s/ell)$, or $s/(ell ln 2)=4/15$. The table follows all three waves deeper into the water.

#figure(placement:none,
  table(columns:4, align:center, inset:5pt, stroke:none,
    table.hline(stroke:0.7pt+navy),
    table.header([Wavenumber $k$], [Surface], [Depth $ell ln 2$], [Depth $2 ell ln 2$]),
    table.hline(stroke:0.35pt+navy),
    [$1/ell$], [$1$], [$2^(-1)$], [$2^(-2)$],
    [$4/ell$], [$4$], [$2^(-2)$], [$2^(-6)$],
    [$16/ell$], [$16$], [$2^(-12)$], [$2^(-28)$],
    table.hline(stroke:0.7pt+navy)),
  caption:[Velocity error in units of $R/ell$ for one omitted mode. Each additional depth $ell ln 2$ divides the error by $2^(k ell)$. The largest surface speed error becomes the smallest at depth.],
) <fig-one-mode-depth>

The estimates below answer the same question when we know the surface mismatch but cannot separate it into waves of known physical depth dependence. The graph transfer, the convergence tests and the residual estimates grew from joint work by Denys Dutykh, Odin Gramstad and Christopher Lawrence.

== Fix the geometry and the data <sec-bvp>

Write $x$ for one horizontal coordinate or a pair of them. Each coordinate is periodic with period $L_j$. Height $z$ increases upwards from still water. The water occupies $-d<z<eta(x)$ with $H=d+eta$ and $H_"min"=min_x H>0$. The wave height $H_w=max eta-min eta$ measures the range of elevations. Use $n=2$ or $3$ for the dimension including height. A subscript $x$ on a gradient or Laplacian restricts it to horizontal variables.

Take the surface variables of #cite(<Zakharov1968>, form:"prose"), pp. 190–191, and the finite-depth boundary conditions in #cite(<Craig1993>, form:"prose"), p. 74. Incompressibility of the potential flow $bold(u)=nabla phi$ gives $nabla dot bold(u)=Delta phi=0$. A fixed impermeable bed sets its vertical velocity to zero. At one instant prescribe both $eta$ and the potential trace $psi$. The problem is
$ Delta phi=0, quad phi(x,eta(x))=psi(x), quad
   partial_z phi(x,-d)=0. $ <eq-bvp>
In deep water replace the bed by boundedness of the periodic potential at depth. A uniform current with a nonperiodic potential must be separated first. Assume classical solutions, smooth graphs and traces, and continuous derivatives up to each boundary wherever evaluated. All estimates compare fields over the same graph.

An elevation snapshot alone leaves the instantaneous potential unknown. The empirical stretching of #cite(<Wheeler1970>, form:"prose"), p. 360, and the crest reconstructions compared in #cite(<Stansberg2008>, form:"prose") use other information or assumptions. The directional reconstruction of #cite(<Iversen2026>, form:"prose"), p. 3, separates free and bound wavenumbers. Here even a measured spectrum such as that of #cite(<Hasselmann1973>, form:"prose") requires phases and a potential before it specifies a test. For a steady wave the height parameter used by #cite(<Fenton1985>, form:"prose") measures the crest-to-trough range. It plays a different role from the local thickness $H$.

A surface calculation can supply the trace. Examples include the surface equations of #cite(<Clamond2001>, form:"prose"), p. 339, and #cite(<Fructus2005>, form:"prose"), p. 668. The trial $tilde(phi)$ may come from any calculation. It must be harmonic and satisfy the same lower condition. Define
$ e=phi-tilde(phi), quad r(x)=psi(x)-tilde(phi)(x,eta(x)),
   quad R gt.eq.slant max_x |r(x)| . $ <eq-residual>
Only the trace is in error. This distinction matters for approximate vertical profiles such as those in the variational model of #cite(<Lawrence2021>, form:"prose"), p. 3. An interior Laplace defect would require another term.

== Why the bed does not amplify the error <sec-reflection>

The maximum principle in #cite(<Axler2001>, form:"prose"), chapter 1, results 1.8–1.9, p. 7, applies at an interior extremum. We can make the bed interior by reflection. The hyperplane theorem in the same book, chapter 4, theorem 4.12, p. 68, reflects a function vanishing on the plane oddly. Here the normal derivative vanishes, so we need the even extension.

#lemma[The potential error lies between the minimum and maximum of $r$ throughout the water. At finite depth the same holds between the surface and its mirror image in the bed.] <lem-reflection>
#proof[
*Step 1. Join the two copies.* Put $E=e$ above the bed and
$ E(x,z)=e(x,-2d-z) quad (-2d-eta(x) < z < -d). $
The first vertical derivative changes sign and both traces are zero. Each mixed derivative changes sign too, but differentiating $e_z (x,-d)=0$ along the plane gives $e_(x_j z) (x,-d)=0$. The two vertical derivatives in $E_(z z)$ cancel the signs. Horizontal derivatives agree from both sides. Thus the extension is twice continuously differentiable and harmonic through the bed. Both outer boundaries carry $r$.

*Step 2. Take extrema.* One closed period cell is compact. Opposite vertical sides are identified, so a maximum off the two graphs is an interior maximum of the periodic extension. The mean value property forces equality throughout every small ball about such a maximum. Indeed the nonnegative difference from the maximum has zero average there. The set of maximisers is then open and closed in the connected interior. A constant has the stated bounds too. Apply this argument to $-E$ for the minimum.

*Step 3. Remove an artificial floor.* In deep water set $M=max r$, $h=max eta$ and $|e| lt.eq.slant C$ throughout the water. Such a finite $C$ follows from boundedness at depth and compactness of the remaining cell. For any $epsilon>0$ the harmonic function
$ e-M-epsilon(h-z) $
is nonpositive at the top and at $z=-T$ once $epsilon(h+T) gt.eq.slant C+|M|$. Apply the preceding maximum argument between these two graphs. At any fixed point take $T$ large enough, then let $epsilon$ decrease to zero. This proves $e lt.eq.slant M$. Repeating with $-e$ proves the lower bound. The field $e=z$ under a flat zero surface shows why boundedness matters.
]

In particular a zero residual gives uniqueness. A constant residual changes the potential gauge but leaves the velocity intact. For derivatives one may subtract the midrange of $r$ and replace $R$ by half the oscillation. Use the actual gauge for a potential rate entering pressure.

#proposition[The largest velocity error is bounded by its supremum on the surface.] <prop-gradient-maximum>
#proof[
*Step 1. Differentiate.* For $F=sum_i E_i^2$ the product rule gives
$ partial_j F=2 sum_i E_i E_(i j), quad
  Delta F=2 sum_(i,j) E_(i j)^2 + 2 sum_i E_i partial_i Delta E
  =2 sum_(i,j) E_(i j)^2 gt.eq.slant 0. $
Harmonicity supplies the interior derivatives. Reflection preserves the squared norm.

*Step 2. Compare.* On the doubled cell $F+epsilon z^2$ has strictly positive Laplacian. At an interior maximum every diagonal second derivative would be nonpositive, a contradiction. Let $epsilon$ decrease to zero after bounding by the two outer graphs. In deep water choose a plane below the troughs. Its smooth periodic trace has summable first derivative Fourier moments by repeated integration by parts. Each nonconstant mode below that plane decays as $exp(k(z-z_0))$ by separation, and the constant mode has zero gradient. The gradient therefore tends uniformly to zero at depth. Apply the same comparison on finite cells, taking the perturbation to zero before sending the floor down.
]

== Recovering the potential

To obtain a harmonic trial, first recover the coefficients on a reference plane, then continue each mode to the probe. A vertical Taylor polynomial can approximate that last evaluation. Apply the harmonic error bounds to the underlying modal field and add the polynomial remainder separately. The two errors are estimated in @bounds and @transfer.

#model("iwk-crest-modal")

A nonzero horizontal mode with wavevector $xi$ has $k=|xi|$ and vertical factor $C$ satisfying $C''=k^2 C$. Write $C=A cosh(k(z+d))+B sinh(k(z+d))$. The condition $C'(-d)=k B=0$ removes $B$. Normalising at $z_*$ gives the displayed ratio. In deep water the term proportional to $exp(-k z)$ is unbounded below, leaving $exp(k(z-z_*))$. At $k=0$ the affine solution has zero slope in either case. The finite-depth profile also occurs in the progressive wave of #cite(<Dean1991>, form:"prose"), p. 62.

#model("iwk-vertical-taylor")

The polynomial is centred at height $z_r$. The residual $r(x)$ measures the discrepancy on the graph. A whole horizontal plane and a disc at one point require different analytic information. The example in @sec-packet separates the two tests.

== What a moving particle feels <sec-rates>

The surface trace moves with the graph. Differentiate at fixed horizontal position to find
$ psi_t=chi(x,eta,t)+w(x,eta,t) eta_t, quad
   chi=partial_t phi, quad w=partial_z phi. $
The Eulerian rate $chi$ differentiates at fixed physical position. Smooth time dependence and the stationary bed give $Delta chi=partial_t Delta phi=0$ and $chi_z=partial_t phi_z=0$ on the bed. Impose boundedness of the rate in deep water as well.

The surface particles in #cite(<Lannes2013>, form:"prose"), pp. 5–6, equations (1.5)–(1.6), follow the fluid velocity. Along any particle path $dot(bold(X))=bold(u)$ the same chain rule gives
$ bold(a)=dif/(dif t) bold(u)(bold(X)(t),t)
 =nabla chi+(nabla bold(u)) bold(u), quad nabla bold(u)=nabla^2 phi. $ <eq-acceleration>
Here $bold(u)=(u,w)$ or $(u,v,w)$, and row $i$, column $j$ of its gradient is $partial_j u_i$. Equality of mixed derivatives gives $sum_j u_j partial_j u_i=sum_j u_j partial_i u_j=partial_i (frac(abs(bold(u))^2,2))$. Substitution in the inviscid momentum balance with gravity makes
$ nabla (chi + frac(abs(bold(u))^2,2) + g z + (p-p_"atm")/rho_w)=0. $
Absorb the spatial constant into the time-dependent potential gauge. With constant density $rho_w$ this gives
$ p_"dyn"=p-p_"atm"+rho_w g z, quad
  p_"dyn"/rho_w=-chi-frac(abs(bold(u))^2,2). $ <eq-pressure>
At constant atmospheric surface pressure the rate trace is therefore $-g eta-frac(abs(bold(u))^2,2)$. It needs the true surface speed or an enclosure of it. A second harmonic residual supplies the missing rate information in @acceleration.
