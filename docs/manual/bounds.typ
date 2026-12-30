// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Turning a residual into a velocity bound <bounds>

At positive depth the ball around a probe averages out short waves. At the surface the ball disappears. A second argument then compares the error with two explicit functions in a thin layer of water. For both arguments we need maxima over a continuous surface, including the gaps between sample points.

#model("iwk-residual-bounds")

The distinction between pointwise and integrated errors matters here. The variational estimates in #cite(<Kurz2021>, form:"prose"), p. 939, control the energy of a harmonic error through a boundary mismatch. The quantity sought here is velocity at a specified point, even when that point is a crest.

== A ball beneath a sloping surface <sec-interior-ball>

#figure(
  grid(columns:(1fr,1fr), gutter:4mm,
    box(width:72mm,height:48mm)[
      #place(top+left,dx:31mm,dy:16mm)[#circle(radius:12mm,stroke:0.8pt+rgb("8E2A3F"))]
      #place(top+left)[#line(start:(29mm,2.5mm),end:(65mm,29.5mm),stroke:1.1pt+navy)]
      #place(top+left)[#line(start:(8mm,35mm),end:(67mm,35mm),stroke:(paint:rgb("5C6670"),dash:"dashed"))]
      #place(top+left)[#line(start:(43mm,13mm),end:(43mm,28mm),stroke:0.6pt+navy)]
      #place(top+left)[#line(start:(43mm,28mm),end:(50.2mm,18.4mm),stroke:0.7pt+rgb("8E2A3F"))]
      #place(top+left,dx:42.4mm,dy:27.4mm)[#circle(radius:0.6mm,fill:navy)]
      #place(top+left,dx:3mm,dy:1mm)[Surface]
      #place(top+left,dx:4mm,dy:36mm)[Bed]
      #place(top+left,dx:39mm,dy:18mm)[$s$]
      #place(top+left,dx:48mm,dy:23mm)[$rho$]
      #place(top+left,dx:38.5mm,dy:29mm)[$P$]
    ],
    box(width:72mm,height:48mm)[
      #place(top+left)[#line(start:(6mm,6mm),end:(64mm,19mm),stroke:1.1pt+navy)]
      #place(top+left)[#line(start:(6mm,16mm),end:(64mm,29mm),stroke:0.9pt+rgb("8E2A3F"))]
      #place(top+left)[#line(start:(6mm,35mm),end:(64mm,35mm),stroke:(paint:rgb("5C6670"),dash:"dashed"))]
      #place(top+left)[#line(start:(35mm,12.5mm),end:(35mm,22.5mm),stroke:0.7pt+navy)]
      #place(top+left,dx:37mm,dy:15.5mm)[$delta$]
      #place(top+left,dx:30mm,dy:3mm)[$z=eta(x)$]
      #place(top+left,dx:7mm,dy:25mm)[$z=eta(x)-delta$]
      #place(top+left,dx:6mm,dy:36mm)[$z=-d$]
    ]),
  caption:[Two local sections through the water. On the left the open ball may cross the bed after reflection. On the right the lower edge of the comparison layer must stay strictly above the bed. The sketches use different slopes.],
) <fig-ball-collar>

#lemma[Let $S gt.eq.slant sup |nabla_x eta|$. At a wet point $P=(x_0,z_0)$ of vertical depth $s=eta(x_0)-z_0>0$ the distance to the boundary of the extended fluid satisfies
$ op("dist")(P,partial Omega_"ext") gt.eq.slant rho:=s/sqrt(1+S^2). $ <eq-ball-radius>
] <lem-ball-radius>
#proof[
*Step 1. Use a slant distance.* Work on the periodic covering space. For any point $(x,eta(x))$ of the upper graph put $l=|x-x_0|$. Integration of the slope along the horizontal segment gives $|eta(x_0)-eta(x)| lt.eq.slant S l$. Thus
$ s & =eta(x_0)-eta(x)+eta(x)-z_0 \
 & lt.eq.slant S l+|eta(x)-z_0|
 lt.eq.slant sqrt(1+S^2) sqrt(l^2+(eta(x)-z_0)^2). $
The last inequality is Cauchy–Schwarz for the pairs $(S,1)$ and $(l,|eta(x)-z_0|)$. This argument also covers points of the graph below the probe.

*Step 2. Check the mirror.* The reflected surface has the same slope bound. Its vertical separation at $x_0$ is $z_0+2d+eta(x_0)=s+2(z_0+d) gt.eq.slant s$ since the probe is wet. Applying the first calculation with vertical direction reversed gives the same lower bound. In deep water only the upper graph occurs.
]

== The sharp centre gradient <sec-gradient>

#theorem[In spatial dimension $n=2$ or $3$, if $e$ is harmonic and $|e| lt.eq.slant R$ in an open ball of radius $rho$ centred at $P$, then
$ |nabla e(P)| lt.eq.slant frac(C_n^((1)) R,rho), quad C_2^((1))=4/pi, quad C_3^((1))=3/2. $ <eq-interior-bounds>
Neither ball constant can be decreased.] <thm-ball>
#proof[
*Step 1. Differentiate one radius.* Take $0<r_0<rho$ and a unit vector $v$. The function $y mapsto e(P+r_0 y)$ is harmonic on a neighbourhood of the closed unit ball and has continuous boundary values $f(xi)=e(P+r_0 xi)$ of modulus at most $R$. With normalised sphere measure $dif nu$ the Poisson formula of #cite(<Axler2001>, form:"prose"), pp. 10–12, gives
$ e(P+r_0 t v)=integral frac(1-t^2,(1-2t mu+t^2)^(n/2)) f(xi) dif nu(xi),
  quad mu=xi dot v. $
For $|t| lt.eq.slant 1/2$ the denominator base is at least $(1-|t|)^2 gt.eq.slant 1/4$, so the differentiated integrand is uniformly bounded. The numerator derivative vanishes at zero and the other factor has derivative $(-n/2)(-2 mu)=n mu$ there. Consequently
$ r_0 partial_v e(P)=n integral mu f(xi) dif nu(xi). $

*Step 2. Integrate the direction cosine.* In the plane take $mu=cos theta$. In space use polar angle $theta$ and integrate the azimuth from zero to $2pi$. The two constants are
$ frac(2,2pi) integral_0^(2pi) |cos theta| dif theta
    =frac(4,pi) integral_0^(pi/2) cos theta dif theta=4/pi, $
$ frac(3 dot 2pi,4pi) integral_0^pi |cos theta| sin theta dif theta
    =3/2 integral_(-1)^1 |mu| dif mu=3/2. $
Take $v$ along the gradient if it is nonzero, and let $r_0$ tend to $rho$. The zero gradient satisfies the bound directly.

*Step 3. Check sharpness.* The Poisson integral on the full ball of boundary values $R op("sgn")(xi dot v)$ is harmonic and bounded by $R$ because the positive kernel has unit mass. Differentiating it at the centre gives the absolute integrals just evaluated. This also checks the $p=infinity$ case of #cite(<Kresin2010>, form:"prose"), corollary 3.2, pp. 176–177. Their unit-ball constant is $2n omega_(n-1)/((n-1)omega_n)$ with sphere areas $omega_1=2$, $omega_2=2pi$ and $omega_3=4pi$. Bounded harmonic functions on the smaller ball satisfy the required bounded radial norms.
]

For a probe at positive depth $s$, use $C_n^((1)) R sqrt(1+S^2)/s$. A ball may touch the graph in the limit because the proof used smaller closed balls. The constants describe balls, while the geometric radius and the residual bound may both be conservative.

== Reaching the surface with a barrier <sec-collar>

Assume $D gt.eq.slant max r-min r$, $D_1 gt.eq.slant sup |nabla_x r|$, $A=D_2 gt.eq.slant sup |Delta_x r|$ and $Q gt.eq.slant sup |Delta_x eta|$. In particular $D=2R$ is admissible. The Laplacian of the elevation is the sum of its horizontal second derivatives. It need not equal the mean curvature of the graph.

#lemma[For $gamma>Q$ and $0<delta<H_"min"$ set
$ B_z (gamma,delta)=max(frac(D gamma,1-exp(-gamma delta)),
                      frac(A exp(gamma delta),gamma-Q)). $ <eq-collar-minimax>
Then $|e_z| lt.eq.slant B_z$ at the surface and the full velocity error throughout the water satisfies
$ |nabla e| lt.eq.slant sqrt((D_1+S B_z)^2+B_z^2). $ <eq-collar>
] <lem-collar>
#proof[
*Step 1. Construct the comparison.* Let $t=eta(x)-z$, $f=e-r(x)$ and $b(t)=B_z (1-exp(-gamma t))/gamma$. In this expression $B_z$ is a fixed number. The strip $0<t<delta$ lies in the fluid. Since $b'=B_z exp(-gamma t)$ and $b''=-gamma b'$,
$ Delta b &= b'' |nabla t|^2+b' Delta t \
 &= B_z exp(-gamma t) (Delta_x eta-gamma(1+|nabla_x eta|^2)) \
 &lt.eq.slant -B_z exp(-gamma delta)(gamma-Q) lt.eq.slant -A. $
The last inequality uses the second entry of @eq-collar-minimax. Since $Delta f=-Delta_x r$, both $f-b$ and $-f-b$ have nonnegative Laplacian.

*Step 2. Check the two edges.* Both functions vanish at the top. By @lem-reflection the difference of $e$ and $r$ is bounded by $D$ at the lower edge. The first entry of @eq-collar-minimax gives $b(delta) gt.eq.slant D$. The maximum argument of @prop-gradient-maximum therefore gives $|f| lt.eq.slant b$ in the strip. Divide by $t$ and take the limit from below the surface. Since $b(0)=0$ and $b'(0)=B_z$, differentiability gives $|e_z| lt.eq.slant B_z$ there.

*Step 3. Recover the horizontal part.* The chain rule gives $nabla_x r=nabla_x e+ e_z nabla_x eta$ at the top. Hence $|nabla_x e| lt.eq.slant D_1+S B_z$. The horizontal and vertical components are orthogonal. Squaring, adding and applying @prop-gradient-maximum proves @eq-collar.
]

== The best exponential collar <sec-optimum>

The first constraint weakens as the collar widens. The second grows because the barrier bends less at the lower edge. Their balance gives the exact optimum within this family. If $D=0$ the trace is constant. If $A=0$, periodic integration by parts gives $integral |nabla_x r|^2=-integral r Delta_x r=0$, again forcing a constant. Both cases give zero velocity error by @lem-reflection.

#proposition[For $D,A>0$ put $a=sqrt(A/D)$. Without a bed restriction the optimal parameters and value are
$ gamma_*=Q+a, quad delta_*=frac(ln(1+gamma_* /a),gamma_*), quad
  B_z^*=Q D+2sqrt(D A). $ <eq-open-collar>
Use these parameters if $delta_*<H_"min"$. Otherwise the infimum is approached as the width increases to the available thickness.] <prop-collar>
#proof[
*Step 1. Balance at fixed rate.* Write $x=gamma-Q>0$ and $y=exp(gamma delta)>1$. The two entries are $D gamma y/(y-1)$ and $A y/x$. The first decreases continuously from infinity to $D gamma$, the second increases to infinity. Their unique crossing therefore minimises their maximum. Dividing the equality by $y$ gives $y=1+D gamma x/A$ and the common value
$ D gamma+A/x=Q D+2sqrt(D A)+(sqrt(D x)-sqrt(A/x))^2. $
The square vanishes exactly at $x=a$. Taking $ln y/gamma$ gives the asserted width.

*Step 2. Fix a narrow width.* Let $0<delta lt.eq.slant delta_*$. Put $v=gamma_* /a gt.eq.slant 1$. Since $ln(1+v)=integral_0^v (1+t)^(-1) dif t>v/(1+v)$, differentiation gives $(ln(1+v)/v)'<0$. Thus
$ a delta lt.eq.slant a delta_*=frac(ln(1+v),v) lt.eq.slant ln 2 < 1. $
The first entry increases with $x$, since its derivative has the sign of $exp(u)-1-u>0$ at $u=gamma delta>0$, by the exponential series. The second has logarithmic derivative $delta-1/x<0$ on $0<x lt.eq.slant a$. It diverges at zero. At $a$ the first dominates because decreasing the width from $delta_*$ increases the first and decreases the second. A unique crossing in $(0,a]$ follows. To its left the second term is larger than at the crossing. To its right the first is larger, even beyond $a$.

*Step 3. Locate the crossing.* Its equation and the integral form obtained by dividing by $D(Q+x)$ are
$ D x(Q+x)=A(exp((Q+x)delta)-1), quad
   x=A/D integral_0^delta exp((Q+x)t) dif t. $ <eq-bed-rate>
Set $u=(A/D) integral_0^delta exp(Q t) dif t$. This equals $A delta/D$ for $Q=0$ and $A(exp(Q delta)-1)/(D Q)$ otherwise. The factor $exp(x t)$ lies between one and $exp(a delta) lt.eq.slant 2$. It follows that $u lt.eq.slant x lt.eq.slant min(2u,a)$. The sign of the left side minus the right side of the first equality in @eq-bed-rate is the sign of the first barrier entry minus the second, by multiplication by a positive factor. A negative sign raises the lower endpoint and a positive sign lowers the upper one.

*Step 4. Compare widths.* Increasing $delta$ up to $delta_*$ lowers the first entry and raises the second at the old crossing. The new crossing therefore has larger $x$. At every crossing the common value is $D(Q+x)+A/x$, whose derivative $D-A/x^2$ is negative for $0<x<a$. Thus the best value decreases to the thickness limit if the open optimum is excluded. Equality of the limiting width and the thickness gives an infimum because the layer must stay open above the bed.
]

The call `collar_bound` takes upper endpoints for $D,D_1,A,S,Q$ and a lower endpoint for thickness. At precision $p$ bits the restricted branch shrinks the smaller of that thickness and a lower bound for $delta_*$ by the factor $1-2^(min(-1,8-p))$ and rounds down. Each conclusive bisection halves the bracket. An uncertain sign stops the search. The final calculation checks $gamma>Q$ and $0<delta<H_"min"$ and evaluates *both* entries of @eq-collar-minimax outwards. The proof of validity uses these checks alone, so a small loss of optimality cannot invalidate the upper bound.

== Enclosing a continuous residual on a line <sec-one-cover>

The input to `prepare` is a trigonometric parametrisation $X(q)=q+U(q)$, $Y(q)=eta(X(q))$, $Psi(q)=psi(X(q))$ of period $2pi$ in the scaled coordinate. Require even $N gt.eq.slant 8$ cells with centres $2pi j/N$. For a cosine and sine pair $(c_j,s_j)$ write $a_j=sqrt(c_j^2+s_j^2)$. Its derivative of order $l$ is a phase shift of amplitude $j^l a_j$. The sum of these amplitudes bounds the derivative. On a half-cell of radius $pi/N$ the variation of any derivative is at most that radius times the next derivative bound by integration. Apply this to the first two derivatives of $X,Y$, including the linear part of $X$, and to $Y$ itself. Check $X' gt.eq.slant m>0$ and $d+Y>0$. Differentiating $Y=eta(X)$ twice gives
$ eta_x=Y'/X', quad eta_(x x)=(Y''-eta_x X'')/(X')^2. $
Taking absolute upper endpoints over all cells now gives $S,Q$.

#proposition[The finite series data in `certify_1d` give continuous bounds on $r$, $r_x$ and $r_(x x)$ by adding the following analytic tails to discrete Fourier moments.] <prop-1d-cover>
#proof[
*Step 1. Bound the analytic continuation.* For a real series $f$ define
$ C(f)=|c_0|+sum_(j>0) a_j cosh(j sigma), quad
   I(f)=sum_(j>0) a_j sinh(j sigma). $
Each pair is a shifted real cosine. The cosine addition formula at a complex argument bounds its real and imaginary parts separately by the corresponding terms of $C$ and $I$ on $|op("Im") q| lt.eq.slant sigma$. The modulus is bounded by $C$ too, since $|cos(u+i v)|^2=cos^2 u+sinh^2 v lt.eq.slant cosh^2 v$.

Let $F(q)=r(X(q))$, and use $b_0,b_j$ for the trial mean and nonnegative pair amplitudes on the zero plane. The two exponentials in the bed profile have nonnegative normalised weights summing to one. Each vertical exponential has modulus at most $exp(j C(Y))$, and the horizontal factor at most $exp(j(sigma+I(U)))$. Only nonzero frequencies enter the tail. Subtract the constant terms $Psi_0$ of the trace and $b_0$ of the trial before estimating it. On the strip we obtain
$ |F-Psi_0+b_0| lt.eq.slant M:=C(Psi-Psi_0)+sum_(j>0) b_j exp(j(sigma+I(U)+C(Y))). $
The subtraction leaves every nonzero Fourier coefficient unchanged. Shifting the integral as in @thm-modal gives $|hat(F)_j| lt.eq.slant M t^abs(j)$ for $j eq.not 0$, where $t=exp(-sigma)<1$. The nodes and their discrete transform still use the full residual $F$, including its mean.

*Step 2. Include every alias.* Put $p=N/2$ and $T_l=2M sum_(j=p)^infinity j^l t^j$ for $l=0,1,2$. Geometric summation with $h=t/(1-t)$ gives
$ T_0=2M t^p/(1-t), quad T_1=T_0 (p+h), quad
  T_2=T_0 ((p+h)^2+h/(1-t)). $
Let $d_j$ be the discrete Fourier coefficient divided by the number of nodes. Summing the roots of unity gives $d_j=sum_(l in ZZ) hat(F)_(j+l N)$, since a multiple of $N$ has average one and every other frequency has average zero. Absolute convergence permits this grouping. For $|j|<p$ a folded index has modulus at least $p$ and at least $|j|$. Thus replacing the true low modes by $d_j$ costs at most $T_l$ in moment $l$. The omitted high modes, including both Nyquist signs, cost another $T_l$. Consequently
$ norm(F^((l)))_infinity lt.eq.slant U_l:=
   sum_(|j|<p) |j|^l |d_j|+2 T_l, quad 0^0=1. $

*Step 3. Return to physical coordinates.* At a maximum of $|F|$ choose the sign giving a maximum of the signed function. Its derivative vanishes, so the error to the nearest node is at most $U_2 integral_0^(pi/N) t dif t=U_2 (pi/N)^2/2$. The chain rule yields $F'=r_x X'$ and $F''=r_(x x) (X')^2+r_x X''$. We may take
$ R=min(U_0,max_j |F(2pi j/N)|+U_2 (pi/N)^2/2), $
$ D_1=U_1/m, quad D_2=(U_2+D_1 norm(X'')_infinity)/m^2. $
The largest lower endpoint of the nodal moduli bounds the continuous maximum from below. A sparse sample alone supplies no upper bound.
]

== Rounding and decisions <sec-decision>

Following the verification principle of #cite(<Rump2010>, form:"prose"), p. 292, evaluate the hypotheses with outward enclosures. The midpoint and radius arithmetic of #cite(<Johansson2017>, form:"prose") encloses a real number in `Arb` and both parts of a complex number in `Acb`. An exact rational input and a previously rounded decimal can represent different data. Raising the precision later cannot restore lost input information.

For a nonzero ball $x$, `upper_bound` uses `nextfloat(Float64(ubound(x), RoundUp))`. The first operation selects an upper endpoint, the conversion rounds towards positive infinity, and the last takes one further representable step. The lower counterpart uses `prevfloat` and `RoundDown`. Exact zero stays zero.

Suppose $0 lt.eq.slant L lt.eq.slant E lt.eq.slant U$ enclose the *same* nonnegative error. Let $c>0$ convert units and $T gt.eq.slant 0$ be the tolerance. The call `decision(L, U, T; scale=c)` returns `:pass` if $c U lt.eq.slant T$, `:fail` if $c L>T$ and `:refine` otherwise. These implications follow by multiplying the enclosure by $c$. Equality at the upper endpoint passes. Equality at the lower endpoint alone cannot prove failure. Ordinary finite binary numbers and rationals are compared as exact rationals. For balls the comparison uses the lower endpoint of the lower bound and the upper endpoint of the upper bound. A decision needs a proved ordering. Nonfinite or reversed input bounds, a negative tolerance or a nonpositive scale are invalid.

The shorter call `decision(U, T)` uses zero for the lower bound. A large upper bound alone can only request refinement. In particular a lower bound on the potential residual cannot serve as a lower bound on the velocity error.
