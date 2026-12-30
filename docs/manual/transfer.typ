// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Three different limits on reconstruction <transfer>
#let corollary = statement.with("Corollary")

A Fourier sum tests a whole horizontal plane. A Taylor series at one probe tests a disc. Computing either set of coefficients from a moving boundary raises a third question, convergence in the shape of the boundary. A single wave can pass two tests and fail the third.

== How high can a Fourier sum reach? <sec-modal>

Begin with an exact plane trace $f(x)=phi(x,z_r)$ below every trough and above the bed. A plane above the troughs needs a separate hypothesis of continuation. Write $xi_j=2pi j/L$ on a line, or $xi_j=(2pi j_1/L_1,2pi j_2/L_2)$ on a rectangle. Put $k=|xi_j|$, $h=z-z_r$ and let $C_k$ be the vertical profile of @foundations normalised at $z_r$. The Fourier representation is
$ phi(x,z)=sum_j hat(f)_j C_k (z) exp(i xi_j dot x). $ <eq-modes>
The normalisation of $hat(f)_j$ is the integral of $f(x) exp(-i xi_j dot x)$ divided by the horizontal period volume.

#block(breakable:false)[
#theorem[Suppose $f$ is holomorphic and bounded by $M$ for $|op("Im") x|<sigma$ in Euclidean norm. At every height above or on the bed with $h<sigma$, @eq-modes converges absolutely with all derivatives. Truncation after index $K$ on the line or after the square $max_i |j_i| lt.eq.slant K$ on the rectangle gives the following potential and Euclidean velocity error bounds.] <thm-modal>

Set $alpha=beta=2pi/L$ on the line. On the rectangle put $kappa_i=2pi/L_i$, $alpha=min_i kappa_i$ and $beta=sqrt(kappa_1^2+kappa_2^2)$. Write $q=exp(-alpha(sigma-h))$, $N=K+1$ and $S_l=sum_(j=N)^infinity j^l q^j$.
#figure(placement:none,
  table(columns:3,align:center,stroke:none,inset:5pt,
    table.hline(stroke:0.7pt+navy),
    table.header([Horizontal domain],[Potential],[Velocity]),
    table.hline(stroke:0.35pt+navy),
    [Line],[$4 M S_0$],[$4 beta M S_1$],
    [Rectangle],[$16 M S_1$],[$16 beta M S_2$],
    table.hline(stroke:0.7pt+navy)),
  caption:[Strip bounds for exact plane coefficients. Each square shell has a number of modes proportional to its index, so both sums on a rectangle gain one power of that index.],
) <fig-modal-tails>
]

#proof[
*Step 1. Shift the integral.* For $k>0$ take $y=-s xi_j/k$ with $0<s<sigma$. Shift each integral to imaginary part $y_i$. The vertical edges cancel by periodicity. Each intermediate imaginary vector has length at most $s$, so Cauchy's theorem applies. The exponential has modulus $exp(xi_j dot y)=exp(-s k)$, giving #box[$|hat(f)_j| lt.eq.slant M exp(-s k)$]. Letting $s$ increase to $sigma$ proves the coefficient estimate. The mean has modulus at most $M$ by averaging.

*Step 2. Allow for the bed.* For $k>0$ write $a=exp(-2k(z+d))$ and $b=exp(-2k(z_r+d))$, taking both zero at infinite depth. Then
$ C_k (z)=exp(k h)(1+a)/(1+b), quad
   C'_k (z)=k exp(k h)(1-a)/(1+b). $
Since $0 lt.eq.slant a,b lt.eq.slant 1$, the first multiplier is between $exp(k h)/2$ and $2 exp(k h)$. The norm of the gradient multiplier is at most
$ sqrt(k^2 C_k^2+(C'_k)^2) lt.eq.slant k C_k+|C'_k|
  =frac(2k exp(k h),1+b) lt.eq.slant 2k exp(k h). $
Each further derivative brings at most one more power of $k$ in the exponential representation.

*Step 3. Count the omitted indices.* A line has two indices of magnitude $j>0$. A square shell of index $j$ has $(2j+1)^2-(2j-1)^2=8j$. On that shell at least one coordinate has magnitude $j$ and neither exceeds $j$, so $alpha j lt.eq.slant k lt.eq.slant beta j$. Multiplying the coefficient estimate by the two multiplier bounds gives $2M q^j$ and $2beta j M q^j$ per mode. Summing the counts gives exactly the displayed estimates. For unequal rectangular cutoffs take the smaller cutoff. This enlarges the omitted set in the bound.

*Step 4. Sum without approximation.* Since $0<q<1$, differentiate the geometric series on compact subintervals of that range. With $w=q/(1-q)$ the identities are
$ S_0=q^N/(1-q), quad S_1=q S'_0=S_0 (N+w), $
$ S_2=q S'_1=S_1 (N+w)+S_0 q w'
    =S_0 ((N+w)^2+w/(1-q)). $
The exponential decay also sums every fixed polynomial weight, proving uniform convergence for all derivatives on each closed height band below the limit. Below the troughs separation of variables gives the physical coefficients by @eq-bvp. The sum is harmonic by convergence through two derivatives. Equality extends to the connected wet part below the limit by uniqueness of analytic continuation of harmonic functions. Indeed both functions have local power series by the interior Poisson formula, and equality propagates through overlapping balls from the common lower band.
]

The geometric sums in @fig-modal-tails are exact. The estimates discard phase cancellations. For an error $epsilon_j$ in each retained coefficient add $2 epsilon_j exp(k h)$ and $2 k epsilon_j exp(k h)$ for each signed nonzero mode, by the same multiplier bounds. The mean contributes only its own potential error. No estimate on unknown coefficients follows from convergence of a finite sum.

#proposition[The exact modal ceiling is $z_r+sigma_*$, where
$ sigma_*=-limsup_(|xi_j| arrow.r infinity)
    frac(log |hat(f)_j|,|xi_j|), quad log 0=-infinity. $
Below it the series converges with all derivatives. Above it the potential sums diverge in mean square. Changing the plane within the common band preserves this ceiling.] <prop-ceiling>
#proof[
*Step 1. Test the exponential rate.* For $h<sigma_*$ select $h<s<sigma_*$. Eventually $|hat(f)_j| lt.eq.slant exp(-s k)$ by the definition of the upper limit. The proof of @thm-modal applies to that tail. For $h>sigma_*$ select $sigma_*<s<h$. Infinitely many coefficients exceed $exp(-s k)$ in modulus. Their continued moduli exceed $exp((h-s) k)/2$, so orthogonality makes the mean square unbounded. A finite spectrum gives $sigma_*=infinity$.

*Step 2. Move the plane.* For another admissible height $z'_r$ the new coefficient is $hat(f)_j C_k (z'_r)$. Its logarithmic modulus differs by $k(z'_r-z_r)$ plus a term bounded by $ln 2$ from the ratio in Step 2 of the preceding proof. Zero coefficients stay zero. Division by $k$ and passage to the upper limit subtract $z'_r-z_r$ from $sigma_*$.

*Step 3. Check paired velocities on the line.* For a conjugate pair write $hat(f)_j exp(i k x)=A+i B$ for the positive frequency. Its horizontal and vertical contributions are $-2 k C_k B$ and $2 C'_k A$. Their combined norm is at least $2 C'_k |hat(f)_j|$ because $k C_k gt.eq.slant C'_k gt.eq.slant 0$. Above the ceiling $z>z_r>-d$, so $a$ tends to zero and $C'_k gt.eq.slant k exp(k h)/4$ for large $k$. On the subsequence of Step 1 these increments fail to tend to zero at every abscissa. No conclusion at the ceiling follows from the root test.
]

== How far can one vertical series reach? <sec-taylor>

In the plane set $Z=x+i z$ and $V=phi_x-i phi_z$. The two Cauchy–Riemann equations follow from $phi_(x x)=-phi_(z z)$ and equality of mixed derivatives. Thus $V$ is holomorphic and its modulus is speed. At $Z_0=x_0+i z_r$ use the analytic germ $F(t)=V(Z_0+i t)$. In space continue each velocity component in complex height at fixed horizontal position. The smallest component radius controls the vector.

#theorem[Let $B_*$ be the supremum of radii admitting a single-valued holomorphic extension of $F$ to the open disc centred at zero. Its Taylor series at step $h$ converges for $|h|<B_*$ and diverges for $|h|>B_*$. If $|h|<B<B_*$ and $|F| lt.eq.slant M_B$ on the circle of radius $B$, the degree $p$ remainder is at most
$ frac(M_B q^(p+1),1-q), quad q=abs(h)/B. $ <eq-taylor>
] <thm-taylor>
#proof[
*Step 1. Estimate the coefficients.* For each $j gt.eq.slant 0$ the circle lies inside a holomorphic disc. Cauchy's integral formula gives
$ a_j=frac(F^((j)) (0), j!) = frac(1,2pi i) integral_(|t|=B) F(t)/t^(j+1) dif t, quad
  |a_j| lt.eq.slant frac(2pi B M_B,2pi B^(j+1))=M_B/B^j. $
The same integral bound holds for the Euclidean norm of a vector. Expanding $1/(t-h)$ as $sum_(j gt.eq.slant 0) h^j/t^(j+1)$ converges uniformly on the circle, so the series equals $F(h)$. Summing the omitted geometric terms proves @eq-taylor. Conversely convergence at a larger step would bound $|a_j h^j|$ and give normal convergence on every smaller disc. The resulting holomorphic continuation would contradict the definition of $B_*$.

*Step 2. Bound imperfect derivatives.* For a mode of wavenumber $k$, expanding the two vertical exponentials at $z_r$ replaces each exponential by a polynomial with absolute sum at most $sum_(j=0)^p (k|h|)^j/j! lt.eq.slant exp(k|h|)$. At the plane the direct and reflected weights sum to one. The norm of each exponential's velocity multiplier is $sqrt(2)k lt.eq.slant 2k$. Hence the error from computing the polynomial with truncated modes obeys @fig-modal-tails with $h$ replaced by $|h|$ whenever $|h|<sigma$. This bound is uniform in degree. For fixed $p$ the polynomial weights alone are summable against $exp(-sigma k)$ at any finite step.

*Step 3. Use a smaller coefficient circle.* Suppose the discrepancy between the exact and computed analytic functions is bounded by $E_b$ on a circle of radius $b$ about the expansion centre and holomorphic inside and across it. Cauchy's estimate bounds the coefficient errors by $E_b/b^j$. Add $E_b sum_(j=0)^p (|h|/b)^j$ to @eq-taylor. The sum is finite even for $|h| gt.eq.slant b$. For a Taylor centre $z_r$ at or above the bed and strip data on the recovery plane $z_*$, choose $b$ with $z_r+b-z_*<sigma$. The direct and reflected terms on that circle are bounded by their absolute weights at $z_r$ times $exp(k b)$. For velocity the horizontal and vertical multipliers have squared norm $2 k^2 (|u|^2+|v|^2)$ for direct and reflected terms $u,v$, since $|u+v|^2+|u-v|^2=2(|u|^2+|v|^2)$. At $z_r$ the reflected weight is no greater than the direct one. Thus the multiplier norm on the circle is at most $2k exp(k(z_r+b-z_*))$. This gives the strip estimate at $z_r+b$ even when part of the complex disc extends below the bed. With `disc` and `strip` together the calculation tries one quarter, one half, three quarters and seven eighths of $sigma-(z_r-z_*)$ for $b$ and takes the smallest bound for each quantity.
]

== A pole above a lower crest <sec-packet>

Write $l>0$ for the vertical step up to a crest at $i z_c$, reserving $d$ for the water depth. The fourth argument of `disc_criterion` is this step. Denote a singularity of the branch continued from the plane by $ell+i z_p$.

#corollary[The singularity lies strictly inside the disc needed to reach the crest exactly when
$ ell^2+(z_p-z_c)^2+2l(z_p-z_c)<0. $ <eq-disc>
A singularity inside forces divergence.] <cor-disc>
#proof[
*Step 1. Subtract squared lengths.* The squared distance to the centre $i(z_c-l)$ minus the squared radius is
$ ell^2+(z_p-z_c+l)^2-l^2=ell^2+(z_p-z_c)^2+2l(z_p-z_c). $
A negative value makes the radius of holomorphy strictly smaller than the step.

*Step 2. Locate the threshold.* For $z_p gt.eq.slant z_c$ every term is nonnegative. Otherwise division by $2(z_c-z_p)>0$ gives $l>(ell^2+(z_c-z_p)^2)/(2(z_c-z_p))$. Check every periodic image, including the nearest one. Equality requires a separate argument.
]

The periodic poles of #cite(<Wilkening2015>, form:"prose"), pp. 190–193, equations (3.23)–(3.25), illustrate a horizontal series diverging on a regular part of a graph. Here is a different deep-water example in units with period $2pi$. Prescribe
$ eta(x)=0.15(1+0.5 cos(4x))cos(8x), quad
  zeta=exp(-i(Z-pi/4)-0.12), $
$ V(Z)=sum_(j in {4,8,12}) j c_j exp(-i j Z)+0.025 zeta/(1-zeta), $
where $(c_4,c_8,c_12)=(0.010,0.015,0.004)$. This is a prescribed harmonic field. Branch points in steady gravity waves have their own geometry, discussed by #cite(<Grant1973>, form:"prose") and #cite(<Lushnikov2016>, form:"prose").

The elevations at zero and $pi/4$ are $0.225$ and $0.075$. The poles solve $zeta=1$, so $Z=pi/4+2pi m+0.12i$ for integers $m$, all outside the water. A complex primitive is
$ i sum_j c_j exp(-i j Z)-0.025 i log(1-zeta). $
Indeed $zeta'=-i zeta$ gives the indicated derivative. A logarithm exists on the simply connected lifted water region because its argument never vanishes. Below the troughs the power series of the logarithm is periodic. Uniqueness of continuation preserves that period. The real part of the primitive is the desired potential.

Below $0.12$ the geometric part has tail $0.025 zeta^(K+1)/(1-zeta)$ for $K gt.eq.slant 12$. Its successive moduli have ratio $exp(z-0.12)$, which exceeds one at the higher crest. The ceiling is $0.12$ because above it the individual geometric terms grow. At the high crest the Taylor radius is instead
$ B_*=sqrt((pi/4)^2+(l-0.105)^2), quad
   l_"crit"=((pi/4)^2+0.105^2)/0.210. $
The unique nearest pole fixes this radius. At $l=l_"crit"$ subtract its principal part $A/(t-t_0)$ with $A eq.not 0$ and $|t_0|=l$. The remaining function is analytic in a larger disc, so its Taylor terms tend to zero at the crest. The subtracted part has terms $-A h^j/t_0^(j+1)$ of constant modulus $|A|/l$. Hence even a pole *on* the circle can defeat the transfer.

#figure(
  box(width:147mm,height:48mm)[
    #let point(j) = {
      let x = (j - 100)/120
      let y = 0.15*(1 + 0.5*calc.cos(4*x))*calc.cos(8*x)
      (35mm + x*40mm, 14mm - y*40mm)
    }
    #place(top+left,dx:15.8mm,dy:5mm)[#circle(radius:19.2mm,stroke:0.75pt+rgb("007F86"))]
    #place(top+left)[#line(start:(1.67mm,24.2mm),end:(87mm,24.2mm),stroke:(paint:rgb("5C6670"),dash:"dotted"))]
    #place(top+left)[#line(start:(1.67mm,9.2mm),end:(87mm,9.2mm),stroke:(paint:rgb("8E2A3F"),dash:"dashed"))]
    #place(top+left)[#curve(stroke:1pt+navy,curve.move(point(0)),..range(1,257).map(j=>curve.line(point(j))))]
    #place(top+left)[#line(start:(35mm,5mm),end:(35mm,24.2mm),stroke:0.65pt+rgb("007F86"))]
    #place(top+left,dx:34.3mm,dy:23.5mm)[#circle(radius:0.7mm,fill:rgb("007F86"))]
    #place(top+left,dx:65.516mm,dy:8.3mm)[#circle(radius:0.9mm,fill:rgb("8E2A3F"))]
    #place(top+left,dx:91mm,dy:3mm)[#text(size:10pt)[Surface in blue]]
    #place(top+left,dx:91mm,dy:8mm)[#text(size:10pt)[Pole at $(pi/4,0.12)$]]
    #place(top+left,dx:91mm,dy:13mm)[#text(size:10pt)[Dashed modal ceiling]]
    #place(top+left,dx:91mm,dy:22mm)[#text(size:10pt)[Plane at $z=-0.255$]]
    #place(top+left,dx:91mm,dy:31mm)[#text(size:10pt)[Taylor step $l=0.48$]]
  ],
  caption:[The prescribed wave and the complex vertical disc in equal horizontal and vertical length units. The pole above the small crest lies outside the circle through the high crest. The dashed line still cuts off the Fourier sum below that crest.],
) <fig-taylor-circle>

== Graph transfer and the printed recurrences <sec-h2>

Now we know $psi$ on $z=lambda eta_1 (x)$ and want the trace of the same harmonic field on $z=lambda eta_2 (x)$. Use the zero plane as reference. The definition in #cite(<Bateman2003>, form:"prose"), p. 81, equations (19)–(20), gives precisely this transfer for a field satisfying the bed condition. A horizontal derivative of the potential also has zero normal derivative on the bed. The vertical velocity itself satisfies a zero *value* there, so recover it by differentiating the potential.

*The multiplier.* The Fourier integral in #cite(<Bateman2003>, form:"prose"), p. 78, equation (15), assigns $D$ the symbol $|xi|$. The radial operator printed beneath it instead gives
$ -i partial_r exp(i xi dot x)=frac(xi dot x,abs(x)) exp(i xi dot x). $
At $x=(0,1)$ and $xi=(1,0)$ this vanishes although the multiplier is one. Use $D=sqrt(-Delta_x)$ and take the elevation powers outside the derivatives.

Write $V_0=I$. For $j>0$ define $V_j$ by its vertical derivative symbol at the plane,
$ V_j (k)=cases(k^j & quad j " even", k^j tanh(k d) & quad j " odd"), quad
  E_j (f)u=frac(f^j,j!) V_j u. $
In deep water replace $tanh(k d)$ by one. These formulas follow by differentiating $cosh(k(z+d))$ or $exp(k z)$ exactly $j$ times. The evaluation series is $S(lambda f)=sum_(j gt.eq.slant 0) lambda^j E_j (f)$. Multiplication by $f$ generally does not commute with $D$. For example $f D 1=0$ whereas $D(f dot 1)=f$ for $f=cos x$. Thus powers printed as $(f D)^j$ in the graph formulas must be read as $f^j D^j$, with the height factors on the left.

#block(breakable:false)[
#proposition[With $A_j=E_j (eta_1)$ and $B_j=E_j (eta_2)$, the coefficients of the graph transfer and its fast evaluation obey
$ H_(2,0)=I, quad H_(2,m)=B_m-sum_(n=0)^(m-1) H_(2,n) A_(m-n) quad (m>0), $ <eq-h2-slow>
$ xi_0=psi, quad xi_m=-sum_(j=1)^m A_j xi_(m-j), quad
 H_(2,m) psi=sum_(j=0)^m B_j xi_(m-j). $ <eq-h2>
These identities hold as formal series before any convergence assumption.] <prop-h2>
]
#proof[
*Step 1. Compose the two evaluations.* For arbitrary plane data $u$, evaluating first at the source and transferring gives the target evaluation. Thus $H_2 S(lambda eta_1)=S(lambda eta_2)$. The constant terms yield $H_(2,0) I=I$. At degree $m$ the convolution is $H_(2,m) I+sum_(n<m) H_(2,n) A_(m-n)=B_m$, proving @eq-h2-slow.

*Step 2. Invert once.* Write $u=sum_(m gt.eq.slant 0) lambda^m xi_m$. The equation $S(lambda eta_1) u=psi$ fixes $xi_0=psi$ and sets each positive coefficient $xi_m+sum_(j=1)^m A_j xi_(m-j)$ to zero. Substituting in $S(lambda eta_2) u$ gives @eq-h2. At every degree the identity on the diagonal gives uniqueness.
]

The source inversion is the trace recursion of #cite(<Dommermuth1987>, form:"prose"), p. 270, equations (2.4)–(2.5), with the leading trace indexed by zero. Their equations (2.11)–(2.12) on p. 271 give the vertical profiles. The negative recursion also appears in #cite(<Bateman2003>, form:"prose"), p. 78, equation (17). In deep water the formulas in #cite(<West1987>, form:"prose"), pp. 11805–11806, equations (9)–(16), give the evaluation and inversion. In equation (17) on p. 11806, differentiating $exp(k z)$ before setting $z=eta$ gives $k^(m+1)$ in summand $m$ in place of the printed $k^m$. In the line for $W_2$ the middle term correctly uses $Phi_1$ but prints $k$ in place of $k^2$. The last term prints $Phi_3$ in place of $Phi_0$. With both corrections the degree-two velocity is
$ W_2=D Phi_2+eta D^2 Phi_1+frac(eta^2,2)D^3 Phi_0. $

*The parity split.* In #cite(<Bateman2003>, form:"prose"), p. 82, equations (21a)–(21b), use the full dependence of every lower $H_(2,n)$ on both graphs. For even $m$, even $n$ gives the plain multiplier and odd $n$ gives $tanh(D d)$. For odd $m$ these roles interchange. In the last sum of (21b) the divisor must be $(m-n)!$ and the multiplier $tanh(D d)$ in place of the printed $m-n$ and $tan(D d)$. Both follow from the derivative order $m-n$ in @eq-h2-slow. In the infinite-depth limit the hyperbolic factor tends to one for every positive wavenumber. A positive derivative order already annihilates the mean.

*The two cancellations.* In their equation (22) the printed auxiliary rule is $mu_0=psi$, $mu_m=sum_(n<m) B_(m-n) mu_n$. The proposed answer at degree $m>0$ subtracts $mu_m$ from that very sum, so it vanishes. Applying the same line at zero would give $-psi$ because the sum is empty. The required constant term is $psi$. The first two steps of @eq-h2 give
$ xi_1=-A_1 psi, quad xi_2=-A_2 psi-A_1 xi_1=(A_1^2-A_2)psi, $
$ H_(2,1)=B_1-A_1, quad H_(2,2)=B_2-A_2-B_1 A_1+A_1^2. $
The mixed product in their equation (23) is printed as $-B_1^2$. Changing only the auxiliary elevation in (22) gives $mu_1=A_1 psi$ and $mu_2=(A_2+A_1^2)psi$, hence $B_2-A_2+B_1 A_1-A_1^2$. Both product signs are then reversed. The negative source recursion and the positive target sum must be used together.

== One mode settles the signs and the radius <sec-shape-radius>

#block(breakable:false)[
For constant heights $a,b$ and $psi=cos(k x)$, division by the source profile gives
$ cal(M)(lambda)=frac(cosh(k(d+lambda b)),cosh(k(d+lambda a))) $
at finite depth and $exp(k lambda(b-a))$ in deep water.
]
For $a=0$ the addition formula gives $cosh(k lambda b)+tanh(k d)sinh(k lambda b)$. Its coefficients at degrees one and two are $b k tanh(k d)$ and $b^2 k^2/2$. The printed fast rule loses both. The printed quadratic expression loses $b^2 k^2 tanh^2(k d)$ from the second. Taking $a eq.not 0$ and $b=0$ also tests the sign of $A_1^2$. The following check uses the four samples of $cos x$ over one period. The array entry at index $m+1$ is the term of degree $m$.

```julia
using InternalWaveKinematics
g = h2_transfer(0, 0.2, [1.0,0.0,-1.0,0.0], 2pi;
                depth=1, order=2)
@assert g.terms[2][1] ≈ 0.2*tanh(1)
@assert g.terms[3][1] ≈ 0.02
```

#proposition[For real $a eq.not 0$, $b eq.not a$, $k>0$ and $0<d<infinity$, the Taylor radius in shape is
$ |lambda_0|=frac(sqrt(d^2+pi^2/(4 k^2)),|a|). $ <eq-shape-radius>
The series converges at $lambda=1$ exactly when this radius exceeds one.] <prop-radius>
#proof[
*Step 1. Find the poles.* Solving $exp(2k(d+lambda a))=-1$ yields $lambda_j=(-d+i(j+1/2)pi/k)/a$ for $j in ZZ$. The derivative of the denominator is $k a sinh(i(j+1/2)pi)=i(-1)^j k a eq.not 0$. The numerator argument has real part $k d(1-b/a) eq.not 0$, so it cannot be a zero of the hyperbolic cosine. The nearest poles have $j=0,-1$. Taking moduli gives @eq-shape-radius.

*Step 2. Test equality.* Inside and outside this radius the power-series test applies. If $|lambda_0|=1$ and the series converged at one, its coefficients $c_j$ would tend to zero. For any $epsilon>0$ choose $J$ so $|c_j|<epsilon$ for $j gt.eq.slant J$. At $0<t<1$,
$ (1-t)|cal(M)(t lambda_0)|
 lt.eq.slant (1-t)sum_(j<J)|c_j|+epsilon(1-t)sum_(j=J)^infinity t^j
 = (1-t)sum_(j<J)|c_j|+epsilon t^J. $
The upper limit is at most every positive $epsilon$. Yet a simple pole with residue $A eq.not 0$ gives limit $|A/lambda_0|>0$, a contradiction.
]

A source at the reference level, equal graphs or deep water gives an entire multiplier after removal of any common zeros. The call `transfer_radius(k, a, d)` knows only the source. Equal graphs must be recognised separately. An entire vertical profile can therefore have a finite radius of source inversion.

== A sufficient test for two variable graphs <sec-wiener>

The transformed-field analysis of #cite(<Nicholls2009>, form:"prose") separates the effect of a small boundary deformation from the discretisation error. Their remark 2.2 on p. 2711 discusses artificial boundary placement. Their theorem 3.1 on p. 2716 estimates Sobolev norms of the coefficients, and theorem 3.4 on pp. 2719–2720 treats Fourier–Legendre approximation. Here the aim is an explicit pointwise bound on a second graph in one horizontal dimension. The proof constructs the continued solution first and identifies its coefficients afterwards.

Measure lengths in units of $L/(2pi)$. For $s gt.eq.slant 0$ use the weighted Wiener norm
$ norm(f)_s=sum_(j in ZZ) |hat(f)_j| exp(|j|s). $ <eq-wiener>
Choose $lambda_*>1$, $0<y<d$, $sigma_1>sigma_2>sigma_3>0$. Define
$ h_*=d-y, quad C=coth(h_*), quad J=frac(1,sinh^2 (h_*)), quad
 sigma_0=sigma_1+C y, $
$ Delta=sigma_1-sigma_2, quad Lambda=frac((C+1)y,exp(1) Delta). $
In deep water set $C=1$, $J=0$ and allow any $y>0$. For real periodic data require $norm(psi)_(sigma_0)<infinity$ and
$ lambda_* norm(eta_1)_(sigma_0) &lt.eq.slant y, quad
 lambda_* norm(eta'_1)_(sigma_0) (C+y J)<1, \
 sigma_3+lambda_* norm(eta_2)_(sigma_3)+(C+1)y &lt.eq.slant sigma_2,
 quad Lambda<1. $ <eq-smallness>

#theorem[Under @eq-smallness the graph transfer of @eq-h2 extends holomorphically to $|lambda|<lambda_*$. For real $lambda$ and real graph data it gives the physical potential at wet targets and its continuation at the other targets. At $lambda=1$ the error through degree $m$ on the real target is bounded by
$ E_m=C norm(psi)_(sigma_0) frac(lambda_*^(-m),lambda_* -1). $
For the physical velocity the bound is $sqrt(2)E_m/(exp(1) Delta(1-Lambda))$.] <thm-wiener>

#proof[
*Step 1. Control products, shifts and derivatives.* Weighted summation is isometric to ordinary summable sequences after multiplying each coefficient by its positive weight. The resulting space is complete. Convolution and $|j| lt.eq.slant |l|+|j-l|$ give
$ norm(f g)_s &lt.eq.slant sum_(j,l)|hat(f)_l| |hat(g)_(j-l)|exp((|l|+|j-l|)s) \
 &=norm(f)_s norm(g)_s. $
Absolute summation also bounds $|f(w)|$ on $|op("Im")w| lt.eq.slant s$. Hence
$ norm(exp(i j U))_s lt.eq.slant sum_(m gt.eq.slant 0) (|j| norm(U)_s)^m/m!
     =exp(|j| norm(U)_s). $
If $norm(U)_(sigma_1) lt.eq.slant C y$, summing $hat(f)_j exp(i j x)exp(i j U)$ gives
$ norm(f(dot+U))_(sigma_1)
 lt.eq.slant sum_j |hat(f)_j| exp(|j|(sigma_1+C y))=norm(f)_(sigma_0). $
For $a>0$ differentiation of $t exp(-a t)$ gives $(1-a t)exp(-a t)$. Its maximum on $t gt.eq.slant 0$ is $1/(exp(1)a)$. Consequently $norm(f')_s lt.eq.slant norm(f)_(s+a)/(exp(1)a)$.

*Step 2. Bound the depth multiplier.* For a complex strip depth $D$ with $op("Re")D gt.eq.slant h_*$ let $T_D$ kill the mean and multiply nonzero mode $j$ by $-i op("sgn")(j)coth(|j|D)$. With $u=|j|D$,
$ |coth u|=abs(frac(1+exp(-2u),1-exp(-2u)))
 lt.eq.slant frac(1+exp(-2op("Re")u),1-exp(-2op("Re")u)) lt.eq.slant C. $
Since $|sinh(a+i b)|^2=sinh^2 a+sin^2 b$, the depth derivative has modulus at most $|j|/sinh^2 (|j|h_*) lt.eq.slant J$. Indeed the derivative of $t/sinh^2 t$ has the sign of $tanh t-2t<0$ for $t>0$, since $tanh 0=0$ and $(tanh t)' lt.eq.slant 1$. Integrating on the segment between depths gives
$ norm(T_D f)_s lt.eq.slant C norm(f)_s, quad
  norm((T_(D_1)-T_(D_2))f)_s lt.eq.slant J |D_1-D_2| norm(f)_s. $
In infinite depth the multiplier is $-i op("sgn")(j)$ and independent of depth.

*Step 3. Straighten the source.* On the closed ball $norm(Y)_(sigma_1) lt.eq.slant y$ put $D=d+hat(Y)_0$ at finite depth, $D=infinity$ otherwise, and $U=T_D Y$. The mean has modulus at most $y$, so the depth condition holds. The shift has norm at most $C y$. For two inputs subtract their shifts as $T_(D_1)(Y_1-Y_2)+(T_(D_1)-T_(D_2))Y_2$. The difference of means is bounded by the norm of $Y_1-Y_2$. Step 2 thus gives Lipschitz constant $C+y J$.

Iterate $Y mapsto lambda eta_1 (dot+U)$ starting at zero. The first inequality of @eq-smallness and Step 1 keep every iterate in the ball. Integrating $eta'_1$ along the segment between two shifts, which stays in the shift ball, gives Lipschitz constant
$ q=lambda_* norm(eta'_1)_(sigma_0)(C+y J)<1. $
Successive differences are at most $q^j y$ after $j$ iterations. Their summable bound gives uniform convergence, and two fixed points would have distance at most $q$ times that distance. The Fourier series for each composition converges normally by Step 1. The multipliers are holomorphic away from the imaginary depth axis and bounded as in Step 2. Each iterate is therefore holomorphic in $lambda$, and uniform convergence preserves holomorphy inside the disc. Write $Y,U,D$ for the limiting quantities. In particular $norm(Y)_(sigma_1) lt.eq.slant |lambda| norm(eta_1)_(sigma_0)$. Conjugate symmetry is preserved for real $lambda$.

*Step 4. Identify the physical strip.* For real $lambda$ set $cal(Z)(w)=w+G(w)$ with
$ G(w)=i hat(Y)_0+sum_(j eq.not 0) g_j exp(i j w), quad
 g_j=i hat(Y)_j (1-op("sgn")(j)coth(|j|D)). $
On the top $G=U+i Y$, so $Y(q)=lambda eta_1 (q+U(q))$ gives the correct surface. At finite depth, for $j>0$,
$ g_j exp(j D)=frac(-i hat(Y)_j,sinh(j D))
   =overline(g_(-j))exp(-j D). $
This uses $(coth t-1)exp(t)=(coth t+1)exp(-t)=1/sinh t$. The nonconstant part at the bed is real and the height is $-D+hat(Y)_0=-d$. In deep water only negative frequencies survive.

The maximum modulus of a positive frequency on the strip occurs at the bed, where $1/sinh(j D) lt.eq.slant coth(j D)$. A negative frequency is largest at the top. Thus every mode there is bounded by $(C+1)|hat(Y)_j|$. Step 1 now gives
$ |G'| lt.eq.slant (C+1)sum_j |j| |hat(Y)_j|
 lt.eq.slant frac((C+1)y,exp(1)sigma_1)<Lambda<1. $
Consequently $X_q=op("Re")cal(Z)'>0$ for $cal(Z)(q+i v)=X+i Z$. Each level is a graph because $X$ increases by $2pi$ each period. At fixed $X$ we have $dif q/(dif v)=-X_v/X_q$ and
$ (dif Z)/(dif v)=Z_v-Z_q X_v/X_q
    =X_q+Z_q^2/X_q=frac(abs(cal(Z)')^2,X_q)>0 $
by the Cauchy–Riemann equations. Every physical height between the bed and surface is reached exactly once. At infinite depth $G$ tends to a bounded constant and the height tends to minus infinity.

*Step 5. Invert at the target without conjugating the parameter.* Set $P_(plus.minus)=U plus.minus i Y$. Each has norm at most $(C+1)y$ at width $sigma_1$. For $|op("Im")x| lt.eq.slant sigma_3$ solve the two equations
$ w_(plus.minus)=x plus.minus i lambda eta_2 (x)-P_(plus.minus) (w_(plus.minus)). $
On the closed disc $|w-x| lt.eq.slant sigma_2-sigma_3$ the imaginary part has modulus at most $sigma_2$. The third inequality of @eq-smallness keeps the image in that disc. Step 1 gives $|P'_(plus.minus)| lt.eq.slant (C+1)y/(exp(1) Delta)=Lambda<1$. Iteration converges uniformly by the same geometric difference estimate, producing holomorphic $w_(+),w_(-)$ in the open parameter disc and spatial strip. For real graph data, real $x$ and real $lambda$, uniqueness gives $w_(-)=overline(w_(+))$. On the union of the physical strip and $|op("Im")w| lt.eq.slant sigma_2$, the real derivative of $w+P_(+)(w)$ is positive by Steps 4 and 5. The level argument of Step 4 therefore identifies the inverse at wet points and continues it across a boundary elsewhere.

*Step 6. Extend the field.* The top trace $b=psi(dot+U)$ has $norm(b)_(sigma_1) lt.eq.slant norm(psi)_(sigma_0)$. The conformal change preserves harmonicity since the transformed Laplacian is multiplied by $|cal(Z)'|^2$, and the horizontal bed has zero normal derivative. Separating in the straight strip at real shapes gives modes $exp(i j q)cosh(|j|(D+v))/cosh(|j|D)$ at $w_(+)=q+i v$. Split the hyperbolic cosine into exponentials. With $nu_j=op("sgn")(j)$ and $r_j=exp(-2|j|D)$, zero in deep water, the result is
$ F(lambda,x)=hat(b)_0+sum_(j eq.not 0) hat(b)_j
   frac(exp(i j w_(-nu_j))+r_j exp(i j w_(nu_j)),1+r_j). $ <eq-transfer-field>
Indeed $i j(q-i nu_j v)=i j q+|j|v$. The other sign gives the reflected term. Both inverses in @eq-transfer-field remain holomorphic for complex $lambda$. Each exponential is bounded by $exp(|j|sigma_2)$ and $(1+|r_j|)/|1+r_j| lt.eq.slant C$ by the exponential estimate of Step 2. The tail beyond $|j|=N$ is at most $C exp(-N Delta) norm(psi)_(sigma_0)$. Thus $F$ is holomorphic and bounded by $C norm(psi)_(sigma_0)$.

*Step 7. Identify the Taylor coefficients.* Replace the target height $lambda eta_2 (x)$ by an independent $zeta$. Choose $0<zeta_0<min(d,sigma_2-sigma_3)$, then choose $lambda_0>0$ small enough that
$ lambda_0 max_i norm(eta_i)_infinity < zeta_0/2, quad
 sigma_3+zeta_0+(C+1)lambda_0 norm(eta_1)_(sigma_0)<sigma_2. $
Here the infinity norm denotes the real supremum. The strict margins and the last bound of Step 3 allow the inversions and sums for $|zeta|<zeta_0$, $|lambda|<lambda_0$. For real small $lambda$ the band $-zeta_0 < zeta < -zeta_0 / 2$ is wet across the whole period. Its physical Fourier coefficients are proportional to $cosh(|j|(d+zeta))$ or $exp(|j|zeta)$ by the lower condition, with constant mean. Continuing in $zeta$ and then in $lambda$ gives the same identities near zero, normalised by the values at $zeta=0$.

Write $F(lambda,x,0)=sum_m lambda^m xi_m (x)$. Uniform convergence on smaller discs permits Fourier integration and differentiation there. The coefficient of $lambda^m zeta^j$ is $V_j xi_m/j!$ by the preceding profiles. Substitution of $zeta=lambda eta_1$ gives $psi$ for small real $lambda$. Equating powers forces @eq-h2 by its triangular uniqueness. Substitution of $lambda eta_2$ gives the other half of that recurrence.

*Step 8. Differentiate before evaluation.* For independent physical height $z$, differentiating $w_(plus.minus)+P_(plus.minus) (w_(plus.minus))=x plus.minus i z$ gives
$ partial_x w_(plus.minus)=1/(1+P'_(plus.minus) (w_(plus.minus))), quad
  partial_z w_(plus.minus)=(plus.minus i)/(1+P'_(plus.minus) (w_(plus.minus))). $
These expressions are valid locally by the nonvanishing denominator and bounded by $1/(1-Lambda)$ at the target. Differentiating each exponential in @eq-transfer-field therefore bounds either velocity component by
$ frac(C,1-Lambda)sum_j |j| |hat(b)_j|exp(|j|sigma_2)
 lt.eq.slant frac(C norm(psi)_(sigma_0),exp(1) Delta (1-Lambda)). $
The positive width margin gives absolute convergence of these derivative sums. Step 7 yields the two target coefficients of degree $m$ as
$ sum_(j=0)^m frac(eta_2^j,j!) V_j partial_x xi_(m-j), quad
  sum_(j=0)^m frac(eta_2^j,j!) V_(j+1) xi_(m-j). $
Differentiating the trace after substitution would also differentiate the graph.

*Step 9. Sum the shape tail.* For a quantity bounded by $B$ throughout the parameter disc, Cauchy's estimate at radii tending to $lambda_*$ bounds coefficient $j$ by $B lambda_*^(-j)$. At one the discarded sum is at most
$ B sum_(j=m+1)^infinity lambda_*^(-j)
  =B frac(lambda_*^(-m-1),1-1/lambda_*)=B frac(lambda_*^(-m),lambda_* -1). $
Apply this first with the potential bound of Step 6, then with the component bound of Step 8. The Euclidean norm of two components bounded by the same number contributes $sqrt(2)$.
]

These hypotheses are sufficient. Failure of the inequalities leaves convergence undecided. For a steep graph the independently measurable residual of @bounds remains available even if the source series has supplied a poor trial.
