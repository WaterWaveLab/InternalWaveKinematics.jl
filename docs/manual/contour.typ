// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= How a conformal contour filters the error <contour>

A short wave decays rapidly on the way down a flat strip. In a curved fluid region we must also ask how far the point of interest lies down that strip and how the map changes the speed. There are two ways to use this information. One propagates a residual from the surface. The other compares velocities directly on an interior line and applies to the water below it.

#model("iwk-conformal-contour")

== A wave over a straight bed <sec-map>

The inverse change of variables in #cite(<Stokes1880>, form:"prose"), p. 315, treats the physical coordinates as a conjugate pair. Here we use the conformal coordinates of #cite(<Clamond2018b>, form:"prose"), pp. 495–498, in particular the surface multiplier on p. 498, equations (3.23)–(3.24). Divide lengths and potential by $L/(2pi)$ so that velocities retain their units (@sec-period-scales). Write $w=q+i v$ for the strip coordinate and $Z=x+i z$ for the physical one. The scaled water depth $d$ and scaled strip depth $D_c$ are positive and either both finite or both infinite. The call `conformal_surface(Y, d, D_c, m, c)` uses a finite sequence of real amplitudes $Y_j$ starting at $j=1$. Supply the strip depth independently. The metric test follows in @sec-metric. At finite depth the constructor sets $m=D_c-d$. At infinite depth it takes the supplied mean. Define
$ r_j=exp(-2j D_c), quad a_j=Y_j/(1-r_j), $
$ cal(Z)(w)=w+i m+i sum_(j gt.eq.slant 1)a_j (exp(-i j w)-r_j exp(i j w)). $ <eq-map>
All sums over $Y_j$ or $a_j$ end at the last supplied mode. Set $r_j=0$ in deep water. On the top, taking the real and imaginary parts gives
$ X(q)&=q+sum_j a_j (1+r_j)sin(j q), \
  Y(q)&=m+sum_j Y_j cos(j q), quad psi(X(q))=c(X(q)-q). $
The horizontal coefficient is $Y_j/tanh(j D_c)$ since $tanh(j D_c)=(1-r_j)/(1+r_j)$. At $v=-D_c$ the two exponentials including their weights have equal magnitudes $exp(-j D_c)$. Their difference is purely imaginary, so $z=m-D_c=-d$. At infinite depth the correction to $w+i m$ decays to zero. This prescription fixes a harmonic problem. A separate dynamic condition would be needed to identify a freely travelling gravity wave.

== A lower bound for the metric <sec-metric>

#lemma[Suppose $X'(q) gt.eq.slant m_1>0$ and $m_1 lt.eq.slant 1$. Throughout the strip,
$ |cal(Z)'| gt.eq.slant op("Re")cal(Z)' gt.eq.slant m_1, quad
  op("Re")(frac(1,cal(Z)')) gt.eq.slant m_2, $
where $m_2$ is a positive lower bound for $min(1,inf_q X'(q)/(X'(q)^2+Y'(q)^2))$. The map covers the water exactly once per period.] <lem-metric>
#proof[
*Step 1. Test the surface.* The cell estimates in @sec-one-cover apply to $X'$ and $Y'$ and give both lower bounds used by `prepare`. There is also a direct test for `contour_bound`. Write $lambda_j=j a_j (1+r_j)$ and append zeros past the end. Multiplication of a finite geometric sum by its conjugate gives
$ F_k=abs(sum_(l=0)^k exp(i l q))^2
      = k+1+2 sum_(j=1)^k (k+1-j) cos(j q). $
Each difference $j$ occurs $k+1-j$ times. The modulus of the sum is at most $k+1$, so $0 lt.eq.slant F_k lt.eq.slant (k+1)^2$. Put $h_k=lambda_k-lambda_(k+1)$ and $u_k=h_k-h_(k+1)$. Shifting the second sum by one gives
$ sum_(k gt.eq.slant j)(k+1-j)u_k=sum_(k gt.eq.slant j)h_k=lambda_j. $
The constant contribution uses $sum_(k gt.eq.slant 1)(k+1)u_k=lambda_1+h_1=2lambda_1-lambda_2$. Comparing coefficients now gives
$ X' &= 1-lambda_1+lambda_2/2+1/2 sum_(k gt.eq.slant 1) u_k F_k, \
     &gt.eq.slant 1-lambda_1+lambda_2/2+1/2 sum_(k gt.eq.slant 1)min(0,u_k)(k+1)^2=:m_1. $
Only negative coefficients need the upper estimate for $F_k$. This lower bound is at most one because the mean of $X'$ is one. The direct test requires a strictly positive lower endpoint.

*Step 2. Enter the water.* Differentiation gives
$ cal(Z)'(w)=1+sum_j j a_j (exp(-i j w)+r_j exp(i j w)). $
At the bed this is real. Replacing $v$ by $-2D_c-v$ interchanges the two real exponential weights, conjugating the derivative. Hence its real part is harmonic in the doubled strip with identical values on both outer edges. The minimum principle of @lem-reflection gives the first bound. In deep water apply the same principle down to a horizontal line and let that line recede, using uniform convergence of the derivative to one. The derivative is now nonzero, so its reciprocal is holomorphic, has the same conjugation property and tends to one at infinite depth. At the top its real part is $X'/(X'^2+Y'^2)$. The same minimum argument yields the second bound.

*Step 3. Check coverage.* Put $x=x(q,v)$ and $z=z(q,v)$. Every horizontal strip line maps to a graph since $x_q gt.eq.slant m_1$ and $x(q+2pi,v)=x(q,v)+2pi$. For fixed $x$, implicit differentiation gives $dif q/dif v=-x_v/x_q$. The relations $z_v=x_q$ and $x_v=-z_q$ then yield
$ (dif z)/(dif v) = z_v-frac(z_q x_v,x_q)=(x_q^2+z_q^2)/x_q>0. $
Thus the graphs foliate the region from the bed, or from infinite depth, to the surface.
]

== Transporting the residual <sec-strip>

#theorem[Let $F(q)=r(X(q))$ have an absolutely summable first Fourier moment. Put $R_j=2|hat(F)_j|$ for $j>0$. At scaled conformal depth $0 lt.eq.slant b lt.eq.slant D_c$ the physical velocity error satisfies
$ |nabla e| lt.eq.slant frac(1,m_1) sum_(j gt.eq.slant 1) j R_j f_j (b), quad
 f_j (b)=cases(frac(cosh(j(D_c-b)),cosh(j D_c)) & quad D_c<infinity, exp(-j b) & quad D_c=infinity). $ <eq-strip>
For a wet probe at vertical depth $s$ the right side can be evaluated at $b=min(D_c,m_2 s)$.] <thm-strip>
#proof[
*Step 1. Pull back the error.* The two columns of the derivative of $cal(Z)$ are perpendicular with common length $|cal(Z)'|$. Both coordinates are harmonic. Thus the chain rule gives $Delta(e compose cal(Z))=|cal(Z)'|^2 (Delta e) compose cal(Z)=0$. At the bed $x_v=0$ and $z_v=x_q$, so the strip normal derivative is $x_q e_z=0$. The upper trace is $F$.

For frequency $j>0$ the vertical equation is $f''=j^2 f$ with $f(0)=1$. Zero derivative at $D_c$ selects the even hyperbolic cosine about $D_c$. Boundedness at infinity selects the decaying exponential. These give @eq-strip. The mean mode is constant. Since $0 lt.eq.slant f_j lt.eq.slant 1$ and $|f'_j| lt.eq.slant j f_j$ by $|sinh t| lt.eq.slant cosh t$, the series and its first derivatives converge uniformly. On each compact interior strip exponential decay also permits two differentiations. The sum solves the same problem, hence equals $e compose cal(Z)$ by @lem-reflection applied to the difference.

*Step 2. Preserve the phase.* The real pair contributes $R_j cos(j q+alpha_j) f_j (b)$ with $alpha_j$ the argument of $hat(F)_j$, or zero if it vanishes. With $u=j q+alpha_j$ its squared gradient length is
$ R_j^2(j^2 sin^2 u thin f_j^2+cos^2 u thin (f'_j)^2)
   lt.eq.slant R_j^2 j^2 f_j^2 (sin^2 u+cos^2 u)=R_j^2 j^2 f_j^2. $
Sum the lengths and divide by the local scaling $|cal(Z)'| gt.eq.slant m_1$. In the flat deep case a single cosine attains equality for $m_1=1$.

*Step 3. Convert depths.* Along the upward segment set $W(t)=cal(Z)^(-1)(x+i(z+t))$ for $0 lt.eq.slant t lt.eq.slant s$. By @lem-metric this path exists, with $W'(t)=i/cal(Z)'(W(t))$. Consequently
$ b=op("Im")(W(s)-W(0))=integral_0^s op("Re")(frac(1,cal(Z)'(W(t)))) dif t gt.eq.slant m_2 s. $
Each $f_j$ decreases with $b$ since its derivative is nonpositive. Replacing the depth by the indicated lower bound preserves the estimate.
]

For `strip_bound(cert, b)` take $p=N/2$, $M$, $sigma$, $d_j$ and $T_1$ from @prop-1d-cover. For $0<j<p$ the two alias sequences start at distances $N-j$ and $N+j$. Sum the two geometric progressions and double for the real pair to obtain
$ R_j lt.eq.slant 2 |d_j|+frac(4 M exp(-(N-j)sigma),1-exp(-N sigma)). $
The remaining first moment costs at most $T_1 f_p (b)$. Indeed the derivative of $log f_j$ with respect to real $j>0$ is
$ (D_c-b)tanh(j(D_c-b))-D_c tanh(j D_c) lt.eq.slant 0 $
because both nonnegative factors increase with their depth argument. At infinite depth the derivative is $-b$. Thus all higher factors are bounded by the first omitted one. Divide the combined estimate by $m_1$. The call `bounds_at_depth` also makes the conversion in @thm-strip.

== How deep is the contour? <sec-clearance>

The direct call `contour_bound(Y, d, D_c, m, c, s, b; depth, n, K)` requires a nonempty finite list of positive $Y_j$, speed $c>0$ and $0<b<D_c$. The trace is $psi(X(q))=c(X(q)-q)$. The argument `s` here holds the finite real trial sine coefficients $s_k$ on $z=0$. The required vertical depth below the surface is `depth`. At $v=-b$ put
$ p_j=a_j exp(-j b), quad t_j=a_j r_j exp(j b), quad
  delta_c=sum_j j(p_j+t_j). $
The image has horizontal and vertical coordinates
$ X_b (q)=q+sum_j (p_j+t_j)sin(j q), quad
  Z_b (q)=m-b+sum_j (p_j-t_j)cos(j q). $

#figure(
  box(width:148mm,height:53mm)[
    #let image-point(q,b) = {
      let a = 0.5 * calc.exp(-b)
      (4mm+(q+a*calc.sin(q))*22mm,14mm+(b - a*calc.cos(q))*22mm)
    }
    #let path(b,stroke) = curve(stroke:stroke,curve.move(image-point(0,b)),
      ..range(1,161).map(j=>curve.line(image-point(j*calc.pi/80,b))))
    #place(top+left)[#path(0,1pt+navy)]
    #place(top+left)[#path(0.85,1pt+rgb("8E2A3F"))]
    #place(top+left)[#curve(stroke:(paint:rgb("007F86"),thickness:0.85pt,dash:"dashed"),
        curve.move(image-point(calc.pi/2,0)),..range(1,41).map(j=>curve.line(image-point(calc.pi/2,j*0.85/40))))]
    #place(top+left)[#line(start:image-point(calc.pi/2,0),end:(49.5575mm,34.0694mm),stroke:0.8pt+rgb("1C1C1C"))]
    #place(top+left,dx:4mm,dy:45mm)[#text(size:10pt,fill:navy)[Surface]]
    #place(top+left,dx:33mm,dy:45mm)[#text(size:10pt)[Fixed $x$ in black]]
    #place(top+left,dx:69mm,dy:45mm)[#text(size:10pt,fill:rgb("007F86"))[Fixed $q$ dashed]]
    #place(top+left,dx:105mm,dy:45mm)[#text(size:10pt,fill:rgb("8E2A3F"))[Interior contour]]
  ],
  caption:[One period of @eq-map in deep water with $m=0$, $Y_1=1/2$ and $b=0.85$. The two paths start at $q=pi/2$ on the surface. The vertical probe and the curve of constant conformal abscissa reach the contour at different points. Both axes have the same scale.],
) <fig-contour>

#lemma[If $delta_c<1$, the greatest vertical gap between the surface and this contour at a common physical abscissa is bounded by
$ G_c=b+frac(sum_j (Y_j-p_j+t_j),sqrt(1-delta_c^2)). $ <eq-gap>
The clearance test requires $G_c$ to be no larger than `depth`.] <lem-clearance>
#proof[
*Step 1. Bound the contour slope.* Write $u+i v_1=cal(Z)'(q-i b)$. The derivative formula gives $(u-1)^2+v_1^2 lt.eq.slant delta_c^2$, so $u gt.eq.slant 1-delta_c>0$. Now
$ delta_c^2 u^2-(1-delta_c^2)v_1^2
 gt.eq.slant delta_c^2 u^2-(1-delta_c^2)(delta_c^2-(u-1)^2)
 = (u-1+delta_c^2)^2 gt.eq.slant 0. $
Consequently $|v_1/u| lt.eq.slant L_c=delta_c/sqrt(1-delta_c^2)$. This is the slope of the physical contour graph in absolute value.

*Step 2. Compare equal parameters.* Put $h_j=a_j (1+r_j)-p_j-t_j$ and $l_j=Y_j-p_j+t_j$. Factoring gives
$ h_j=a_j (1-exp(-j b))(1-r_j exp(j b)), $
$ l_j=a_j (1-exp(-j b))(1+r_j exp(j b)). $
The last exponential product lies in $[0,1)$ because $b<D_c$. Thus $0 lt.eq.slant h_j lt.eq.slant l_j$. The horizontal displacement at fixed $q$ is $sum_j h_j sin(j q)$ and the vertical one is $b+sum_j l_j cos(j q)$.

*Step 3. Compare equal physical abscissas.* Write $z_b$ for the contour height as a function of physical position. Since $z_b (X_b (q))=Z_b (q)$ and the slope is at most $L_c$,
$ Y(q)-z_b (X(q)) &lt.eq.slant Y(q)-Z_b (q)+L_c|X(q)-X_b (q)| \
 &lt.eq.slant b+sum_j l_j (cos(j q)+L_c|sin(j q)|). $
The scalar product of $(1,L_c)$ with the unit vector $(cos(j q),|sin(j q)|)$ is at most $sqrt(1+L_c^2)=1/sqrt(1-delta_c^2)$. This proves @eq-gap for every $x=X(q)$.
]

== A bound from interior samples <sec-direct>

#block(breakable:false)[
#theorem[For the map and trial of @sec-clearance suppose @lem-metric and @lem-clearance hold. Set
$ tau=b/2, quad A_j=p_j exp(j tau), quad B_j=t_j exp(-j tau), quad
  E=sum_j j(A_j+B_j). $
Require $E<1$. Let $S_c$ bound the largest velocity mismatch at $N$ equally spaced contour parameters, with $N$ positive and even. Take a positive integer $K$ with $theta=(exp(1)pi K/(2N))^2<1$. With the Laurent tail $T$ from Step 3, the velocity error on and below the contour is at most
$ frac(S_c+T,1-theta)+T. $ <eq-sampling>
In particular this applies at every wet point passing the clearance test.] <thm-contour>
]
#proof[
*Step 1. Find the complex velocity.* In physical coordinates let $W=cal(Z)^(-1)$. The real part of $c(Z-W(Z))$ has trace $c(X-q)$, and its derivative is real at the bed since $cal(Z)'$ is real there. In deep water the potential stays bounded. By @lem-reflection it solves the prescribed problem uniquely. For an analytic potential the complex derivative is $partial_x phi-i partial_z phi$. Thus the exact derivative and the trial derivative are
$ V=c(1-frac(1,cal(Z)'(w))), quad
  tilde(V)=sum_k g_k (exp(-i k Z)+exp(-2k d+i k Z)), $
$ g_k=frac(k s_k,1+exp(-2k d)), quad Z=cal(Z)(w). $
Indeed a primitive of the trial term is $i g_k (exp(-i k Z)-exp(-2k d+i k Z))/k$. Its real part at $z=0$ is $s_k sin(k x)$, and at $z=-d$ its derivative is real. Drop all reflected terms in deep water. The modulus of the complex difference is the Euclidean velocity error.

*Step 2. Control a wider strip.* Regard $J(q)=V-tilde(V)$ at $w=q-i b$ as a periodic function of complex $q$. Put $y=op("Im")q$. The two weighted moduli in @eq-map must be estimated at the same $y$. Their sum
$ F_(c j)(y)=p_j exp(j y)+t_j exp(-j y) $
is convex because $F''_(c j)=j^2 F_(c j) gt.eq.slant 0$. Its maximum on $[-tau,tau]$ occurs at an endpoint. Since $t_j/p_j=exp(-2j(D_c-b)) lt.eq.slant 1$ at finite depth and $t_j=0$ in deep water,
$ F_(c j)(tau)-F_(c j)(-tau)=(p_j-t_j)(exp(j tau)-exp(-j tau)) gt.eq.slant 0. $
Thus the sum is at most $F_(c j)(tau)=A_j+B_j$. The reflected term need not be bounded by $B_j$ on its own. Applying the joint bound to each pair gives $|cal(Z)'-1| lt.eq.slant E$, hence $|cal(Z)'| gt.eq.slant 1-E>0$ and
$ |V| lt.eq.slant frac(c E,1-E), quad
  |op("Im")Z-(m-b)| lt.eq.slant tau+sum_j (A_j+B_j). $
The upper height $Z_+=m-b+tau+sum_j (A_j+B_j)$ also bounds $-2d-op("Im")Z$ at finite depth. Indeed $m-b=D_c-d-b gt.eq.slant -d$ gives $-2d-(m-b) lt.eq.slant m-b$. Each exponential in the trial therefore has modulus at most $exp(k Z_+)$. The difference is holomorphic on a neighbourhood of the closed band and
$ |J| lt.eq.slant M=frac(c E,1-E)+2sum_k |g_k|exp(k Z_+). $

*Step 3. Drop the Laurent tail.* The change $zeta=exp(i q)$ makes the strip an annulus. Shifting the Fourier integral to the lower edge for positive indices and the upper edge for negative ones gives $|hat(J)_j| lt.eq.slant M exp(-|j|tau)$ by periodic cancellation. For $P=sum_(|j| lt.eq.slant K)hat(J)_j exp(i j q)$ on real $q$,
$ |J-P| lt.eq.slant 2M sum_(j=K+1)^infinity exp(-j tau)
     =frac(2M exp(-(K+1)tau),1-exp(-tau))=:T. $
The nodes sample $J$ directly. At $q$ and $-q$, the two physical positions are $Z$ and $-overline(Z)$ and the derivatives of the map are conjugate. All coefficients are real, so $J(-q)=overline(J(q))$. The half grid including both endpoints suffices for $S_c$.

*Step 4. Fill the gaps.* Let $U=max_(q in RR) |P(q)|$. On the unit circle both $zeta^K P$ and $zeta^(-K)P$ have modulus at most $U$. The former is a polynomial in $zeta$, the latter a polynomial in $1/zeta$. Applying the maximum principle on the corresponding unit discs and dividing out the power gives
$ |P(q+i y)| lt.eq.slant U exp(K |y|). $
On a complex circle of radius $r$ about a real point, Cauchy's formula gives $|P''| lt.eq.slant 2 U exp(K r)/r^2$. Taking $r=2/K$ gives $|P''| lt.eq.slant U exp(2)K^2/2$.

For $U>0$ multiply $P$ by a constant of unit modulus making it real positive at a maximiser. Its real part there equals $U$ and is stationary. The nearest node lies within $pi/N$. Twice integrating the second derivative bound as in @lem-cell gives
$ U lt.eq.slant S_c+T+frac(1,2)(pi/N)^2 U exp(2)K^2/2
    = S_c+T+theta U. $
This also holds for $U=0$. Subtract $theta U$, divide by $1-theta>0$ and add $T$ once more to return from $P$ to $J$. This proves @eq-sampling on the contour.

*Step 5. Go deeper.* Below the contour the same harmonic error has zero normal derivative at the bed or bounded behaviour at infinite depth. The contour is a smooth periodic graph by @lem-metric. Apply @prop-gradient-maximum with this graph as upper boundary to obtain @eq-sampling throughout the lower region.
]

A small wave illustrates the different questions answered by the two routines.

```julia
using InternalWaveKinematics
Y = [1//100]
g = prepare(conformal_surface(Y, Inf, Inf, 0, 1), 256)
c = certify_1d(g, Harmonics([0,0], Y); σ=1)
a = strip_bound(c, 1//2)
r = contour_bound(Y, Inf, Inf, 0, 1, Y, 1//2;
                  depth=1, n=256, K=32)
@assert a < 1//10000 && r.clearance < 1 && r.bound < 1//4000
```

Here `a` bounds the speed error at conformal depth one half. The direct calculation gives a clearance below $0.504$ and a speed error below $0.000237$ for physical depth one. The same upper bound holds farther below the contour. A failed clearance test says that the chosen contour cannot establish the requested bound.
