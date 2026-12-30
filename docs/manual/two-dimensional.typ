// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= A crest between the nodes <two-dimensional>

A short-crested sea raises two questions. How high can the surface rise between samples? How much of the trace error can escape a rectangular Fourier band? Both questions have quantitative answers for a finite trial. The first uses stationarity at a crest. The second uses a separate estimate for each multiplication by elevation.

== Lengths and signed modes <sec-geometry>

Use the horizontal periods $2 pi ell_1$ and $2 pi ell_2$ with $ell_i>0$. As in the periodic expansion of #cite(<Nicholls2009>, form:"prose"), work with physical wavevectors. In this chapter $k=(m,n) in ZZ^2$ labels a mode. Its physical wavenumber is the scalar $kappa_k$. Define
$ xi_k=(m/ell_1,n/ell_2), quad kappa_k=|xi_k|, quad
  f(x)=op("Re") sum_k b_k exp(i xi_k dot x). $
The dictionary `Dict((1,1)=>1)` thus represents one cosine of amplitude one. No factor of two is implicit. Indeed the real field has coefficients $(b_k+overline(b_(-k)))/2$. The triangle inequality and $kappa_(-k)=kappa_k$ show that taking the real part cannot increase any absolute moment
$ M_j (f)=sum_k kappa_k^j |b_k|, quad j=0,1,2,3,4, quad 0^0=1. $
Here and below a moment may use any such representation, fixed before evaluation. All derivatives in this chapter act on horizontal position. Differentiating one exponential multiplies it by $i xi_k$ for the gradient, $-kappa_k^2$ for the Laplacian and $-xi_k xi_k^top$ for the Hessian. The last matrix has norm $kappa_k^2$ because it acts by $-kappa_k^2$ along $xi_k$ and vanishes across it. The zero mode contributes only to the value. Summation gives
$ |f| lt.eq.slant M_0 (f), quad |nabla f| lt.eq.slant M_1 (f), quad
  max(|Delta f|,norm(nabla^2 f)_2) lt.eq.slant M_2 (f). $

The call `geometry(eta, scale, depth, Q)` takes `scale` equal to $(ell_1,ell_2)$, `depth` equal to $d$, and grid counts `Q` denoted by $(N_1,N_2)$ here. This leaves $Q$ for a bound on $|Delta eta|$. Write $mu_j=M_j (eta)$ for the surface moments and put $bold(mu)=(mu_0,mu_1,mu_2)$, $S=mu_1$ and $Q=mu_2$. The squared distance to a nearest node is at most $h^2=sum_(i=1)^2 (pi ell_i/N_i)^2$, since each coordinate changes by at most half a spacing.

#lemma[If $x_*$ maximises $f$ and $y$ is a nearest node, then
$ 0 lt.eq.slant f(x_*)-f(y) lt.eq.slant frac(h^2 M_2 (f),2). $
The same upper estimate holds for the maximum of $|f|$ relative to $|f(y)|$.] <lem-cell>
#proof[
*Step 1.* Lift the short segment to the plane and write $v=y-x_*$. Periodicity makes every maximum stationary even at a seam. Twice integrating $g(t)=f(x_*+t v)$, with $g'(0)=0$, gives
$ f(y)-f(x_*)=integral_0^1 (1-t) v^top nabla^2 f(x_*+t v)v dif t. $
The absolute value is at most $M_2 (f)|v|^2 integral_0^1 (1-t) dif t=M_2 (f)|v|^2/2$. Maximality gives the sign.

*Step 2.* For an absolute maximum choose the sign of $f$ so that its value there is nonnegative. The signed value at $y$ is at most $|f(y)|$. If the maximum is zero, the whole field vanishes.
]

With upper and lower endpoints taken outwards at the nodes $y$, @lem-cell applied to $eta$ and $-eta$ gives
$ Z_"max"=min(mu_0,max_y |eta(y)|+frac(h^2 mu_2,2)), quad |eta| lt.eq.slant Z_"max", $
$ H_"min" gt.eq.slant d+min_y eta(y)-frac(h^2 mu_2,2). $
At finite depth the last lower bound must be positive. A finer grid can settle an inconclusive thickness test. In deep water the thickness is infinite.

== Multiplication without aliasing <sec-horner>

Use `certify_2d(g, psi, field; band, degree)` with the trial coefficients $b_k$ on $z=0$. Let $B_i$ be the two half-widths of the retained band and $E_i$ those of the elevation. The prescribed trace must lie in the band. In each direction require
$ N_i > 2(B_i+E_i). $ <eq-no-alias>
A product of the current band and the elevation has indices between $-(B_i+E_i)$ and $B_i+E_i$. Indeed exponents add under multiplication. For any integer difference $l$, the average of $exp(2 pi i l a/N_i)$ over $a=0,...,N_i-1$ is one for multiples of $N_i$. Otherwise its ratio $w$ differs from one and its sum is $(1-w^(N_i))/(1-w)=0$. The product of the two averages therefore isolates each coefficient. The strict test @eq-no-alias prevents the two opposite ends from coinciding. Only after this full convolution may one project onto the working band.

A single product shows why the test is strict. Take $B_1=2$, $E_1=1$ with no dependence on the transverse coordinate. Multiplication gives
$ sin(2x)cos x=1/2 sin x+1/2 sin(3x). $
With six nodes $x=2 pi j/6$ the last sine vanishes at every node, yet its derivative reaches $3/2$. The loss must be counted even when that mode will be discarded.

#figure(
  box(width:144mm,height:44mm)[
    #set text(size:10pt)
    #let wine = rgb("8E2A3F")
    #let teal = rgb("007F86")
    #let left-label(y,body) = place(top+left,dx:0mm,dy:y - 1.7mm,body)
    #left-label(4mm,[Product index])
    #left-label(20mm,[Slot for $N_1=6$])
    #left-label(36mm,[Slot for $N_1=7$])
    #for row in range(3) {
      let y = 4mm + row*16mm
      for j in range(7) {
        let k = j - 3
        let x = 40mm + j*16mm
        let v = if row == 0 {k} else {calc.rem(k + 5 + row,5 + row)}
        let outer = calc.abs(k)==3
        let col = if not outer {navy} else if row == 2 {teal} else {wine}
        let swatch = if row == 1 and outer {(paint:col,dash:"dashed",thickness:0.9pt)} else {0.75pt+col}
        place(top+left,dx:x - 5mm,dy:y - 3.5mm,
          rect(width:10mm,height:7mm,stroke:swatch,inset:0pt,align(center+horizon,text(fill:col,str(v)))))
        if row < 2 {place(top+left,line(start:(x,y + 3.5mm),end:(x,y + 12.5mm),stroke:0.4pt+rgb("C7CDD4")))}
      }
    }
  ],
  caption:[The two outer frequencies share slot three on six nodes. Their opposite imaginary coefficients cancel. Seven nodes separate all seven indices, so the discarded pair contributes its full absolute moments. The slots are numbered from zero.],
) <fig-slots>

For $kappa=kappa_k$, the vertical factor normalised at zero has the entire expansion
$ C_k (z)=sum_(j=0)^infinity t_(k j) (kappa z)^j/j!, quad
  t_(k j)=cases(1 & quad "even degree or deep water", tanh(kappa d) & quad "odd degree at finite depth"). $
Indeed $cosh(kappa(d+z))/cosh(kappa d)=cosh(kappa z)+tanh(kappa d)sinh(kappa z)$, and the deep factor is $exp(kappa z)$. The constant mode is one. Let $F_j$ have in-band coefficients $b_k t_(k j) kappa^j/j!$. Beginning with $F_p$ for integer degree $p gt.eq.slant 2$, replace the current field by $eta$ times that field plus $F_j$ for descending $j=p-1,...,0$. After step $j$ the unprojected polynomial would be $sum_(l=j)^p eta^(l-j) F_l$, by multiplying the previous sum by $eta$ and adding its new constant. The final subtraction of $psi$ gives the sign opposite to @eq-residual. All three norms are unchanged by that sign.

== Where the remainder goes <sec-losses>

#proposition[Let $P$ denote the computed polynomial after subtraction. The componentwise sum $L$ of `dropped`, `trunc`, `far` and `extra` bounds respectively the absolute value, gradient length and absolute Laplacian of $r+P$ over the entire cell.] <prop-losses>
#proof[
*Step 1. Multiplication.* For triples of moment bounds $a$ and $b$ define
$ cal(P)(a,b)=(a_0 b_0, a_1 b_0+a_0 b_1, a_2 b_0+2a_1 b_1+a_0 b_2). $
The product coefficient at index $l$ sums pairs with $k+k'=l$. For each pair the frequency satisfies $kappa_l lt.eq.slant kappa_k+kappa_(k')$. Raise this inequality to powers zero, one and two, multiply by the two coefficient moduli and sum over all pairs. Expanding the square gives precisely the three entries above.

*Step 2. Projection.* At each product let $u$ consist of the rejected coefficients and the differences between retained coefficient balls and their stored midpoints. Let $J$ bound its three absolute moments. A previous error $v$ becomes $eta v+u$, up to the common choice of sign. Addition of $F_j$ changes neither difference. Thus, beginning at $l=(0,0,0)$, the recurrence
$ l arrow.l cal(P)(bold(mu),l)+J $
bounds the accumulated loss `dropped` by induction. An enclosure kept as a ball already covers its own uncertainty. A midpoint replaces that ball only after its missing part has entered $J$.

*Step 3. Taylor tail.* The product estimate with $j$ elevation factors gives, for $j gt.eq.slant 2$,
$ M_0 (eta^j) &lt.eq.slant mu_0^j, \
 M_1 (eta^j) &lt.eq.slant j mu_1 mu_0^(j-1), \
 M_2 (eta^j) &lt.eq.slant j mu_2 mu_0^(j-1)+j(j-1)mu_1^2 mu_0^(j-2). $
In the square of the sum of $j$ frequencies there are $j$ diagonal terms and $j(j-1)$ ordered unequal pairs. This gives the last line. Multiplying by one exponential of frequency $kappa$ changes the three upper bounds $a$ to
$ (a_0,kappa a_0+a_1,kappa^2 a_0+2 kappa a_1+a_2). $
Put $t=kappa mu_0$, $v=kappa mu_1$ and $T_n=exp(t)t^n/n!$. For $t gt.eq.slant 0$,
$ sum_(j=n)^infinity t^j/j!
  = t^n sum_(l=0)^infinity t^l/(n+l)!
  lt.eq.slant t^n/n! sum_(l=0)^infinity t^l/l! = T_n, $
since $(n+l)!/(n!l!)$ counts subsets and is at least one. Use $|t_(k j)| lt.eq.slant 1$ and multiply the shifted bounds by $|b_k| kappa^j/j!$. The factors $j / j! = 1 / (j-1)!$ and $j (j - 1) / j! = 1 / (j-2)!$ lower the starting indices of the sums over $j>p$. Each in-band mode contributes to `trunc` at most
$ |b_k| vec(T_(p+1), kappa T_(p+1)+v T_p,
  kappa^2 T_(p+1)+(2 kappa v+kappa mu_2)T_p+v^2 T_(p-1)). $

*Step 4. Excluded modes.* At finite depth write $C_k (z)=(exp(kappa z)+w exp(-kappa z))/(1+w)$ with $w=exp(-2 kappa d)$. In deep water take $w=0$. The nonnegative weights sum to one, so $|C_k^((j)) (eta)| lt.eq.slant kappa^j exp(kappa Z_"max")$ for $j=0,1,2$. For $V=exp(i xi_k dot x) C_k (eta)$ the chain rule gives, with all vertical factors evaluated at $eta$,
$ exp(-i xi_k dot x)nabla V &= i xi_k C_k+C'_k nabla eta, \
 exp(-i xi_k dot x)Delta V &= -kappa^2 C_k+2 i (xi_k dot nabla eta) C'_k \
 &quad + |nabla eta|^2 C''_k+Delta eta thin C'_k. $
Bound the scalar product by $kappa S$ and the last Laplacian by $Q$. The first three terms of the second line cost $kappa^2(1+2S+S^2)exp(kappa Z_"max")$. Thus each excluded mode contributes to `far` at most
$ |b_k| exp(kappa Z_"max") (1,W,W^2+kappa Q), quad W=kappa(1+S). $

*Step 5. Inclusion.* The three contributions account for disjoint operations on the trace. Sum them by the triangle inequality and add any independent nonnegative uncertainty `extra` in the same order. Each Fourier moment bounds its corresponding derivative norm by the initial estimates. The last component need only control the Laplacian. Use outward real and complex balls at every stage, including the transforms, as in the enclosure arithmetic of #cite(<Rump2010>, form:"prose") and #cite(<Johansson2017>, form:"prose"). Each operation encloses all values of its arguments, so induction through the finite sequence preserves inclusion.
]

== Covering the largest slope <sec-frozen>

The positive integer `density` multiplies each grid count for the final cover. It has no effect on @eq-no-alias. Recompute $h$ with those counts. Write $P_j=M_j (P)$, and use lower nodal endpoints for the first maximum below and upper endpoints for the second. From @lem-cell and @prop-losses,
$ R_"low" &= max(0,max_y |P(y)|-L_0), \
 R &= min(P_0,max_y |P(y)|+frac(h^2 P_2,2))+L_0. $
Indeed every sampled value minus the error is a lower bound on the global maximum of $|r|$. Adding the same error to either upper bound for $|P|$ bounds that maximum from above. The initial derivative bounds are $D_1=P_1+L_1$ and $D_2=P_2+L_2$.

#proposition[For `density` at least two the following smaller bounds are also available, with the old bounds retained whenever smaller.
$ D_1 &= min(P_1,max_y |nabla P(y)|+frac(h^2 P_3,2))+L_1, \
  D_2 &= min(P_2,max_y |Delta P(y)|+frac(h^2 P_4,2))+L_2. $] <prop-frozen>
#proof[
*Step 1.* If the largest gradient length is zero there is nothing to add to $L_1$. Otherwise take a maximiser $x_*$ and freeze $v=nabla P(x_*)/|nabla P(x_*)|$. The scalar function $f(x)=v dot nabla P(x)$ obeys
$ f(x) lt.eq.slant |nabla P(x)| lt.eq.slant |nabla P(x_*)|=f(x_*). $
Its Fourier multiplier has modulus $|v dot xi_k| lt.eq.slant kappa_k$. Hence $M_2 (f) lt.eq.slant P_3$. Apply @lem-cell to $f$ and bound $f(y)$ by the nodal gradient length. This avoids differentiating the norm near a zero.

*Step 2.* The multiplier of $Delta P$ has modulus $kappa_k^2$, whence $M_2 (Delta P)=P_4$ for the same representation. Apply the absolute version of @lem-cell. Finally add the two derivative losses from @prop-losses.
]

The collar of @lem-collar uses $D=2R$, $A=D_2$ and the verified thickness. At a wet point of depth $s>0$, `atdepth` takes the smaller of the resulting `graph` bound and $3R sqrt(1+S^2)/(2s)$ by @thm-ball and @lem-ball-radius. At the surface only the first bound remains.

== Following the crest through subdivision <sec-crest>

The call `crest_enclosure(g; levels=7)` starts with rectangles centred at every node. The largest lower endpoint at any centre visited is a lower bound on the global maximum. If a rectangle with centre $y$ and half-widths $a_1,a_2$ contains a global maximiser, @lem-cell bounds its value by
$ op("upper")(eta(y)) + frac((a_1^2+a_2^2)mu_2,2). $
The proof uses the actual segment to $y$, which need not end at the nearest grid node. The estimate concerns a stationary maximiser. An arbitrary point in that rectangle need not obey it.

Discard a rectangle only if its upper bound is strictly below the best lower endpoint. Thus every global maximiser remains covered, including ties. Halve each half-width and move the centre by the new half-width independently in either direction on each axis. These four children cover the parent, and the padding falls by a factor of four. Induction preserves the cover. The largest surviving upper bound and the best lower endpoint give `high` and `low`. A single enclosing rectangle covers all survivors modulo the periods and may cross a seam. When $mu_2=0$ every nonconstant coefficient vanishes and the whole cell is retained. The option `refinement` applies the absolute version to $P$ before adding and subtracting $L_0$.

For a hand check, take periods $2 pi$, depth one and
$ eta(x,y)=frac(cos x,32)+frac(cos y,64)+frac(cos(x+y),128). $
The zero phases agree at the origin. Since each cosine is at most one, the crest is exactly $7/128$. The second moment is $1/32+1/64+2/128=1/16$. The following calculation also checks a trial whose last mode lies outside the chosen band.

```julia
using InternalWaveKinematics
eta = Dict((1,0)=>1//32, (0,1)=>1//64, (1,1)=>1//128)
g = geometry(eta, (1,1), 1, (16,16))
q = crest_enclosure(g; levels=3)
@assert q.low <= 7//128 <= q.high
@assert q.xlo <= 0 <= q.xhi && q.ylo <= 0 <= q.yhi
psi = Dict((1,1)=>1)
trial = Dict((1,1)=>1, (3,0)=>1//1000)
c = certify_2d(g, psi, trial; band=(2,2), degree=6,
               density=2, refinement=2)
@assert c.Rlow <= c.R && c.far[1] > 0
```

At the crest the absolute trace error is
$ frac(cosh(135 sqrt(2)/128),cosh(sqrt(2)))-1+frac(cosh(405/128),1000 cosh(3)) approx 0.07294577. $
The returned upper bound is about $0.07294658$. The closeness here has a physical reason. At this crest the added mode and the change in the retained mode have the same sign.
