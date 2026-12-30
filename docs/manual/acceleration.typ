// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Acceleration and pressure below the wave <acceleration>

Two probes can measure identical velocities while the water around them accelerates differently. A particle moves through a spatially varying field. Even in a steady flow the derivative of that field along its trajectory can be large. We need one more spatial derivative of the potential and a separate estimate for its time derivative.

#model("iwk-hessian-kinematics")

== Why a directional derivative suffices

Put $H_e=nabla^2 e$. The matrix is real and symmetric. In orthonormal principal axes its eigenvalues are $lambda_i$. For a unit vector $v$,
$ |v^top H_e v|=abs(sum_i lambda_i v_i^2)
   lt.eq.slant max_i |lambda_i| sum_i v_i^2=max_i |lambda_i|, $
$ |H_e v|^2=sum_i lambda_i^2 v_i^2 lt.eq.slant max_i lambda_i^2. $
A unit eigenvector for the largest absolute eigenvalue gives equality in both. Thus $norm(H_e)_2=max_(|v|=1) |partial_v^2 e|$. In the plane harmonicity gives $e_(z z)=-e_(x x)$. Squaring the resulting matrix gives $(e_(x x)^2+e_(x z)^2)I$, so its norm is the square root of that scalar.

#theorem[For a real harmonic error bounded by $R$ on an open ball of radius $rho$ centred at $P$, write $C_n^((2))$ for the sharp Hessian constant in spatial dimension $n$. The centre estimate is
$ norm(nabla^2 e(P))_2 lt.eq.slant frac(C_n^((2)) R,rho^2), quad C_n^((2))=cases(
   8/pi & quad "in two spatial dimensions",
   20/(3 sqrt(3)) & quad "in three spatial dimensions".) $
Sharpness concerns the class of bounded harmonic functions on a ball.] <thm-hessian>
#proof[
*Step 1. Work inside the ball.* Fix $0<r_0<rho$ and a unit direction $v$. On the smaller closed ball the error is smooth. The Poisson representation in #cite(<Axler2001>, form:"prose"), chapter 1, pp. 10–12, applies with continuous boundary values $f(xi)=e(P+r_0 xi)$. Use the dimensionless displacement $t$ in $P+r_0 t v$. The identity $partial_t^2 e(P+r_0 t v)=r_0^2 partial_v^2 e(P+r_0 t v)$ divides the kernel derivative by $r_0^2$ in physical units. For $|t| lt.eq.slant 1/2$ the distance to the unit sphere is at least $1/2$. The kernels and their first two derivatives are then bounded uniformly in $xi$, so integration commutes with both derivatives.

*Step 2. Differentiate the Schwarz integral in the plane.* Rotate the first axis to $v$ and put $a=exp(-i theta)$. The real part of $((1+t a)/(1-t a))$ is $(1-t^2)/(1-2t cos theta+t^2)$, by multiplication by $1-t overline(a)$. Thus the real part of the Schwarz integral equals the Poisson integral. Differentiation gives
$ dif/(dif t) (frac(1+t a,1-t a))=frac(a(1-t a)+a(1+t a),(1-t a)^2)
   =frac(2a,(1-t a)^2), $
$ dif^2/(dif t^2) (frac(1+t a,1-t a))=frac(4a^2,(1-t a)^3). $
At zero the real part is $4 cos(2 theta)$. With $xi(theta)=(cos theta,sin theta)$ in these axes,
$ partial_v^2 e(P)=frac(4,2pi r_0^2) integral_0^(2pi) f(xi(theta)) cos(2 theta) dif theta. $
The substitution $u=2 theta$ gives $integral_0^(2pi) |cos(2 theta)| dif theta=1/2 integral_0^(4pi) |cos u| dif u=4$, since each of eight quarter periods integrates to one. Taking absolute values gives $4 dot 4R/(2pi r_0^2)=8R/(pi r_0^2)$.

*Step 3. Differentiate the spatial kernel.* In three dimensions set $mu=xi dot v$, $D=1-2mu t+t^2$ and $F=D^(-3/2)$. The Poisson density with respect to unit sphere area is $P_t=(1-t^2) F/(4pi)$. From $D'=2(t-mu)$ we get
$ F'=-3(t-mu)D^(-5/2), quad
  F''=-3D^(-5/2)+15(t-mu)^2 D^(-7/2). $
The product rule therefore gives
$ 4pi P''_t=-2F-4t F'+(1-t^2)F'', quad
   4pi P''_0=-2-3+15mu^2=15mu^2-5. $
Restoring the radius gives the physical second derivative kernel $(15(xi dot v)^2-5)/(4pi r_0^2)$. The term $-2$ from the numerator is essential. The resulting density has zero integral, as it must for constant data.

*Step 4. Integrate the absolute value.* In polar coordinates about $v$ the area element is $sin theta dif theta dif alpha$. Integration in azimuth contributes $2pi$ and $mu=cos theta$ gives $dif mu=-sin theta dif theta$. Evenness cancels the remaining factor of two. Hence
$ |partial_v^2 e(P)| lt.eq.slant R/(2 r_0^2) integral_(-1)^1 |15mu^2-5| dif mu
  =R/r_0^2 integral_0^1 |15mu^2-5| dif mu. $
Write $a=1/sqrt(3)$. The polynomial changes sign at $a$ and has primitive $5(mu^3-mu)$, zero at both endpoints. Its absolute integral is
$ 5(a-a^3)+5(a-a^3)=10 a(1-1/3)=20/(3 sqrt(3)). $
Take the supremum over directions and let $r_0$ increase to $rho$ in both estimates.

*Step 5. Attain both bounds.* On the sphere of the original ball take boundary data $R op("sgn")(cos(2 theta))$ in the plane or $R op("sgn")(3mu^2-1)$ in space. Their Poisson integrals are harmonic since one can differentiate the harmonic kernel on each compact interior ball. Positivity and unit integral of the kernel give modulus at most $R$. Differentiation at the centre is valid for these bounded data by the same uniform bounds. The sign now turns each directional integrand into its absolute value almost everywhere, attaining the claimed constant. If continuous data are required, replace $op("sgn")(y)$ by $y/sqrt(y^2+epsilon^2)$. Dominated convergence gives the same supremum.
]

The radius in @eq-ball-radius gives `hessian_bound_1d` and `hessian_bound_2d`. A physical depth $s$ supplies $1/rho^2=(1+S^2)/s^2$ for the guaranteed ball. The estimate becomes infinite at the surface. A bound on surface velocity alone cannot remove this loss of two powers of length.

== Combining two residuals <sec-rate-residual>

The distinction matters when comparing a prediction with an instrument. The local accelerations computed by #cite(<Benoit2024>, form:"prose"), p. 3, are Eulerian. The time histories in #cite(<Zhang2024i>, form:"prose"), p. 3, compare velocity and acceleration at fixed stations. A crest-conditioned velocity profile, as in #cite(<AlKhalili2026>, form:"prose"), p. 4, supplies a different observable. The following estimate concerns a particle passing through the probe position.

Take a second harmonic trial $tilde(chi)$ for the Eulerian potential rate on the very same domain. The quantity $R_chi$ must bound the absolute error of its trace in the chosen gauge. A surface speed computed from the trial may have an error of its own. For instance if $|bold(u)-tilde(bold(u))| lt.eq.slant b$ on the surface, the identity
$ (|bold(u)|^2-|tilde(bold(u))|^2)/2
  =tilde(bold(u)) dot bold(h)+frac(abs(bold(h))^2,2), quad
  bold(h)=bold(u)-tilde(bold(u)) $
bounds the omitted trace contribution by $(|tilde(bold(u))|+b/2)b$. Add this allowance to the absolute mismatch computed with the trial speed. To use a collar for the rate, enclose the first and second trace derivatives too. With just $R_chi$ use the interior ball estimate for its gradient.

#proposition[Suppose the potential and rate residuals give bounds $epsilon_u,epsilon_H,epsilon_t,R_chi$ on the errors in velocity, its spatial gradient, its Eulerian derivative and the rate potential. Let $U$ bound the trial speed and $G$ bound the trial velocity-gradient norm. The material acceleration and pressure errors are at most
$ epsilon_a=epsilon_t+G epsilon_u+U epsilon_H+epsilon_H epsilon_u, $
$ epsilon_p=rho_w (R_chi+(U+epsilon_u/2)epsilon_u). $] <prop-kinematics>
#proof[
*Step 1. Separate convection.* Put $J=nabla bold(u)$, $tilde(J)=nabla tilde(bold(u))$ and $K=J-tilde(J)$. At the same wet point, @eq-acceleration gives
$ bold(a)-tilde(bold(a)) & =nabla(chi-tilde(chi))+
  (tilde(J)+K)(tilde(bold(u))+bold(h))-tilde(J)tilde(bold(u)) \
 & =nabla(chi-tilde(chi))+tilde(J) bold(h)+
    K tilde(bold(u))+K bold(h). $
The triangle inequality and $|A v| lt.eq.slant norm(A)_2 |v|$ bound the four terms respectively by $epsilon_t$, $G epsilon_u$, $epsilon_H U$ and $epsilon_H epsilon_u$. Dropping the last product can underestimate the error even when the trial is zero.

*Step 2. Keep the pressure gauge.* Subtract @eq-pressure for the two fields. Expanding the square as on the surface gives
$ (p_"dyn"-tilde(p)_"dyn")/rho_w
    =-(chi-tilde(chi))-tilde(bold(u)) dot bold(h)-frac(abs(bold(h))^2,2). $
The maximum principle bounds the first term by $R_chi$. The scalar product has modulus at most $U epsilon_u$ by Cauchy–Schwarz. The remaining term is bounded by $epsilon_u^2/2$. Addition and multiplication by positive $rho_w$ give the second estimate.
]

Use `certify_kinematics_1d` or `certify_kinematics_2d` with the two corresponding trials. The returned `pressure_bound` includes the density. A unit density gives the error per unit mass. A change of rate gauge by a constant leaves both accelerations unchanged and shifts pressure by minus that constant times the density.

For one horizontal period $L eq.not 2pi$, the convention of `certify_field` leaves $phi$ unchanged. Divide both the trace and the trial for $chi$ by $k_0^2$, where $k_0=2pi/L$, before calling `certify_kinematics_1d`. The factors for returning to physical units depend on the convention for the potential, as shown in @sec-period-scales. Two horizontal periods enter `certify_kinematics_2d` in physical units.
