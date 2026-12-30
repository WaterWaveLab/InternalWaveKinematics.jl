# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    contour_bound(Y, h, D, m, c, s, b; depth=7//8, n=4096, K=416)

Bound the velocity error on and below a horizontal conformal contour at
strip depth `b` in the travelling wave map of
[Clamond and Dutykh (2018)](@cite:Clamond2018b). The physical and
conformal periods are `2π`. All lengths use the unit `L/(2π)`.
Supply positive elevation cosines `Y`, physical and strip depths `h, D`,
deep-water mean `m` (replaced by `D − h` at finite depth), positive
speed `c` and trial potential sines `s` on `z = 0`.

The field `clearance` bounds the distance needed below the local graph
to be under the contour. The estimate uses `n` equispaced nodes and
a Laurent tail beyond degree `K`. The returned `bound` is an outward
Arb upper endpoint at `setprecision(Arb, bits)`. Use [`upper_bound`](@ref)
to print a decimal. Invalid modes, incompatible depths, odd node count,
insufficient target depth or failure to verify the map or sampling
inequalities raise `ArgumentError`. Only wet points are covered.

```jldoctest
julia> using InternalWaveKinematics

julia> r = contour_bound([1 // 100], Inf, Inf, 0, 1, [0], 1 // 2; n=1024, K=80);

julia> r.clearance < 7 // 8 && r.bound < 0.007
true
```
"""
function contour_bound(Y,h,D,m,c,s,b; depth=7//8, n::Int=4096, K::Int=416)
    Y,s = Arb[_to_arb(y) for y in Y], Arb[_to_arb(v) for v in s]
    h,D,m,c,b = _to_arb.((h,D,m,c,b))
    deep = isinf(D)
    deep == isinf(h) && h > 0 && D > b > 0 && c > 0 && isfinite(c) ||
        throw(ArgumentError("inconsistent map or contour parameters (got h=$h, D=$D, b=$b, c=$c; require h>0, 0<b<D, c>0, and isinf(h)==isinf(D))"))
    n > 0 && iseven(n) && K > 0 || throw(ArgumentError("contour_bound requires even n > 0 and K > 0 (got n=$n, K=$K)"))
    !isempty(Y) && all(y->isfinite(y) && y>0,Y) && all(isfinite,s) ||
        throw(ArgumentError("contour_bound requires nonempty positive finite elevation modes Y and finite trial coefficients s"))
    !deep && (m=D-h)
    isfinite(m) && isfinite(depth) || throw(ArgumentError("mean and target depth must be finite"))
    j=collect(eachindex(Y))
    a=deep ? Y : Y ./ (-expm1.(-2D .*j))
    # Positivity of the horizontal derivative via triangular Fourier sums.
    r=deep ? zero.(Y) : exp.(-2D.*j)
    d=vcat(j.*a.*(1 .+ r),Arb(0),Arb(0))
    minX=1-d[1]+d[2]/2
    for k in j
        minX+=min(Arb(0),d[k]-2d[k+1]+d[k+2])*(k+1)^2/2
    end
    minX > 0 || throw(ArgumentError("cannot prove a positive horizontal map derivative"))
    τ=b/2
    p=a.*exp.(-j.*b)
    t=deep ? zero.(Y) : a.*exp.(j.*(-2D+b))
    δ=sum(j.*(p.+t))
    δ < 1 || throw(ArgumentError("unresolved contour slope, increase b"))
    gap=b+sum(Y.-p.+t)/sqrt(1-δ^2)
    gap <= _to_arb(depth) || throw(ArgumentError("contour clearance $(_hi(gap)) exceeds requested target depth=$depth (increase depth or reduce strip depth b=$b)"))
    A=a.*exp.(-j.*(b-τ))
    T=deep ? zero.(Y) : a.*exp.(j.*(-2D+b-τ))
    E=sum(j.*(A.+T))
    E < 1 || throw(ArgumentError("unresolved map on the wider strip, increase b"))
    top=m-b+τ+sum(A.+T)
    g=[k*s[k]/(deep ? 1 : 1+exp(-2k*h)) for k=1:length(s)]
    M=c*E/(1-E)+2sum((abs(g[k])*exp(k*top) for k in eachindex(g)); init=Arb(0))
    tail=2M*exp(-(K+1)*τ)/(-expm1(-τ))
    # Evaluate the two Laurent polynomials on the full interior circle.
    z=AcbVector(n)
    u=AcbVector(n)
    for k in j
        i1=mod(k,n)+1
        i2=mod(-k,n)+1
        z[i1]=z[i1]+p[k]
        z[i2]=z[i2]-t[k]
        u[i1]=u[i1]+k*p[k]
        u[i2]=u[i2]+k*t[k]
    end
    x=Arblib.dft!(AcbVector(n),z)
    y=Arblib.dft!(AcbVector(n),u)
    S=Arb(0)
    field=AcbPoly(ArbPoly(vcat(Arb(0),g)))
    for l in 0:n÷2
        Z=2Arb(π)*l/n+im*(m-b+x[l+1])
        coef=field(exp(-im*Z))
        deep || (coef+=field(exp(-2h+im*Z)))
        err=c*y[l+1]/(1+y[l+1])-coef
        S=max(S,abs(err))
    end
    ρ=(exp(Arb(1))*Arb(π)*K/(2n))^2
    ρ < 1 || throw(ArgumentError("too few contour nodes for K=$K, increase n"))
    value=(S+tail)/(1-ρ)+tail
    (;m1=_lo(minX),delta=_hi(δ),clearance=_hi(gap),wide_delta=_hi(E),
      majorant=_hi(M),tail=_hi(tail),nodal=_hi(S),bound=_hi(value),n,K)
end
