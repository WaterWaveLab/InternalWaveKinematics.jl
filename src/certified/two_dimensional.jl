# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ModeKey

A pair of signed integer indices `(mx,my)` for the harmonics of a
rectangular torus with periods `2π .* scale`. Each index is exact,
independent of `setprecision(Arb, bits)`. The physical wavevector
is `(mx/scale[1], my/scale[2])`. See the Fourier convention in
[Nicholls and Shen (2009)](@cite:Nicholls2009). Conversion to a key
requires two entries representable by `Int`.

```jldoctest
julia> using InternalWaveKinematics

julia> (-2, 3) isa ModeKey
true
```
"""
const ModeKey = Tuple{Int,Int}
const Triple = NTuple{3,Arb}
zero3() = (Arb(0),Arb(0),Arb(0))

"""
    arbspectrum(a)

Convert a dictionary of signed [`ModeKey`](@ref) pairs to complex
balls, dropping exact zeros. The real part of the Fourier sum gives
the field on periods `2π .* scale`. No extra factor of two is used.
Choose `setprecision(Arb, bits)` for the outward enclosures of
[Johansson (2017)](@cite:Johansson2017). Invalid indices or nonfinite
coefficients raise `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> a = arbspectrum(Dict((1, -1) => 1 // 2, (0, 0) => 0));

julia> length(a) == 1 && real(a[(1, -1)]) == 1 // 2
true
```
"""
function arbspectrum(a)
    result = Dict{ModeKey,Acb}()
    for (k, v) in a
        k isa Tuple{Integer,Integer} && all(i -> typemin(Int) < i <= typemax(Int), k) ||
            throw(ArgumentError("invalid signed Fourier mode $k"))
        b = _to_acb(v)
        isfinite(b) || throw(ArgumentError("nonfinite coefficient for mode $k"))
        iszero(b) || (result[k] = b)
    end
    result
end

waveindex(i,n) = i-1 <= n÷2 ? i-1 : i-1-n
frequency(k,scale) = hypot(Arb(k[1])/scale[1],Arb(k[2])/scale[2])
addmode!(a,k,v) = (a[k] = get(a,k,zero(v)) + v)
slot(k,Q) = mod(k[1],Q[1])+1 + Q[1]*mod(k[2],Q[2])
inband(k,B) = abs(k[1]) <= B[1] && abs(k[2]) <= B[2]

# The transform library uses a negative exponent. Synthesis deposits at -k.
function transform(a,Q)
    Arblib.dft_prod!(AcbVector(length(a)),a,Int[Q[2],Q[1]],2)
end

function nodes(a,Q)
    # Reject an overflowing node count before handing the tensor sizes to FLINT.
    v = AcbVector(Int(widemul(Q...)))
    for (k,b) in a
        index = slot((-k[1],-k[2]),Q)
        v[index] = v[index] + b
    end
    t = transform(v,Q)
    [real(t[i]) for i in 1:length(t)]
end

function moments(a,scale)
    m = zero3()
    for (k,b) in a
        κ = frequency(k,scale)
        w = _magbound(b)
        m = (m[1]+w,m[2]+κ*w,m[3]+κ^2*w)
    end
    _hi.(m)
end

# The real part of a Fourier sum has coefficient (aₖ + conj(a₋ₖ))/2.
# Form both partners together so a purely imaginary sum cannot inflate
# the variation bounds or trigger refinement of a flat surface.
function _real_spectrum(a)
    result = Dict{ModeKey,Acb}()
    for (k, v) in a
        haskey(result, k) && continue
        opposite = (-k[1], -k[2])
        if k == opposite
            iszero(real(v)) || (result[k] = Acb(real(v)))
        else
            b = (v + conj(get(a, opposite, Acb(0)))) / 2
            iszero(b) && continue
            result[k], result[opposite] = b, conj(b)
        end
    end
    result
end

"""
    geometry(eta, scale, depth, Q) → Geometry

Store the verified graph on periods `2π .* scale`, its nominal depth,
physical Fourier moments, absolute height bound, lower bound on water
thickness and nodal cover. Construct it with [`geometry`](@ref).
Treat the arrays and spectra as read-only. The bounds include roundoff
at `setprecision(Arb, bits)` using [Johansson (2017)](@cite:Johansson2017).
The constructor rejects invalid parameters or unresolved water thickness.

```jldoctest
julia> using InternalWaveKinematics

julia> geometry(Dict(), (1, 2), 3, (8, 8)) isa Geometry
true
```
"""
struct Geometry
    scale::NTuple{2,Arb}       # periods 2π times these lengths
    depth::Arb
    eta::Dict{ModeKey,Acb}
    norms::Triple
    zabs::Arb
    minwet::Arb
    Q::NTuple{2,Int}
    samples::Vector{Arb}
end

"""
    geometry(eta, scale, depth, Q)

Enclose a doubly periodic free surface over a flat bed at `−depth`
or deep water for `depth = Inf`. Use the real part of the signed
Fourier sum `eta` with periods `2π .* scale` in physical units.
The stored spectrum combines opposite modes into conjugate pairs
before the elevation and its derivative bounds are evaluated.
The grid `Q = (Qx,Qy)` covers the cell. At an extremum the gradient
vanishes, so the second absolute Fourier moment times half the squared
cell radius bounds the difference from the nearest node. This certifies
`zabs` and `minwet`. The moments in `norms` also bound slope and
absolute Laplacian. Use `setprecision(Arb, bits)` for the outward
balls of [Johansson (2017)](@cite:Johansson2017). Invalid grid, scale,
depth or unresolved thickness raises `ErrorException`. Invalid Fourier
data raise `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict((1, 0)=>1 // 4), (1, 2), 1, (16, 16));

julia> g.minwet > 0 && g.zabs <= 1 // 4
true
```
"""
function geometry(eta,scale,depth,Q)
    length(scale) == 2 && length(Q) == 2 || error("geometry needs two periods and grid sizes")
    scale = (_to_arb(scale[1]),_to_arb(scale[2]))
    depth = _to_arb(depth)
    all(s -> isfinite(s) && s > 0, scale) && depth > 0 ||
        error("expected positive finite scales and positive depth, got $scale and $depth")
    all(n -> n isa Integer && 1 < n <= typemax(Int), Q) ||
        error("product grid sizes must be integers greater than one, got $Q")
    Q = (Int(Q[1]), Int(Q[2]))
    a = _real_spectrum(arbspectrum(eta))
    geom = moments(a,scale)
    s = nodes(a,Q)
    d2 = sum((Arb(π)*scale[i]/Q[i])^2 for i in 1:2)
    padding = geom[3]*d2/2
    zabs = _hi(min(geom[1],maximum(_magbound,s)+padding))
    wet = isinf(depth) ? Arb(Inf) : _lo(depth+minimum(_lo,s)-padding)
    wet > 0 || error("could not certify positive water thickness on grid Q=$Q (lower bound $wet; increase Q or check depth=$depth)")
    Geometry(scale,depth,a,geom,zabs,wet,Q,s)
end

# Upper bounds for the zeroth, first and second absolute Fourier moments
# of a product. The frequencies here have physical inverse-length units.
product(a,b) = (a[1]*b[1],a[2]*b[1]+a[1]*b[2],
                 a[3]*b[1]+2a[2]*b[2]+a[1]*b[3])

function ztail(b,κ,Y,J)
    t = κ*Y[1]
    # The three tails start at orders J+1, J and J-1, respectively.
    ex = exp(t)
    H(n) = ex*t^n/factorial(big(n))
    v0,v1,v2 = H(J+1),H(J),H(J-1)
    d = κ*Y[2]
    (b*v0,b*(κ*v0+d*v1),b*(κ^2*v0+(2κ*d+κ*Y[3])*v1+d^2*v2))
end

function outside(b,κ,g)
    w = _magbound(b)*exp(κ*g.zabs)
    d = κ*(1+g.norms[2])
    (w,w*d,w*(d^2+κ*g.norms[3]))
end

"""
    certify_2d(g::Geometry, psi, field; band, degree=14, extra=(0,0,0),
               refinement=0, density=1)

Certify a harmonic trial specified at `z = 0` against the trace `psi`.
Use signed [`ModeKey`](@ref) dictionaries and periods `2π .* g.scale`.
For a nonconstant cosine of real amplitude `c`, matching conjugate pairs
`Dict((m, n) => c/2, (-m, -n) => c/2)` in both `psi` and `field` avoid
loss of cancellation from asymmetric coefficients and can substantially
tighten the bounds.
Lengths, derivatives and velocities are in physical units. The Taylor
polynomial in elevation is evaluated by Horner multiplication on the
product grid. Every multiplication is free of aliasing when
`g.Q[i] > 2(band[i] + E[i])` for elevation bandwidth `E`. The working
band must include the prescribed trace. The fields `dropped`, `trunc`
and `far` track discarded products, the Taylor remainder and excluded
trial modes. Add independent, nonnegative bounds for residual value,
gradient norm and absolute Laplacian via `extra`.

The maximum principle of [Axler et al. (2001)](@cite:Axler2001)
controls the potential from the boundary error. For a related approach
to harmonic error in the energy norm see [Kurz et al. (2021)](@cite:Kurz2021).
The pair `Rlow, R` brackets the continuous maximum absolute residual.
The fields `D1, D2` bound its gradient norm and absolute Laplacian.
The collar gives a uniform speed bound `graph`. Increase `refinement`
to subdivide possible maxima, or the integer grid multiplier `density`
to sharpen derivative bounds. Keep the returned data read-only.

Use `setprecision(Arb, bits)` for outward bounds. Invalid parameters,
degree below two, aliasing or an insufficient band raise `ErrorException`.
Invalid coefficients raise `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict(), (1, 1), Inf, (16, 16));

julia> c = certify_2d(g, Dict(), Dict((1,1)=>1); band=(2,2), degree=4);

julia> c.Rlow <= 1 <= c.R
true
```
"""
function certify_2d(g::Geometry,psi,field; band,degree=14,extra=zero3(),refinement=0,density=1)
    refinement isa Integer && refinement >= 0 || error("invalid refinement level $refinement")
    length(extra) == 3 && all(x -> isfinite(x) && x >= 0, extra) ||
        error("expected three finite nonnegative remainders, got $extra")
    density isa Integer && density >= 1 || error("expected positive integer density, got $density")
    extra = ntuple(i -> _hi(_to_arb(extra[i])), 3)
    B,Q = band,g.Q
    degree isa Integer && degree >= 2 || error("expected integer degree at least two, got $degree")
    length(B) == 2 && all(i -> i isa Integer && 0 <= i <= typemax(Int), B) ||
        error("expected two nonnegative integer bandwidths, got $B")
    B = (Int(B[1]), Int(B[2]))
    E = ntuple(j->maximum((abs(k[j]) for k in keys(g.eta));init=0),2)
    all(i -> B[i] <= (Q[i] - 1) ÷ 2 - E[i], 1:2) ||
        error("product grid Q=$Q would alias for working band=$B and elevation band=$E")
    psi, trial = arbspectrum(psi), arbspectrum(field)
    all(k->inband(k,B),keys(psi)) || error("surface potential psi contains modes outside working band=$B (enlarge band)")
    # The real part defines a harmonic trial field even for rounded input.
    # Maintaining full signed coefficients also encloses real parts of products.
    kept = Tuple{ModeKey,Acb,Arb,Arb}[]
    trunc,far = zero3(),zero3()
    for (k,b) in trial
        κ = frequency(k,g.scale)
        if inband(k,B)
            odd = isinf(g.depth) ? Arb(1) : tanh(κ*g.depth)
            push!(kept,(k,b,κ,odd))
            trunc = trunc .+ ztail(_magbound(b),κ,g.norms,degree)
        else
            far = far .+ outside(b,κ,g)
        end
    end
    # Horner evaluation with full linear convolution at each multiplication.
    # Rejected product coefficients are carried forward in three norm bounds.
    dropped = zero3()
    coeff = Dict{ModeKey,Acb}()
    for j in degree:-1:0
        if j < degree
            f = nodes(coeff,Q)
            v = AcbVector(Int(widemul(Q...)))
            for i in eachindex(f)
                v[i] = f[i]*g.samples[i]
            end
            spectrum = transform(v,Q)
            empty!(coeff)
            loss = zero3()
            for t in 1:Q[2], s in 1:Q[1]
                k = (waveindex(s,Q[1]),waveindex(t,Q[2]))
                abs(k[1]) <= B[1]+E[1] && abs(k[2]) <= B[2]+E[2] || continue
                b = spectrum[s+(t-1)*Q[1]] / length(v)
                if inband(k,B)
                    centre = midpoint(Acb,b)
                    coeff[k] = centre
                    b -= centre
                end
                κ = frequency(k,g.scale)
                w = _magbound(b)
                loss = (loss[1]+w,loss[2]+κ*w,loss[3]+κ^2*w)
            end
            dropped = product(g.norms,dropped) .+ loss
        end
        fact = factorial(big(j))
        for (k,b,κ,odd) in kept
            addmode!(coeff,k,b*(κ^j/fact)*(isodd(j) ? odd : 1))
        end
    end
    for (k,b) in psi
        addmode!(coeff,k,-Acb(b))
    end
    remainder = _hi.(dropped .+ trunc .+ far .+ extra)
    P = moments(coeff,g.scale)
    cover = Int.(widemul.(Int(density), Q))
    s = nodes(coeff,cover)
    d2 = sum((Arb(π)*g.scale[i]/cover[i])^2 for i in 1:2)
    R = _hi(min(P[1],maximum(_magbound,s)+P[3]*d2/2)+remainder[1])
    Rlow = max(Arb(0),_lo(maximum(x->abs_lbound(Arb,x),s)-remainder[1]))
    if refinement > 0
        extrema = extremum_boxes(coeff,g.scale,cover,s,P[3],refinement; absolute=true)
        R = min(R,_hi(extrema.high+remainder[1]))
        Rlow = max(Rlow,_lo(extrema.low-remainder[1]))
    end
    D1,D2 = _hi(P[2]+remainder[2]),_hi(P[3]+remainder[3])
    if density > 1
        # At the maximum of |grad P|, freeze its unit direction there. The
        # resulting scalar derivative has a stationary maximum at the same point.
        xder,yder,lap = (Dict{ModeKey,Acb}() for _ in 1:3)
        m3,m4 = Arb(0),Arb(0)
        for (k,b) in coeff
            x,y = Arb(k[1])/g.scale[1],Arb(k[2])/g.scale[2]
            k2 = x^2+y^2
            xder[k],yder[k],lap[k] = Acb(0,x)*b,Acb(0,y)*b,-k2*b
            m3 += sqrt(k2)*k2*_magbound(b)
            m4 += k2^2*_magbound(b)
        end
        gx,gy = nodes(xder,cover),nodes(yder,cover)
        gm = maximum(i->_hi(hypot(gx[i],gy[i])),eachindex(gx))
        lm = maximum(_magbound,nodes(lap,cover))
        D1 = min(D1,_hi(gm+d2*m3/2+remainder[2]))
        D2 = min(D2,_hi(lm+d2*m4/2+remainder[3]))
    end
    metric = _hi(sqrt(1+g.norms[2]^2))
    collar = collar_bound(2R,D1,D2,g.norms[2],g.norms[3],g.minwet)
    graph = collar.velocity
    (;R,Rlow,D1,D2,graph,collar,metric,dropped=_hi.(dropped),trunc=_hi.(trunc),
      far=_hi.(far),extra,band,degree,geometry=g,trial)
end

"""
    atdepth(cert, depth)

Bound velocity error at wet points a physical vertical distance `depth`
below a surface of periods `2π .* scale`. For positive depth the result
is the smaller of the collar bound and `3R√(1 + S²)/(2 depth)` by
[Kresin and Maz’ya (2010)](@cite:Kresin2010), Corollary 3.2.
At zero depth only the collar applies. Use `setprecision(Arb, bits)`
for the outward upper endpoint. An invalid depth raises `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict(), (1,1), Inf, (8,8));

julia> c = certify_2d(g, Dict(), Dict((1,0)=>1); band=(1,1), degree=2);

julia> 1.49 < atdepth(c, 1) < 1.51
true
```
"""
function atdepth(cert, depth)
    s = _to_arb(depth)
    isfinite(s) && s >= 0 || throw(ArgumentError("invalid vertical depth $depth"))
    s = _lo(s)
    iszero(s) ? cert.graph : min(cert.graph, _hi(3 * cert.R * cert.metric / (2s)))
end

"""
    hessian_bound_2d(cert, depth)

Bound the operator norm of the velocity-gradient error at a wet point
a physical vertical distance `s = depth` below the graph. For periods
`2π .* scale` the field `radius` bounds `ρ = s/√(1 + S²)` from below
and `interior` bounds `20R/(3√3 ρ²)` from above. Choose
`setprecision(Arb, bits)` for outward endpoints. The surface returns
infinity. Negative or nonfinite depths raise `DomainError`.

Even reflection at the impermeable plane gives a ball of radius `ρ`
on which the harmonic error has modulus at most `R`. Applying the
gradient bound of [Kresin and Maz’ya (2010)](@cite:Kresin2010) on
balls of radius `(1−θ)ρ`, then to any first directional derivative on
the concentric ball of radius `θρ`, gives `9R/(4θ(1−θ)ρ²)`. The best
such split is `θ = 1/2`.

A sharper bound follows directly from the Poisson kernel in
[Axler et al. (2001)](@cite:Axler2001), equation (1.15). For a unit
direction and its cosine `t` with a boundary radius, expand
`(1−r²)(1−2rt+r²)^(−3/2)` along that direction. The quadratic
coefficient is `(15t²−5)/2`. The Hessian is real symmetric, so its
norm is the largest absolute second directional derivative. The mean
absolute kernel weight is the integral of `|15t²−5|` from zero to one.
Splitting at `1/√3` gives `20/(3√3)`. Apply this on smaller spheres
and let their radii increase to `ρ`. The boundary data
`sign(3t²−1)` attain the constant on the unit ball.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict(), (1,1), Inf, (8,8));

julia> c = certify_2d(g, Dict(), Dict((1,0)=>1); band=(1,1), degree=2);

julia> 3.84 < hessian_bound_2d(c, 1).interior < 3.85
true
```
"""
function hessian_bound_2d(cert, depth)
    s = _interior_depth(depth)
    radius = _lo(s / cert.metric)
    interior = iszero(s) ? Arb(Inf) :
        _hi(20 * cert.R * cert.metric^2 / (3 * sqrt(Arb(3)) * s^2))
    (; interior, radius)
end

function _coordinates(xy, z)
    length(xy) == 2 || throw(DimensionMismatch("expected horizontal coordinates (x,y)"))
    p = (_to_arb(xy[1]), _to_arb(xy[2]))
    all(isfinite, p) && isfinite(z) || throw(DomainError((p,z), "nonfinite point"))
    p, _to_arb(z)
end

"""
    gradient(field, xy, z, g::Geometry)

Evaluate the velocity `(u,v,w)` of the harmonic trial `field` at
`xy = (x,y)` and physical height `z`, positive upwards. The signed
coefficients refer to `z = 0` on periods `2π .* g.scale`. As in
[Nicholls and Shen (2009)](@cite:Nicholls2009), finite depth imposes
zero normal velocity on the bed and deep water selects the bounded
extension. The result encloses the trial at `setprecision(Arb, bits)`,
including roundoff. It does not test wetness or bound the reconstruction
error. Invalid coefficients, wrong dimension or nonfinite coordinates
raise `ArgumentError`, `DimensionMismatch` or `DomainError` respectively.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict(), (1,1), Inf, (8,8));

julia> gradient(Dict((1,0)=>1), (0,0), 0, g) == (0,0,1)
true
```
"""
function gradient(field, xy, z, g::Geometry)
    p, z = _coordinates(xy, z)
    u, v, w = zero3()
    for (k,b) in arbspectrum(field)
        kx, ky = Arb(k[1])/g.scale[1], Arb(k[2])/g.scale[2]
        c = b * exp(Acb(0, kx*p[1] + ky*p[2]))
        C, V = _vertical_profile(hypot(kx,ky), z, g.depth)
        u -= kx * imag(c) * C
        v -= ky * imag(c) * C
        w += real(c) * V
    end
    (u, v, w)
end

function pointvalue(a,scale,x,y)
    value = Arb(0)
    for (k,b) in a
        kx,ky = Arb(k[1])/scale[1],Arb(k[2])/scale[2]
        value += real(b*exp(Acb(0,kx*x+ky*y)))
    end
    value
end

"""Cover maximizers of the value or absolute value by nested physical rectangles."""
function extremum_boxes(a,scale,Q,samples,H2,levels; absolute=false, maxcells::Int=65_536)
    levels >= 0 || throw(ArgumentError("negative refinement level"))
    maxcells > 0 || throw(ArgumentError("maxcells must be positive"))
    objective = absolute ? abs : identity
    hx,hy = (Arb(π)*scale[i]/Q[i] for i in 1:2)
    best = maximum(x->_lo(objective(x)),samples)
    if iszero(H2)
        upper = maximum(x->_hi(objective(x)),samples)
        return (;low=best,high=upper,xlo=Arb(0),xhi=_hi(2Arb(π)*scale[1]),
                ylo=Arb(0),yhi=_hi(2Arb(π)*scale[2]),cells=prod(Q))
    end
    boxes = Tuple{Arb,Arb}[]
    # At a global maximum the horizontal gradient vanishes.
    gap = H2*(hx^2+hy^2)/2
    for j in 1:Q[2], i in 1:Q[1]
        _hi(objective(samples[i+(j-1)*Q[1]])+gap) >= best || continue
        push!(boxes,(2(i-1)*hx,2(j-1)*hy))
    end
    upper = best
    for step in 0:levels
        rated = Tuple{Arb,Arb,Arb}[]
        for (x,y) in boxes
            value = objective(pointvalue(a,scale,x,y))
            best=max(best,_lo(value))
            # Only boxes that could contain a stationary global maximum matter.
            cap = _hi(value+H2*(hx^2+hy^2)/2)
            push!(rated,(x,y,cap))
        end
        winners = filter(v->v[3]>=best,rated)
        isempty(winners) && error("lost the maximizer")
        upper = maximum(last,winners)
        boxes = [(x,y) for (x,y,_) in winners]
        # Keep every surviving parent if its four children would put
        # the next level over budget. The current enclosure remains valid.
        (step == levels || length(boxes) > maxcells ÷ 4) && break
        hx/=2
        hy/=2
        boxes = [(x+i*hx,y+j*hy) for (x,y) in boxes for i in (-1,1) for j in (-1,1)]
    end
    (;low=best,high=upper,xlo=minimum(_lo(x-hx) for (x,y) in boxes),
      xhi=maximum(_hi(x+hx) for (x,y) in boxes),
      ylo=minimum(_lo(y-hy) for (x,y) in boxes),yhi=maximum(_hi(y+hy) for (x,y) in boxes),
      cells=length(boxes))
end

"""
    crest_enclosure(g::Geometry; levels=7, maxcells=65536)

Enclose the global maximum of elevation between `low` and `high`.
The physical rectangle `[xlo,xhi] × [ylo,yhi]` covers all possible
crests modulo the periods `2π .* g.scale`. A rectangle crossing a
period boundary may use negative coordinates. At each subdivision,
a second-derivative bound eliminates cells that cannot contain a
stationary maximum. The field `cells` counts survivors.
Refinement stops before a subdivision would create more than `maxcells`
children. The current rectangle and height bounds still enclose every
maximum, including ridges. The initial grid is always covered in full.
Choose `setprecision(Arb, bits)` for the outward enclosures of
[Johansson (2017)](@cite:Johansson2017). Invalid subdivision levels or
a nonpositive cell budget raise `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict((1,0)=>1, (0,1)=>1), (1,1), 4, (16,16));

julia> c = crest_enclosure(g; levels=3);

julia> c.low <= 2 <= c.high
true
```
"""
function crest_enclosure(g::Geometry; levels=7, maxcells::Int=65_536)
    levels isa Integer && levels >= 0 ||
        throw(ArgumentError("levels must be a nonnegative integer"))
    extremum_boxes(g.eta, g.scale, g.Q, g.samples, g.norms[3], levels; maxcells)
end

function _same_geometry(a, b)
    a === b || (isequal(a.scale, b.scale) && isequal(a.depth, b.depth) &&
        isequal(a.eta, b.eta))
end

function _jet_2d(trial, xy, z, g)
    modes = (((Arb(k[1])/g.scale[1], Arb(k[2])/g.scale[2]), b) for (k,b) in trial)
    _trial_jet(modes, xy, z, g.depth)
end

"""
    certify_kinematics_2d(cert_phi, cert_chi, u_trial, grad_u_trial_norm, depth; density=1)
    certify_kinematics_2d(cert_phi, cert_chi, trial_phi, trial_chi, xy, z, g::Geometry; density=1)

Enclose the velocity, Hessian, Eulerian and material acceleration,
potential-rate and dynamic-pressure errors at a wet point. Both results
from [`certify_2d`](@ref) must use the same graph, bed and physical
periods `2π .* g.scale`. The second must cover the true Eulerian
potential-rate trace. Include any known trace uncertainty in its
residual bounds. The maximum principle of
[Axler et al. (2001)](@cite:Axler2001) carries that bound into the water.

Supply the trial velocity `(u,v,w)` and its gradient norm bound or
matrix at a verified positive depth below the local graph. For a matrix,
the smaller of the Frobenius norm and the geometric mean of its induced
one and infinity norms bounds the operator norm. Alternatively
supply the certified modal dictionaries, `xy = (x,y)`, height `z` and
geometry to obtain component balls for `velocity`,
`eulerian_acceleration`, `acceleration`, `potential_rate` and `pressure`.
The material acceleration includes the convective product, and the
dynamic pressure excludes the hydrostatic contribution. Here `density`
is the physical mass density. Use `setprecision(Arb, bits)` for outward
arithmetic. Incompatible data or invalid density raise `ArgumentError`,
wrong dimensions raise `DimensionMismatch`, and invalid depth or an
unresolved interior point raises `DomainError`.

No length conversion is needed. At a non-dyadic bed depth such as
`h = 1//10`, overlapping balls can prevent verification of `z ⩾ −h`
at equality. Move slightly above the bed or increase Arb precision
to resolve a small positive clearance.

```jldoctest
julia> using InternalWaveKinematics

julia> g = geometry(Dict(), (1,1), Inf, (8,8)); a = Dict((1,0)=>1);

julia> c = certify_2d(g, a, a; band=(1,1), degree=2);

julia> r = certify_kinematics_2d(c, c, a, a, (0,0), -1, g);

julia> iszero(r.velocity_bound) && r.pressure < 0
true
```
"""
function certify_kinematics_2d(cert_phi, cert_chi, u_trial, grad_u_trial_norm,
                               depth; density=1)
    _same_geometry(cert_phi.geometry, cert_chi.geometry) ||
        throw(ArgumentError("potential and rate must refer to the same graph, periods and bed"))
    d = _to_arb(depth)
    isfinite(d) && d > 0 || throw(DomainError(d, "kinematics requires positive interior depth"))
    _kinematic_bounds(u_trial, grad_u_trial_norm, d, density, 3,
        atdepth(cert_phi, d), hessian_bound_2d(cert_phi, d).interior,
        atdepth(cert_chi, d), cert_chi.R)
end

function certify_kinematics_2d(cert_phi, cert_chi, trial_phi, trial_chi, xy, z,
                               g::Geometry; density=1)
    _same_geometry(g, cert_phi.geometry) &&
        isequal(cert_phi.trial, arbspectrum(trial_phi)) &&
        isequal(cert_chi.trial, arbspectrum(trial_chi)) ||
        throw(ArgumentError("use the geometry and trials supplied for certification"))
    p, z = _coordinates(xy, z)
    z >= -g.depth || throw(DomainError(z, "point must be at or above the bed"))
    s = pointvalue(g.eta, g.scale, p...) - z
    s > 0 || throw(DomainError(s, "point must lie strictly below the graph"))
    φ = _jet_2d(cert_phi.trial, p, z, g)
    χ = _jet_2d(cert_chi.trial, p, z, g)
    bounds = certify_kinematics_2d(cert_phi, cert_chi, φ.velocity, φ.hessian, s; density)
    _enclose_kinematics(bounds, φ, χ, density)
end
