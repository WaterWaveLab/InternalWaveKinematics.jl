# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The common exponential is factored out before evaluating the bed reflection.
# The complementary exponential retains the small vertical velocity near the bed.
@inline function profile_weights(m, z, h, reference)
    k = m.k
    iszero(k) && return (one(k),one(k),zero(k))
    growth = exp(k*(z-reference))
    isinf(h) && return (growth,one(k),one(k))
    odd = -expm1(-2k*(z+h))
    growth, (2-odd)*m.bedweight, odd*m.bedweight
end

@inline function scale_exp(a::T, growth, exponent) where {T<:Real}
    iszero(a) && return a
    isfinite(growth) && growth >= floatmin(T) && return a*growth
    copysign(exp(log(abs(a))+exponent),a)
end
@inline function scale_exp(a::Complex, growth, exponent)
    isfinite(growth) && growth >= floatmin(typeof(growth)) && return a*growth
    complex(scale_exp(real(a),growth,exponent),scale_exp(imag(a),growth,exponent))
end

@inline function initial_terms(m, r, h, reference)
    growth, c, s = profile_weights(m,r,h,reference)
    a = scale_exp(m.a,growth,m.k*(r-reference))
    at = scale_exp(m.at,growth,m.k*(r-reference))
    (a*c,a*s,at*c,at*s)
end

# The l1 sum of mode magnitudes bounds the potential. For each real mode the
# horizontal and vertical velocities are in quadrature, so k times the same
# envelope bounds the Euclidean velocity error in either horizontal dimension.
function modal_majorant(modes, z, h, reference)
    potential = velocity = timed = zero(z)
    for m in modes
        growth, c, _ = profile_weights(m,z,h,reference)
        a = scale_exp(abs(m.a),growth,m.k*(z-reference))*c
        potential += a
        iszero(m.k) || (velocity += m.k*a)
        timed += scale_exp(abs(m.at),growth,m.k*(z-reference))*c
    end
    (potential,velocity,timed)
end

# Keep the strip bound and all geometric factors in logs until the final
# product. The first omitted exponential alone can underflow in Float32.
function strip_log_factors(f::KinematicField{T,D}, clearance) where {T,D}
    κx = 2T(pi)/f.lengths[1]
    κy = D == 1 ? κx : 2T(pi)/f.lengths[2]
    N = minimum(f.cutoff)+1
    logq = -min(κx,κy)*clearance
    q, gap = exp(logq), -expm1(logq)
    loggap = log(gap)
    s0 = N*logq - loggap
    moment = N*gap + q
    s1 = s0 + log(moment) - loggap
    D == 1 && return (log(T(4))+s0, log(T(4))+log(κx)+s1)
    # There are 8j signed modes on the square shell of index j.
    # Every omitted mode is in a shell beyond the smaller rectangular cutoff.
    s2 = s0 + log(moment^2+q) - 2loggap
    (log(T(16))+s1, log(T(16))+log(hypot(κx,κy))+s2)
end

@inline function strip_product(bound, logfactor)
    iszero(bound) && return zero(bound)
    isinf(bound) && return bound
    exp(log(bound)+logfactor)
end

function analytic_tail(f::KinematicField{T,D}, height) where {T,D}
    s = f.strip
    z = height-f.reference
    z < s.width || return (T(Inf),T(Inf),T(Inf))
    logpot, logvel = strip_log_factors(f,s.width-z)
    phi = strip_product(s.potential, logpot)
    vel = strip_product(s.potential, logvel)
    timed = strip_product(s.time_potential, logpot)
    e, et = s.coefficient_error, s.time_coefficient_error
    if !iszero(e) || !iszero(et)
        # Four accounts for the conjugate pair and the finite-depth lift.
        phi += e
        timed += et
        κx = 2T(pi)/f.lengths[1]
        κy = D == 1 ? zero(T) : 2T(pi)/f.lengths[2]
        kymax = D == 1 ? 0 : f.cutoff[2]
        for j in -kymax:kymax, i in 0:f.cutoff[1]
            i == 0 && j <= 0 && continue
            k = hypot(i*κx,j*κy)
            growth = exp(k*z)
            a = 4scale_exp(e,growth,k*z)
            phi += a
            vel += k*a
            timed += 4scale_exp(et,growth,k*z)
        end
    end
    (phi,vel,timed)
end

function modal_indicator(f,z)
    tail = isnothing(f.strip) ? modal_majorant(f.omitted,z,f.depth,f.reference) : analytic_tail(f,z)
    last = zero(z)
    for m in f.modes
        iszero(m.last) && continue
        iszero(m.k) && continue
        growth,c,_ = profile_weights(m,z,f.depth,f.reference)
        last += m.k*scale_exp(m.last,growth,m.k*(z-f.reference))*c
    end
    tail, last
end

# For the finite harmonic sum a complex vertical disc of radius R has the
# component envelopes at r+R. Summing the geometric Cauchy remainder gives
# B(R) q^(p+1)/(1-q). Compare radii before choosing the shortest expansion.
function vertical_plan(f, r::T, span::T, degree, atol) where {T}
    iszero(span) && return (degree=0, tail=(zero(T),zero(T),zero(T)), meets=true)
    best_degree = typemax(Int)
    best_tail = (T(Inf),T(Inf),T(Inf))
    best_error = T(Inf)
    for ratio in (T(5)/4,T(2),T(4),T(8))
        q = inv(ratio)
        b = modal_majorant(f.modes,r+ratio*span,f.depth,f.reference)
        largest = max(b...)
        if degree === nothing
            if !isfinite(largest)
                continue
            elseif iszero(largest)
                p = 0
            else
                n = (log(largest)-log1p(-q)-log(atol))/log(ratio)
                p = clamp(ceil(Int,n)-1,0,80)
            end
        else
            p = degree
        end
        power = q^(p+1)
        logpower = (p+1)*log(q)
        tail = map(x -> isfinite(x) ? scale_exp(x,power,logpower)/(1-q) : T(Inf), b)
        err = max(tail...)
        # Prefer any degree meeting the tolerance, then the least of these degrees.
        if best_degree == typemax(Int) ||
           (err <= atol && (best_error > atol || p < best_degree || (p == best_degree && err < best_error))) ||
           (best_error > atol && err < best_error)
            best_degree, best_tail, best_error = p, tail, err
        end
    end
    p = best_degree == typemax(Int) ? something(degree,80) : best_degree
    (degree=p, tail=best_tail, meets=best_error <= atol)
end

# A supplied physical disc can reach past the global Fourier ceiling. Bound the
# errors of the computed Taylor coefficients on smaller discs inside the strip.
# Cauchy's inequality on each such disc bounds the sum of the first p+1 errors.
function disc_plan(f, r::T, span::T, degree, atol, disc) where {T}
    isnothing(disc) && return vertical_plan(f,r,span,degree,atol)
    all(name -> hasproperty(disc, name), (:radius, :potential, :velocity)) ||
        throw(ArgumentError("disc must be a named tuple with at least the fields radius, potential and velocity"))
    f.strip === nothing && throw(ArgumentError("a physical disc also needs a plane strip bound"))
    R = T(disc.radius)
    isfinite(R) && span < R || throw(DomainError(R,"the target must lie inside the Taylor disc"))
    room = f.strip.width - (r-f.reference)
    room > 0 || throw(DomainError(r,"the derivative plane must lie inside the Fourier strip"))
    B = (T(disc.potential),T(disc.velocity),T(get(disc,:time_potential,Inf)))
    isfinite(B[1]) && isfinite(B[2]) && all(x -> x >= 0,B) || throw(ArgumentError("invalid disc bound"))
    with_time = f.unsteady isa Val{true} && isfinite(B[3]) && isfinite(f.strip.time_potential)
    if iszero(span)
        tail = analytic_tail(f,r)
        return (degree=0,tail=tail,meets=true)
    end
    radii = (room/4,room/2,3room/4,7room/8)
    derivatives = map(ρ -> analytic_tail(f,r+ρ),radii)
    ratios = map(ρ -> span/ρ,radii)
    sums = ntuple(i -> one(T),4)
    q = span/R
    remainder = q/(1-q)
    best = (degree=0,tail=(T(Inf),T(Inf),T(Inf)),meets=false)
    smallest = T(Inf)
    for p in 0:something(degree,80)
        if isnothing(degree) || p == degree
            tail = ntuple(3) do c
                estimate = minimum(ntuple(i -> iszero(derivatives[i][c]) ? zero(T) :
                                          derivatives[i][c]*sums[i],4))
                isfinite(B[c]) ? B[c]*remainder + estimate : T(Inf)
            end
            err = with_time ? max(tail...) : max(tail[1],tail[2])
            if p == 0 || p == degree || err < smallest
                best = (degree=p,tail=tail,meets=err<=atol)
                smallest = err
            end
            best.meets && return best
        end
        sums = ntuple(i -> 1+ratios[i]*sums[i],4)
        remainder *= q
    end
    best
end

function transfer_options(f::KinematicField{T}, degree, atol, plane) where {T}
    degree === nothing || (degree isa Int && 0 <= degree < typemax(Int)) ||
        throw(ArgumentError("Taylor degree must be a nonnegative integer"))
    tol = T(atol)
    isfinite(tol) && tol > 0 || throw(ArgumentError("atol must be finite and positive"))
    if plane !== nothing
        isfinite(T(plane)) && T(plane) >= -f.depth || throw(DomainError(plane,"invalid reference plane"))
    end
    tol
end

@inline function kinematic_sample(::Val{U}, phi,u,v,w,pt,err,last,physical,wet=true) where {U}
    pressure = -pt-(u*u+v*v+w*w)/2
    # The velocity indicator bounds its Euclidean norm.
    ep = err[3] + (hypot(hypot(u,v),w) + err[2]/2)*err[2]
    bound = KinematicIndicator(err[1],err[2],U ? err[3] : nothing,U ? ep : nothing,last,physical)
    KinematicSample(phi,u,v,w,U ? pt : nothing,U ? pressure : nothing,bound,wet)
end

function dry_sample(f::KinematicField{T}) where {T}
    x = T(NaN)
    kinematic_sample(f.unsteady,x,x,x,x,x,(x,x,x),x,!isnothing(f.strip),false)
end

@inline function wet_height(f,z,eta)
    # Scale the allowance with the elevation spectrum, including the mean.
    # On a zero surface the water ends exactly at zero in every length unit.
    z >= -f.depth && z <= eta + 16eps(one(z))*f.eta_scale
end

@inline function node_index(x, L, n)
    t = (x/L)*n
    j = round(Int, t)
    abs(t-j) <= 4eps(one(t))*n ? mod(j,n)+1 : 0
end

function surface_height(f::KinematicField{T,D}, xx, yy) where {T,D}
    # A nodal query and a grid layer use exactly the same measured elevation.
    i = node_index(xx, f.lengths[1], f.sizes[1])
    j = D == 1 ? 1 : node_index(yy, f.lengths[2], f.sizes[2])
    i != 0 && j != 0 && return f.eta[i,j]
    x = xx/f.lengths[1]
    y = D == 1 ? zero(T) : yy/f.lengths[2]
    κx = 2T(pi)/f.lengths[1]
    κy = D == 1 ? one(T) : 2T(pi)/f.lengths[2]
    eta = zero(T)
    for (kx,ky,a) in f.eta_modes
        cycles = round(kx/κx)*x + round(ky/κy)*y
        eta += real(a*cispi(2rem(cycles,one(T))))
    end
    eta
end

function evaluate_point(f::KinematicField{T,D}, x::Tuple, height, ::Val{accelerate};
                         method=:modal, plane=nothing, degree=nothing, disc=nothing, atol=sqrt(eps(T))) where {T,D,accelerate}
    accelerate && !(f.unsteady isa Val{true}) &&
        throw(ArgumentError("kinematic_acceleration requires an unsteady KinematicField built with unsteady=true"))
    length(x) == D || throw(DimensionMismatch("kinematic_point expects a $D-tuple of horizontal coordinates (got length $(length(x)): $x)"))
    all(t -> t isa Real && isfinite(T(t)), x) && height isa Real && isfinite(T(height)) || throw(ArgumentError("coordinates must be finite (got x=$x, height=$height)"))
    xx = mod(T(x[1]),f.lengths[1])
    yy = D == 2 ? mod(T(x[2]),f.lengths[2]) : zero(T)
    z = T(height)
    eta = surface_height(f,xx,yy)
    wet_height(f,z,eta) || throw(DomainError(height,"point z=$height at x=$x lies outside the water column [-$(f.depth), $eta] (pass a wet height or use kinematic_grid with geometry=:planes to mark dry nodes)"))
    tol = transfer_options(f,degree,atol,plane)
    method in (:modal,:taylor) || throw(ArgumentError("unknown kinematic_point method=:$method (choose :modal or :taylor)"))
    isnothing(disc) || (method === :taylor && plane !== nothing) ||
        throw(ArgumentError("a physical disc needs Taylor transfer and its fixed centre plane"))
    if method === :modal
        isnothing(plane) && isnothing(degree) || throw(ArgumentError("plane and degree apply to Taylor transfer"))
        r = z
    else
        r = isnothing(plane) ? max(-f.depth,min(z,f.trough_lower)) : T(plane)
    end
    d = z-r
    plan = disc_plan(f,r,abs(d),degree,tol,disc)
    if method === :taylor && isnothing(plane) && r != z && r != f.reference
        candidate = vertical_plan(f,f.reference,abs(z-f.reference),degree,tol)
        shorter = candidate.meets && (!plan.meets || candidate.degree < plan.degree)
        sharper = (candidate.degree == plan.degree || !plan.meets) && max(candidate.tail...) < max(plan.tail...)
        if shorter || sharper
            r, d, plan = f.reference, z-f.reference, candidate
        end
    end
    while method === :taylor && isnothing(plane) && isnothing(degree) && !plan.meets && r != z
        next = r+(z-r)/2
        r = next == r ? z : next
        d = z-r
        plan = vertical_plan(f,r,abs(d),nothing,tol)
    end
    phi = u = v = w = pt = zero(T)
    ux = uy = uz = vy = vz = ut = vt = wt = zero(T)
    for m in f.modes
        even,odd,te,to = initial_terms(m,r,f.depth,f.reference)
        potential, vertical, timed, vertical_t = even, odd, te, to
        for j in 1:plan.degree
            scale = m.k*d/j
            even,odd = odd*scale,even*scale
            te,to = to*scale,te*scale
            potential += even
            vertical += odd
            timed += te
            accelerate && (vertical_t += to)
        end
        phase = cis(m.kx*xx + m.ky*yy)
        a = potential*phase
        phi += real(a)
        u -= m.kx*imag(a)
        v -= m.ky*imag(a)
        b = vertical*phase
        t = timed*phase
        w += m.k*real(b)
        pt += real(t)
        if accelerate
            ux -= m.kx*m.kx*real(a)
            uz -= m.kx*m.k*imag(b)
            ut -= m.kx*imag(t)
            wt += m.k*real(vertical_t*phase)
            if D == 2
                uy -= m.kx*m.ky*real(a)
                vy -= m.ky*m.ky*real(a)
                vz -= m.ky*m.k*imag(b)
                vt -= m.ky*imag(t)
            end
        end
    end

    if accelerate
        # The potential Hessian is symmetric. Laplace's equation supplies
        # the final diagonal entry without another summation.
        wz = -(ux+vy)
        if D == 1
            gradient = (; ux, uz, wx=uz, wz)
            velocity = (u,w)
            eulerian = (ut,wt)
            convective = (u*ux+w*uz, u*uz+w*wz)
        else
            gradient = (; ux, uy, uz, vy, vz, wz)
            velocity = (u,v,w)
            eulerian = (ut,vt,wt)
            convective = (u*ux+v*uy+w*uz, u*uy+v*vy+w*vz, u*uz+v*vz+w*wz)
        end
        total = eulerian .+ convective
        pressure = -pt-(u*u+v*v+w*w)/2
        return (; motion=(; velocity, eulerian, convective, total, gradient), pressure)
    end
    modal,last = modal_indicator(f,z)
    err = isnothing(disc) ? modal .+ plan.tail : plan.tail
    kinematic_sample(f.unsteady,phi,u,v,w,pt,err,last,!isnothing(f.strip))
end

"""
    kinematic_point(field, (x,), height; method=:modal, plane=nothing,
                    degree=nothing, disc=nothing, atol=sqrt(eps(T)))
    kinematic_point(field, (x, y), height; kwargs...)

Evaluate one wet point in m using the harmonic profiles of
[Dommermuth and Yue (1987)](@cite:Dommermuth1987). Horizontal coordinates wrap
periodically. Height increases upwards from still water. A `KinematicSample`
contains potential (m²/s), velocity (m/s), error indicators and, when
available, Eulerian potential rate and dynamic pressure per density (m²/s²).

Use `method=:taylor` for vertical Taylor transfer. A fixed `plane` (m) or
nonnegative `degree` overrides automatic selection. The positive `atol`
is a common absolute tolerance in the chosen units. A named `disc` with
`radius`, `potential`, `velocity` and optional `time_potential` bounds needs
both a strip and a fixed Taylor centre. A dry point or invalid disc radius
raises `DomainError`. Invalid options or dimensions raise `ArgumentError`
or `DimensionMismatch`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9));

julia> kinematic_point(f, (0,), -1).wet
true
```
"""
kinematic_point(f::KinematicField, x::Tuple, height; kwargs...) =
    evaluate_point(f, x, height, Val(false); kwargs...)

"""
    kinematic_acceleration(field, x::Tuple, height; method=:modal,
                           plane=nothing, degree=nothing, disc=nothing,
                           atol=sqrt(eps(T)))

Differentiate the harmonic expansion of [Dommermuth and Yue (1987)](@cite:Dommermuth1987)
at a wet point in m. Return `velocity` (m/s), `eulerian`, `convective` and
`total` accelerations (m/s²), in horizontal then upward order. The total
is the material derivative. The symmetric velocity `gradient` (s⁻¹) stores
`ux, uz, wx, wz` on a line and `ux, uy, uz, vy, vz, wz` on a rectangle.
The vertical derivatives use the same Taylor degree as the other components.
Automatic tolerance controls potential, speed and potential rate only.

A steady snapshot raises `ArgumentError`. Coordinates and options obey
`kinematic_point`, including `DomainError` outside the fluid.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9); unsteady=true);

julia> kinematic_acceleration(f, (0,), -1).total == (0., 0.)
true
```
"""
kinematic_acceleration(f::KinematicField, x::Tuple, height; kwargs...) =
    evaluate_point(f, x, height, Val(true); kwargs...).motion
