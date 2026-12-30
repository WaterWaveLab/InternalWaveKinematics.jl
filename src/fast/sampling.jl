# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@inline function add_pair!(spectrum, m, value)
    a = (m.conjugate ? conj(value) : value)/2
    @inbounds spectrum[m.bin] += a
    if !iszero(m.mirror)
        @inbounds spectrum[m.mirror] += conj(a)
    end
end

function derivative_planes!(f::KinematicField{T,D,U}, r, span, j) where {T,D,U}
    work = f.work
    for a in work.spectra
        fill!(a,0)
    end
    @inbounds for i in eachindex(f.modes)
        m = f.modes[i]
        if j == 0
            terms = initial_terms(m,r,f.depth,f.reference)
        else
            c,s,ct,st = work.terms[i]
            b = m.k*span/j
            terms = (s*b,c*b,st*b,ct*b)
        end
        work.terms[i] = terms
        a,w,at,_ = terms
        add_pair!(work.spectra[1],m,a)
        add_pair!(work.spectra[2],m,im*m.kx*a)
        D == 2 && add_pair!(work.spectra[3],m,im*m.ky*a)
        add_pair!(work.spectra[4],m,m.k*w)
        U && add_pair!(work.spectra[5],m,at)
    end
    for c in 1:5
        if (c == 3 && D == 1) || (c == 5 && !U)
            fill!(work.values[c],0)
        else
            backward!(work.values[c],work.fft,work.spectra[c])
        end
    end
end

# The bounds use the highest wet point in this slab and its longest Taylor step.
# A split gives a point at the midpoint to the lower half only, with its sharper
# modal indicator, and a half that holds no wet point costs nothing.
function evaluate_slab!(out, f, lo, hi, degree, tol, plane, open_below::Bool=false)
    T = typeof(lo)
    work = f.work
    inside(z) = (open_below ? lo < z : lo <= z) && z <= hi
    any(inside, work.heights) || return
    mid = lo+(hi-lo)/2
    r = isnothing(plane) ? mid : T(plane)
    span = max(abs(lo-r),abs(hi-r))
    plan = vertical_plan(f,r,span,degree,tol)
    if isnothing(plane) && isnothing(degree) && !plan.meets && lo < mid < hi
        evaluate_slab!(out,f,lo,mid,degree,tol,plane,open_below)
        evaluate_slab!(out,f,mid,hi,degree,tol,plane,true)
        return
    end
    modal,last = modal_indicator(f,hi)
    err = modal .+ plan.tail
    direct = iszero(plan.degree)
    if !direct
        fill!(work.powers,1)
        for a in work.sums
            fill!(a,0)
        end
    end
    for j in 0:plan.degree
        derivative_planes!(f,r,span,j)
        if !direct
            @inbounds for i in eachindex(work.heights)
                z = work.heights[i]
                if inside(z)
                    weight = work.powers[i]
                    for c in 1:5
                        work.sums[c][i] += weight*work.values[c][i]
                    end
                    work.powers[i] = weight*((z-r)/span)
                end
            end
        end
    end
    a = direct ? work.values : work.sums
    @inbounds for i in eachindex(work.heights)
        z = work.heights[i]
        if inside(z)
            out[i] = kinematic_sample(f.unsteady,a[1][i],a[2][i],a[3][i],a[4][i],a[5][i],
                                      err,last,!isnothing(f.strip))
        end
    end
    nothing
end

function grid_layer!(out, f::KinematicField{T}, level, geometry, bottom, degree, tol, plane) where {T}
    level = T(level)
    isfinite(level) || throw(ArgumentError("levels must be finite"))
    geometry === :terrain && !(0 <= level <= 1) && throw(DomainError(level,"terrain fractions run from zero to one"))
    lo, hi = T(Inf), T(-Inf)
    dry = dry_sample(f)
    @inbounds for i in eachindex(f.eta)
        eta = f.eta[i]
        z = if geometry === :planes
            level
        elseif geometry === :surface || isone(level)
            eta
        else
            bottom + level*(eta-bottom)
        end
        if wet_height(f,z,eta)
            f.work.heights[i] = z
            lo, hi = min(lo,z),max(hi,z)
        else
            f.work.heights[i] = T(NaN)
            out[i] = dry
        end
    end
    lo <= hi && evaluate_slab!(out,f,lo,hi,degree,tol,plane)
    out
end

function grid_options(f::KinematicField{T}, geometry, bottom, degree, atol, plane) where {T}
    geometry in (:planes,:terrain,:surface) || throw(ArgumentError("unknown grid geometry=:$geometry (expected :planes, :terrain, or :surface)"))
    tol = transfer_options(f,degree,atol,plane)
    b = T(bottom)
    if geometry === :terrain
        isfinite(b) && -f.depth <= b <= minimum(f.eta) ||
            throw(ArgumentError("terrain grid requires a finite bottom in [-$(f.depth), $(minimum(f.eta))] (got bottom=$bottom; in deep water pass an explicit negative bottom such as bottom=-3.0)"))
    end
    b,tol
end

"""
    kinematic_grid!(out, field, levels; geometry=:planes, bottom=-field.depth,
                    plane=nothing, degree=nothing, atol=sqrt(eps(T)))

Fill preallocated array `out` (size `(field.sizes..., length(levels))`)
with `KinematicSample` values at each state-grid node and vertical level.

For `geometry=:planes` (default), `levels` are fixed elevations `z` measured
from still water, and dry points above the free surface carry `wet=false` and
`NaN` fields. For `geometry=:terrain`, `levels` are fractions in `[0, 1]` from
finite `bottom` (`0`) to the local free surface (`1`). In deep water supply an
explicit negative `bottom`. The result is `out`.

The grid evaluates the harmonic profiles of [Dommermuth and Yue (1987)](@cite:Dommermuth1987).
Heights are in m. The sample velocities are in m/s. Reuse `out` and a field
for successive calls in one task. An incompatible output size raises
`DimensionMismatch`, and invalid geometry or fractions raise `ArgumentError`
or `DomainError`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9));

julia> out = kinematic_grid(f, [-1.]);

julia> kinematic_grid!(out, f, [-0.5]) === out
true
```
"""
function kinematic_grid!(out, f::KinematicField{T,D}, levels; geometry=:planes, bottom=-f.depth,
                         plane=nothing, degree=nothing, atol=sqrt(eps(T))) where {T,D}
    check_size(out,(f.sizes...,length(levels)))
    all(a -> first(a) == 1, axes(out)) || throw(ArgumentError("output indices must start at one"))
    b,tol = grid_options(f,geometry,bottom,degree,atol,plane)
    for (j,level) in enumerate(levels)
        grid_layer!(selectdim(out,D+1,j),f,level,geometry,b,degree,tol,plane)
    end
    out
end

"""
    kinematic_grid(field, levels; geometry=:planes, bottom=-field.depth,
                   plane=nothing, degree=nothing, atol=sqrt(eps(T)))

Allocate and return an array of `KinematicSample` values of size
`(field.sizes..., length(levels))` over horizontal planes
(`geometry=:planes`) or terrain-following fractions in `[0, 1]`
(`geometry=:terrain`, requiring finite `bottom`).

The vertical profiles follow [Dommermuth and Yue (1987)](@cite:Dommermuth1987).
Supply heights in m, increasing upwards. Velocities use m/s. Points outside
the water carry `wet=false`. A terrain fraction outside the unit interval
raises `DomainError` and a missing finite terrain bottom raises `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9));

julia> g = kinematic_grid(f, [-1., 1.]);

julia> g[1,1].wet && !g[1,2].wet
true
```
"""
function kinematic_grid(f::KinematicField, levels; kwargs...)
    out = Array{typeof(dry_sample(f))}(undef,f.sizes...,length(levels))
    kinematic_grid!(out,f,levels;kwargs...)
end

"""
    kinematic_surface(field; plane=nothing, degree=nothing, atol=sqrt(eps(T)))

Evaluate and return an array of `KinematicSample` values (size
`field.sizes`) on the instantaneous free surface `z = η(x)`.

The graph evaluation follows [Bateman, Swan and Taylor (2003)](@cite:Bateman2003).
Use a fixed Taylor centre `plane` in m or let the surface range determine it.
Velocities use m/s. A centre below the bed raises `DomainError` and an
invalid degree or tolerance raises `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9));

julia> all(s -> s.wet, kinematic_surface(f))
true
```
"""
function kinematic_surface(f::KinematicField{T}; plane=nothing, degree=nothing, atol=sqrt(eps(T))) where {T}
    tol = transfer_options(f,degree,atol,plane)
    out = Array{typeof(dry_sample(f))}(undef,f.sizes)
    grid_layer!(out,f,one(T),:surface,zero(T),degree,tol,plane)
end

"""
    kinematic_section(field, levels; axis=1, index=1, geometry=:planes,
                      bottom=-field.depth, plane=nothing, degree=nothing,
                      atol=sqrt(eps(T)))

Return a `(N_axis, length(levels))` matrix of `KinematicSample` values along a
vertical section parallel to horizontal `axis` (`1` or `2`) at transverse grid
`index`. Only one horizontal layer is held in temporary storage at a time.

The harmonic profiles follow [Dommermuth and Yue (1987)](@cite:Dommermuth1987).
Use plane elevations in m or terrain fractions in `[0,1]` from a finite
bottom. Velocities use m/s. Invalid axes or indices raise `ArgumentError`.
The same limits and dry-node flags apply as for `kinematic_grid`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics((2pi,2pi), zeros(9,7), zeros(9,7); order=1);

julia> size(kinematic_section(f, [-1., 0.]; axis=2, index=3))
(7, 2)
```
"""
function kinematic_section(f::KinematicField{T,D}, levels; axis=1,index=1, geometry=:planes,
                           bottom=-f.depth,plane=nothing,degree=nothing,atol=sqrt(eps(T))) where {T,D}
    axis in 1:D || throw(ArgumentError("invalid horizontal axis=$axis (expected 1..$D for a $D-dimensional domain)"))
    other = D == 1 ? 1 : 3-axis
    nfixed = D == 1 ? 1 : f.sizes[other]
    index in 1:nfixed || throw(ArgumentError("invalid transverse grid index=$index (expected 1:$nfixed)"))
    b,tol = grid_options(f,geometry,bottom,degree,atol,plane)
    sample = typeof(dry_sample(f))
    out = Matrix{sample}(undef,f.sizes[axis],length(levels))
    layer = Array{sample}(undef,f.sizes)
    for (j,z) in enumerate(levels)
        grid_layer!(layer,f,z,geometry,b,degree,tol,plane)
        row = D == 1 ? layer : selectdim(layer,other,index)
        copyto!(view(out,:,j), row)
    end
    out
end
