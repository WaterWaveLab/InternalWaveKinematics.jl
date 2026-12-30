# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    KinematicsProblem(sizes, lengths; depth=Inf, gravity=1, density=1, order=5,
                      truncation=:west, T=nothing)
    KinematicsProblem(domain::WaterWaveBase.PeriodicBoxDomain; order=5, truncation=:west)

Specify periodic nodes `jL/N` on a line or rectangle, with the origin included
and the endpoint excluded. Use one count and period per direction (scalars
on a line), lengths and depth in m, gravity in m/s² and density in kg/m³.
The real type defaults to that of the floating periods. Deep water uses `Inf`.

The positive order counts total degree in the surface variables.
The default `:west` truncates both equations as in
[West et al. (1987)](@cite:West1987). With `:dommermuth_yue`, products of the
truncated vertical velocity are retained as in
[Dommermuth and Yue (1987)](@cite:Dommermuth1987). Invalid parameters,
fewer than two nodes per axis or an unsupported dimension raise `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> p = KinematicsProblem((9, 7), (2pi, 4pi); depth=2, gravity=9.81);

julia> p.sizes == (9, 7) && p.order == 5
true
```
"""
struct KinematicsProblem{T<:AbstractFloat,D}
    lengths::NTuple{D,T}
    sizes::NTuple{D,Int}
    depth::T
    gravity::T
    density::T
    order::Int
    truncation::Symbol
end

function KinematicsProblem(domain::B.PeriodicBoxDomain{D,T}; order::Int=5,
                           truncation::Symbol=:west) where {D,T}
    order > 0 || throw(ArgumentError("order must be positive"))
    truncation in (:west, :dommermuth_yue) ||
        throw(ArgumentError("choose truncation=:west or :dommermuth_yue"))
    KinematicsProblem(domain.lengths, domain.sizes, domain.depth, domain.gravity,
                      domain.density, order, truncation)
end

function KinematicsProblem(sizes, lengths; depth=Inf, gravity=1, density=1, order=5,
                           truncation=:west, T=nothing)
    ns = sizes isa Integer ? (sizes,) : Tuple(sizes)
    ls = lengths isa Real ? (lengths,) : Tuple(lengths)
    length(ns) == length(ls) && length(ns) in (1,2) ||
        throw(ArgumentError("give one or two node counts and matching periods"))
    all(n -> n isa Integer && n >= 2, ns) || throw(ArgumentError("each axis needs at least two nodes"))
    S = isnothing(T) ? float(promote_type(typeof.(ls)...)) : T
    S isa Type && S <: AbstractFloat && isconcretetype(S) ||
        throw(ArgumentError("T must be a concrete floating-point type"))
    domain = B.PeriodicBoxDomain{length(ns),S}(ls, ns, depth, gravity, density)
    KinematicsProblem(domain; order, truncation)
end

function data_problem(lengths, eta, psi; T=nothing, kwargs...)
    S = isnothing(T) ? float(promote_type(eltype(eta), eltype(psi))) : T
    KinematicsProblem(size(eta), lengths; T=S, kwargs...)
end

function check_size(x, sizes)
    size(x) == sizes || throw(DimensionMismatch("expected size $sizes, got $(size(x))"))
end

function nodal_data(p::KinematicsProblem{T,D}, x) where {T,D}
    check_size(x, p.sizes)
    y = Array{T,D}(x)
    all(isfinite, y) || throw(ArgumentError("surface data and rates must be finite"))
    y
end

function check_graph(p, eta)
    zmin = minimum(eta)
    zmin >= -p.depth || throw(DomainError(zmin, "graph lies below the bed at z=$(-p.depth)"))
end

function reference_height(p::KinematicsProblem{T}, eta, reference) where {T}
    reference === :crest || reference isa Real ||
        throw(ArgumentError("reference must be :crest or a height"))
    r = reference === :crest ? maximum(eta) : T(reference)
    isfinite(r) && r >= -p.depth || throw(DomainError(r, "reference must be finite and above or on the bed"))
    r
end

# Each representative contributes real(a exp(i k⋅x)), including its conjugate partner.
struct KinematicMode{T}
    kx::T
    ky::T
    k::T
    bedweight::T
    a::Complex{T}
    at::Complex{T}
    last::T
    bin::Int
    mirror::Int
    conjugate::Bool
end

struct KinematicWork{T,D,F}
    fft::F
    spectra::NTuple{5,Array{Complex{T},D}}
    values::NTuple{5,Array{T,D}}
    sums::NTuple{5,Array{T,D}}
    heights::Array{T,D}
    powers::Array{T,D}
    terms::Vector{NTuple{4,Complex{T}}}
end


"""
    KinematicField(problem, eta, psi, fine, eta_hat, traces; rates=nothing,
                   cutoff=nothing, reference=:crest, strip=nothing, trace_origin=0)
    kinematics(problem, eta, psi; unsteady=false, cutoff=nothing, reference=:crest,
               strip=nothing, eta_t=nothing, psi_t=nothing)

A snapshot of a periodic harmonic potential as in
[Dommermuth and Yue (1987)](@cite:Dommermuth1987), with copied nodal
`eta` (m), `psi` (m²/s), retained and omitted Fourier modes, and an optional
Eulerian time derivative. The vertical origin is still water. The snapshot
owns scratch storage, so concurrent grid evaluations need separate fields.
Use `kinematics` for nodal data. Point queries outside the water raise `DomainError`.

For precomputed traces, pass the padded grid sizes `fine`, the normalized
elevation spectrum `eta_hat` on the original grid and one normalized
flat potential spectrum per degree on the padded grid. Use the real
transform convention with the first axis packed and the mean in the
first bin. The optional `rates=(eta=..., psi=...)` holds the corresponding
surface rate spectra on the original grid. In deep water `trace_origin`
can specify a fixed vertical shift in m used to compute the traces from
`eta .- trace_origin`. Keep the supplied elevation and rates in the original
coordinates. All spectra must represent the same snapshot as the nodal data.
Inconsistent sizes raise `DimensionMismatch`. Nonfinite spectra and insufficient
padding raise `ArgumentError`. A graph below the bed raises `DomainError`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9));

julia> f isa KinematicField && f.reference == 0
true
```
"""
struct KinematicField{T,D,U,S,W}
    lengths::NTuple{D,T}
    sizes::NTuple{D,Int}
    depth::T
    gravity::T
    density::T
    order::Int
    reference::T
    modes::Vector{KinematicMode{T}}
    omitted::Vector{KinematicMode{T}}
    eta_modes::Vector{Tuple{T,T,Complex{T}}}
    psi_modes::Vector{Tuple{T,T,Complex{T}}}
    eta::Array{T,D}
    psi::Array{T,D}
    eta_scale::T
    trough_lower::T
    cutoff::NTuple{D,Int}
    strip::S
    unsteady::Val{U}
    work::W
end

"""
    KinematicIndicator(phi, velocity, phi_t, dynamic_pressure, order_increment, physical)

Read the estimated errors from `sample.indicator`. The potential uses m²/s,
Euclidean velocity and the final shape increment use m/s, and the two
optional time and pressure entries use m²/s². These entries are `nothing`
without rates. The increment measures sensitivity to the last order in
the transfer of [Bateman, Swan and Taylor (2003)](@cite:Bateman2003).

With `physical=false` the errors cover omitted modes and vertical truncation
of the computed field only. With `physical=true` they rely on supplied
analytic bounds. They exclude roundoff. Outside a supplied strip the
estimate may be infinite. Invalid strip parameters raise `ArgumentError` at setup.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9));

julia> kinematic_point(f, (0,), -1).indicator.velocity
0.0
```
"""
struct KinematicIndicator{T,A}
    phi::T
    velocity::T
    phi_t::A
    dynamic_pressure::A
    order_increment::T
    physical::Bool
end

"""
    KinematicSample(phi, u, v, w, phi_t, dynamic_pressure, indicator, wet)

Read a potential `phi` (m²/s), horizontal velocities `u` and `v` (`v=0` on
a line) and upward velocity `w` (m/s). With `unsteady=true` the Eulerian
`phi_t` and Bernoulli dynamic pressure per unit density
`−phi_t − (u²+v²+w²)/2` are in m²/s², following the potential convention
of [West et al. (1987)](@cite:West1987). Otherwise both are `nothing`.
Dry grid nodes carry `wet=false` and NaNs. A dry point query raises `DomainError`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(2pi, zeros(9), zeros(9); unsteady=true);

julia> s = kinematic_point(f, (1,), -1);

julia> s.wet && iszero(s.dynamic_pressure)
true
```
"""
struct KinematicSample{T,A}
    phi::T
    u::T
    v::T
    w::T
    phi_t::A
    dynamic_pressure::A
    indicator::KinematicIndicator{T,A}
    wet::Bool
end

# Transfer the prescribed trace to a horizontal target at r by total shape
# degree. The source inverse is already contained in the HOS flat traces.
# The last order is the last diagonal of the source/target convolution.
function reference_trace(traces, rates, idx, k, r, h, rate_r)
    T = typeof(r)
    m = length(traces)
    a = at = last = plane_derivative = zero(Complex{T})
    term = polynomial = one(T)
    derivative = zero(T)
    power = one(T)
    odd = isinf(h) ? one(T) : tanh(k*h)
    for j in 0:m-1
        i = m-j
        c = traces[i][idx]
        a += polynomial*c
        last += term*c
        isnothing(rates) || (at += polynomial*rates[i][idx])
        if !iszero(rate_r)
            plane_derivative += derivative*c
            derivative += k*power*(iseven(j) ? odd : one(T))
        end
        power *= k*r/(j+1)
        term = iseven(j) ? odd*power : power
        polynomial += term
    end
    if !iszero(rate_r) && !iszero(k)
        # Both the reconstructed trace and its normalising vertical profile move.
        slope = isinf(h) ? k : k*tanh(k*(h+r))
        at += rate_r*(plane_derivative-slope*a)
    end
    a,at,abs(last)
end

# Fold both signed representatives onto the requested grid, after differentiation.
# At a self-conjugate first-axis frequency both second-axis bins are explicit.
function kinematic_bins(d::KinematicsProblem{T,D}, i, j) where {T,D}
    nx = d.sizes[1]
    ny = D == 2 ? d.sizes[2] : 1
    x = mod(i, nx)
    flip = x > nx ÷ 2
    x = flip ? nx-x : x
    y = flip ? -j : j
    stride = nx ÷ 2 + 1
    bin = 1 + x + stride*mod(y,ny)
    mirror = (x == 0 || 2x == nx) ? 1 + x + stride*mod(-y,ny) : 0
    bin, mirror, flip
end

function kinematic_strip(::Type{T}, strip) where {T}
    isnothing(strip) && return nothing
    all(name -> hasproperty(strip, name), (:width, :potential)) ||
        throw(ArgumentError("strip must be a named tuple with at least the fields width and potential"))
    width, potential = T(strip.width), T(strip.potential)
    err = T(get(strip, :coefficient_error, 0))
    isfinite(width) && width > 0 || throw(ArgumentError("strip width must be finite and positive"))
    all(x -> isfinite(x) && x >= 0, (potential,err)) || throw(ArgumentError("invalid potential bound"))
    pt = T(get(strip, :time_potential, Inf))
    et = T(get(strip, :time_coefficient_error, 0))
    pt >= 0 && isfinite(et) && et >= 0 || throw(ArgumentError("invalid time derivative bound"))
    (; width, potential, coefficient_error=err, time_potential=pt, time_coefficient_error=et)
end


function check_spectrum(a, sizes)
    check_size(a, sizes)
    all(isfinite, a) || throw(ArgumentError("surface, flat trace and rate spectra must be finite"))
end

# Preserve the input spectra, including both halves of Nyquist cosines,
# without a forward transform of the nodal values.
function KinematicField(p::KinematicsProblem{T,D}, eta, psi, fine::NTuple{D,Int},
                        eta_hat::Array{Complex{T},D}, traces::Vector{Array{Complex{T},D}};
                        rates=nothing, cutoff=nothing, reference=:crest, strip=nothing,
                        trace_origin=zero(T)) where {T,D}
    e, v = nodal_data(p, eta), nodal_data(p, psi)
    check_graph(p, e)
    r = reference_height(p, e, reference)
    origin = T(trace_origin)
    isfinite(origin) && (isinf(p.depth) || iszero(origin)) ||
        throw(ArgumentError("trace_origin must be finite and zero for a finite bed depth"))
    packed = packed_size(p.sizes)
    check_spectrum(eta_hat, packed)
    length(traces) == p.order || throw(DimensionMismatch("expected one flat trace per order"))
    all(i -> fine[i] > widemul(p.order, 2*(p.sizes[i]÷2)), 1:D) ||
        throw(ArgumentError("the padded grid must separate every harmonic through the requested order"))
    foreach(z -> check_spectrum(z, packed_size(fine)), traces)
    fft = RealTransforms(T, p.sizes)
    op = trace_workspace(p.lengths, p.sizes, p.depth, p.order, fine)
    eh = lifted(op, eta_hat)
    timed = if isnothing(rates)
        nothing
    else
        check_spectrum(rates.eta, packed)
        check_spectrum(rates.psi, packed)
        eta_t = backward!(similar(e), fft, rates.eta)
        powers = graph_powers(op, eh, p.order-1, origin)
        dt = flat_trace_rate(op, powers, traces, lifted(op, rates.eta), lifted(op, rates.psi))
        (; rates=dt, eta_t)
    end
    a = (; op, eh, ph=traces[1], traces, origin)
    field_snapshot(p, e, v, fft, a, timed, r; cutoff, reference, strip)
end

function field_snapshot(p::KinematicsProblem{T,D}, eta, psi, fft, a, timed, r;
                        cutoff, reference, strip) where {T,D}
    (; op, eh, ph, traces) = a
    full = map(n -> p.order*(n÷2), p.sizes)
    band = isnothing(cutoff) ? full : cutoff isa Integer ? ntuple(_ -> cutoff, D) : cutoff
    band isa Tuple && length(band) == D &&
        all(i -> band[i] isa Integer && 0 <= band[i] <= full[i], 1:D) ||
        throw(ArgumentError("cutoff must be an integer or a $D-tuple in 0..$full"))
    band = ntuple(i -> Int(band[i]), Val(D))
    bounds = kinematic_strip(T, strip)
    # The origin is fixed during differentiation. Only the target plane moves.
    transfer_height = r - a.origin
    rate_r = zero(T)
    rates = isnothing(timed) ? nothing : timed.rates
    if !isnothing(timed) && reference === :crest
        # At a tied maximum the largest rate is the right time derivative.
        rate_r = maximum(timed.eta_t[i] for i in eachindex(eta) if eta[i] == r)
    end
    modes, omitted = KinematicMode{T}[], KinematicMode{T}[]
    surface = Tuple{T,T,Complex{T}}[]
    potential = similar(surface)
    mean_eta, variation = real(eh[1]), zero(T)
    for idx in CartesianIndices(eh)
        i = idx[1]-1
        j = D == 2 ? signed_mode(idx[2]-1, op.fine[2]) : 0
        (i > full[1] || (D == 2 && abs(j) > full[2]) || (i == 0 && j < 0)) && continue
        kx = op.k[1][idx[1]]
        ky = D == 2 ? op.k[2][idx[2]] : zero(T)
        k = hypot(kx,ky)
        pair = iszero(k) ? 1 : 2
        if !iszero(k) && !iszero(eh[idx])
            push!(surface, (kx, ky, pair*eh[idx]))
            variation += abs(pair*eh[idx])
        end
        !iszero(k) && !iszero(ph[idx]) && push!(potential, (kx, ky, pair*ph[idx]))
        amp, at, last = reference_trace(traces, rates, idx, k, transfer_height, p.depth, rate_r)
        iszero(amp) && iszero(at) && iszero(last) && continue
        bin, mirror, flip = kinematic_bins(p, i, j)
        bedweight = (isinf(p.depth) || iszero(k)) ? one(T) : inv(1 + exp(-2k*(p.depth+r)))
        mode = KinematicMode(kx, ky, k, bedweight, pair*amp, pair*at, pair*last, bin, mirror, flip)
        push!(i <= band[1] && (D == 1 || abs(j) <= band[2]) ? modes : omitted, mode)
    end
    push!(surface, (zero(T), zero(T), complex(mean_eta)))
    push!(potential, (zero(T), zero(T), complex(real(ph[1]))))
    spectra = ntuple(_ -> similar(fft.scratch), 5)
    values = ntuple(_ -> similar(eta), 5)
    sums = ntuple(_ -> similar(eta), 5)
    work = KinematicWork(fft, spectra, values, sums, similar(eta), similar(eta),
                         Vector{NTuple{4,Complex{T}}}(undef,length(modes)))
    KinematicField(p.lengths, p.sizes, p.depth, p.gravity, p.density, p.order, r, modes,
                   omitted, surface, potential, eta, psi, abs(mean_eta)+variation,
                   mean_eta-variation, band, bounds, Val(!isnothing(timed)), work)
end

"""
    kinematics(p::KinematicsProblem, eta, psi; unsteady=false, cutoff=nothing,
               reference=:crest, strip=nothing, eta_t=nothing, psi_t=nothing)
    kinematics(domain::WaterWaveBase.PeriodicBoxDomain, eta, psi; order=5, truncation=:west, kwargs...)
    kinematics(lengths, eta, psi; depth=Inf, gravity=1, density=1, order=5,
               truncation=:west, T=nothing, kwargs...)

Recover the harmonic potential below a periodic wave. Supply nodal elevation
in m and the surface potential of [Zakharov (1968)](@cite:Zakharov1968)
in m²/s on the same uniform grid starting at zero. When supplying lengths,
`T=nothing` infers the floating-point type from the two arrays.
The default reference is the highest sampled node. A fixed height such as
zero is also allowed.
The graph transfer of [Bateman, Swan and Taylor (2003)](@cite:Bateman2003)
is truncated through shape degree `order-1`. The integer or tuple `cutoff`
limits retained mode indices per axis, up to `order * (N ÷ 2)`.

For an unsteady snapshot supply both nodal rates `eta_t` (m/s) and `psi_t`
(m²/s²), or let the surface equations compute them. For computed rates,
`truncation=:west` truncates both equations at the requested order as in
[West et al. (1987)](@cite:West1987), while `truncation=:dommermuth_yue` retains
full products of the truncated vertical velocity as in
[Dommermuth and Yue (1987)](@cite:Dommermuth1987).
The rate along the moving surface satisfies `psi_t = χ(x, η) + w(x, η) η_t`,
where `χ = φ_t` is the Eulerian rate at a fixed point and `w` is vertical velocity.
The elevation rate uses the surface flux convention of
[Craig and Sulem (1993)](@cite:Craig1993).
At tied crests the largest elevation rate gives the right derivative. The optional named tuple
`strip` supplies a positive width (m), a potential bound `potential` (m²/s)
and optionally `coefficient_error`, `time_potential` and `time_coefficient_error`
on the reference plane. Shape errors must be included in those bounds.

Mismatched arrays raise `DimensionMismatch`, invalid options raise
`ArgumentError` and a surface or reference below the bed raises `DomainError`.
Loading HighOrderSpectral adds `kinematics(problem, state; ...)`.

```jldoctest
julia> using InternalWaveKinematics

julia> x = (0:8) .* (2pi/9);

julia> f = kinematics(2pi, zero(x), sin.(x); order=1);

julia> kinematic_point(f, (0,), -1).u ≈ exp(-1)
true
```
"""
function kinematics(p::KinematicsProblem{T,D}, eta::AbstractArray{<:Real}, psi::AbstractArray{<:Real};
                    unsteady::Bool=false, cutoff=nothing, reference=:crest, strip=nothing,
                    eta_t=nothing, psi_t=nothing) where {T,D}
    unsteady || (isnothing(eta_t) && isnothing(psi_t)) ||
        throw(ArgumentError("surface rates require unsteady=true"))
    e, v = nodal_data(p, eta), nodal_data(p, psi)
    check_graph(p, e)
    r = reference_height(p, e, reference)
    # In deep water a common vertical translation cancels at every degree.
    # Invert directly on the recovery plane to avoid subtracting large traces.
    origin = isinf(p.depth) && p.order > 1 ? r : zero(T)
    fft = RealTransforms(T, p.sizes)
    a = trace_data(p, fft, e, v; origin)
    timed = unsteady ? surface_trace_rates(p, fft, a, eta_t, psi_t) : nothing
    field_snapshot(p, e, v, fft, a, timed, r; cutoff, reference, strip)
end

function kinematics(domain::B.PeriodicBoxDomain, eta, psi; order=5, truncation=:west, kwargs...)
    kinematics(KinematicsProblem(domain; order, truncation), eta, psi; kwargs...)
end

function kinematics(lengths::Union{Real,Tuple}, eta, psi; depth=Inf, gravity=1, density=1,
                    order=5, truncation=:west, T=nothing, kwargs...)
    p = data_problem(lengths, eta, psi; depth, gravity, density, order, truncation, T)
    kinematics(p, eta, psi; kwargs...)
end
