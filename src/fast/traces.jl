# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Dommermuth and Yue (1987), Eqs. (2.4) to (2.12). Pair each vertical
# symbol D_j / scale^j with (scale * eta)^j / j! to avoid forming high
# dimensional powers separately.
function trace_workspace(lengths::Union{NTuple{1,T},NTuple{2,T}}, sizes, depth, order, fine) where {T}
    D = length(lengths)
    fft = RealTransforms(T, fine)
    k = wavenumbers(lengths, fine)
    degree = Array{Int}(undef, packed_size(fine))
    radial = Array{T}(undef, size(degree))
    for idx in CartesianIndices(radial)
        degree[idx] = mode_degree(idx, sizes, fine)
        radial[idx] = D == 1 ? k[1][idx[1]] : hypot(k[1][idx[1]], k[2][idx[2]])
    end
    scale = max(one(T), maximum(radial))
    isfinite(scale) || throw(ArgumentError("nonfinite wavenumber, rescale the horizontal lengths"))
    ratio = radial ./ scale
    vertical = [isinf(depth) ? ratio : ratio .* tanh.(radial .* depth)]
    order >= 2 && push!(vertical, ratio .* ratio)
    for j in 3:order
        push!(vertical, vertical[j-2] .* vertical[2])
    end
    (; sizes, fine, fft, k, degree, scale, vertical, field=zeros(T, fine))
end

function lifted(op, spectrum)
    lift_spectrum!(similar(op.fft.scratch), spectrum, op.sizes)
end

function nodal_spectrum(fft, values)
    forward!(similar(fft.scratch), fft, values)
end

function graph_powers(op, eta_hat, order, origin=0)
    # The first bin is the normalized mean. Preserve the physical spectrum
    # for geometry, horizontal derivatives and the gravity contribution.
    if !iszero(origin)
        eta_hat = copy(eta_hat)
        eta_hat[1] -= origin
    end
    q = [backward!(similar(op.field), op.fft, eta_hat)]
    q[1] .*= op.scale
    for j in 2:order
        push!(q, q[end] .* q[1] ./ j)
    end
    q
end

function vertical_values!(op, spectrum, j)
    @. op.fft.scratch = op.vertical[j] * spectrum
    backward!(op.field, op.fft, op.fft.scratch)
end

function trace_spectrum(op, values, degree)
    a = nodal_spectrum(op.fft, values)
    # Products of degree m can occupy at most m input bands. Roundoff
    # beyond this band would be amplified by later derivatives.
    for i in eachindex(a)
        op.degree[i] > degree && (a[i] = 0)
    end
    a
end

# The first entry is the prescribed surface potential, of total degree one.
function compute_flat_traces(op, powers, psi_hat, order)
    traces = [psi_hat]
    for m in 2:order
        value = zero(op.field)
        for j in 1:m-1
            d = vertical_values!(op, traces[m-j], j)
            @. value -= powers[j] * d
        end
        push!(traces, trace_spectrum(op, value, m))
    end
    traces
end

function flat_trace_rate(op, powers, traces, eta_t_hat, psi_t_hat)
    rates = [psi_t_hat]
    length(traces) == 1 && return rates
    eta_t = backward!(similar(op.field), op.fft, eta_t_hat)
    eta_t .*= op.scale
    for m in 2:length(traces)
        value = zero(op.field)
        for j in 1:m-1
            d = vertical_values!(op, rates[m-j], j)
            @. value -= powers[j] * d
            d = vertical_values!(op, traces[m-j], j)
            if j == 1
                @. value -= eta_t * d
            else
                @. value -= eta_t * powers[j-1] * d
            end
        end
        push!(rates, trace_spectrum(op, value, m))
    end
    rates
end

function trace_data(p, fft, eta, psi; origin=zero(eltype(eta)),
                    fine=padded_sizes(eltype(eta), p.sizes, p.order, p.truncation))
    op = trace_workspace(p.lengths, p.sizes, p.depth, p.order, fine)
    eh = lifted(op, nodal_spectrum(fft, eta))
    ph = lifted(op, nodal_spectrum(fft, psi))
    powers = graph_powers(op, eh, p.order-1, origin)
    traces = compute_flat_traces(op, powers, ph, p.order)
    (; op, eh, ph, powers, traces, origin)
end

function compute_flat_traces(lengths, depth, order, eta_phys, psi_phys)
    p = data_problem(lengths, eta_phys, psi_phys; depth, order)
    T = typeof(p.depth)
    trace_data(p, RealTransforms(T, p.sizes), nodal_data(p, eta_phys), nodal_data(p, psi_phys)).traces
end

function compute_flat_trace_rates(lengths, depth, order, eta_phys, psi_phys,
                                  eta_t=nothing, psi_t=nothing; gravity=1, truncation=:west)
    p = data_problem(lengths, eta_phys, psi_phys; depth, order, gravity, truncation)
    T = typeof(p.depth)
    fft = RealTransforms(T, p.sizes)
    a = trace_data(p, fft, nodal_data(p, eta_phys), nodal_data(p, psi_phys))
    surface_trace_rates(p, fft, a, eta_t, psi_t).rates
end

function horizontal_derivative(op, spectrum, axis)
    for idx in CartesianIndices(spectrum)
        op.fft.scratch[idx] = im * op.k[axis][idx[axis]] * spectrum[idx]
    end
    backward!(similar(op.field), op.fft, op.fft.scratch)
end

function project_values(op, v)
    coarse = similar(op.fft.scratch, packed_size(op.sizes))
    restrict_spectrum!(coarse, forward!(op.fft.scratch, op.fft, v), op.sizes)
end

# West et al. (1987), Eqs. (6), (11) to (16) and (19). The vertical
# derivative contributes one extra power of k, missing in printed Eq. (17).
# Dommermuth and Yue (1987), Eq. (2.8), retain the full products of the
# truncated speed. Their square times the slope square has degree 2M+2.
function surface_rates(p, a)
    (; op, eh, ph, powers, traces) = a
    m = p.order
    if isinf(p.depth) && real(eh[1]) != a.origin && m > 1
        # Centre the surface speed separately from the recovery plane.
        powers = graph_powers(op, eh, m-1, real(eh[1]))
        traces = compute_flat_traces(op, powers, ph, m)
    end
    slope2, cross, speed2 = ntuple(_ -> zero(op.field), 3)
    for axis in eachindex(p.sizes)
        ex = horizontal_derivative(op, eh, axis)
        px = horizontal_derivative(op, ph, axis)
        @. slope2 += ex * ex
        @. cross += ex * px
        @. speed2 += px * px
    end
    w = [zero(op.field) for _ in 1:m]
    for i in 1:m, j in 0:m-i
        d = vertical_values!(op, traces[i], j+1)
        if j == 0
            @. w[i] += op.scale * d
        else
            @. w[i+j] += op.scale * powers[j] * d
        end
    end
    e = zero(op.field)
    b = backward!(similar(op.field), op.fft, eh)
    b .*= -p.gravity
    if p.truncation === :west
        for i in 1:m
            e .+= w[i]
            i+2 <= m && (@. e += slope2 * w[i])
        end
        if m >= 2
            e .-= cross
            @. b -= speed2 / 2
        end
        for i in 1:m÷2, j in i:m-i
            divisor = i == j ? 2 : 1
            if i+j+2 <= m
                @. b += (1+slope2) * w[i] * w[j] / divisor
            else
                @. b += w[i] * w[j] / divisor
            end
        end
    else
        total = sum(w)
        @. e = (1+slope2) * total - cross
        @. b += ((1+slope2) * total * total - speed2) / 2
    end
    de = project_values(op, e)
    p.truncation === :west && (de[1] = 0)
    de, project_values(op, b)
end

function surface_trace_rates(p, fft, a, eta_t, psi_t)
    if isnothing(eta_t) && isnothing(psi_t)
        de, dp = surface_rates(p, a)
        et = backward!(similar(a.op.field, p.sizes), fft, de)
    elseif !isnothing(eta_t) && !isnothing(psi_t)
        et = nodal_data(p, eta_t)
        de = nodal_spectrum(fft, et)
        dp = nodal_spectrum(fft, nodal_data(p, psi_t))
    else
        throw(ArgumentError("supply both eta_t and psi_t, or neither"))
    end
    rates = flat_trace_rate(a.op, a.powers, a.traces, lifted(a.op, de), lifted(a.op, dp))
    (; rates, eta_t=et)
end


# For horizontal graphs no modes interact. Cancel the common growing
# exponential before dividing the two power series. With w=exp(-2kh),
# the quotient is [exp(k(b-a)λ)+w exp(-k(b+a)λ)]/[1+w exp(-2kaλ)].
# In particular a deep-water transfer then needs only the series of
# exp(k(b-a)λ). Repeated transformations of constant-height products
# would feed roundoff at high wavenumbers into the next derivative.
function parallel_transfer(p, a, b, v::Array{T,D}) where {T,D}
    fft = RealTransforms(T, p.sizes)
    input = nodal_spectrum(fft, v)
    k = wavenumbers(p.lengths, p.sizes)
    n = p.order-1
    plane = [similar(input) for _ in 1:n]
    target = [similar(input) for _ in 1:n]
    denominator, source, result = ntuple(_ -> Vector{T}(undef,n), 3)
    for idx in CartesianIndices(input)
        κ = D == 1 ? k[1][idx[1]] : hypot(k[1][idx[1]], k[2][idx[2]])
        w = isinf(p.depth) ? zero(T) : exp(-2κ*p.depth)
        plus = inv(1+w)
        minus = w*plus
        reflected = minus
        inverse = one(T)
        for m in 1:n
            plus *= κ*(b-a)/m
            minus *= -κ*(b+a)/m
            inverse *= -κ*a/m
            reflected *= -2κ*a/m
            denominator[m] = reflected
            s = inverse - reflected
            t = plus + minus - reflected
            for j in 1:m-1
                s -= denominator[j]*source[m-j]
                t -= denominator[j]*result[m-j]
            end
            source[m], result[m] = s, t
            plane[m][idx] = s * input[idx]
            target[m][idx] = t * input[idx]
        end
    end
    plane_traces, terms = [copy(v)], [copy(v)]
    potential = copy(v)
    for m in 1:n
        push!(plane_traces, backward!(similar(v), fft, plane[m]))
        if a == b
            push!(terms, zero(v))
        else
            push!(terms, backward!(similar(v), fft, target[m]))
            potential .+= terms[end]
        end
    end
    (; potential, terms, plane_traces)
end

"""
    h2_transfer(eta1, eta2, psi, lengths; depth=Inf, order=5)

Transfer a Neumann-bed harmonic potential from the graph `eta1` to `eta2`.
Supply matching real nodal arrays on a periodic line or rectangle, with no
repeated endpoint. Heights, periods and depth are in m and `psi` in m²/s.
A scalar height denotes a constant graph. The result contains `potential`,
`terms` and `plane_traces`, all on the original grid. Entry `m+1` of either
list is the coefficient of degree `m` in a common scaling of both heights.

The definition is Eq. (19) of [Bateman, Swan and Taylor (2003)](@cite:Bateman2003).
Their printed Eq. (22) uses the target twice. Here the negative recursion
of [Dommermuth and Yue (1987)](@cite:Dommermuth1987), Eq. (2.5b), first inverts
the source evaluation. Inspect the terms for loss of convergence. A target
above the surface requires analytic continuation. For comparison,
[Nicholls and Shen (2009)](@cite:Nicholls2009), Theorem 3.1, bound the
coefficients of a transformed field expansion for a single deformation.
Invalid orders, nonfinite data and incompatible dimensions raise `ArgumentError`
or `DimensionMismatch`. Either graph below the bed raises `DomainError`.

```jldoctest
julia> using InternalWaveKinematics

julia> r = h2_transfer(0, 0.1, [1., 0., -1., 0.], 2pi; order=2);

julia> r.terms[2][1] ≈ 0.1 && r.terms[3][1] ≈ 0.005
true
```
"""
function h2_transfer(eta1, eta2, psi::AbstractArray{<:Real}, lengths; depth=Inf, order=5)
    order isa Int && 0 <= order <= typemax(Int)-2 || throw(ArgumentError("shape order must be a nonnegative integer"))
    source = eta1 isa Real ? fill(eta1, size(psi)) : eta1
    target = eta2 isa Real ? fill(eta2, size(psi)) : eta2
    m = order+1
    T = float(promote_type(eltype(source), eltype(target), eltype(psi)))
    p = KinematicsProblem(size(psi), lengths; depth, order=m, T)
    a, b, v = nodal_data(p, source), nodal_data(p, target), nodal_data(p, psi)
    check_graph(p, a)
    check_graph(p, b)
    if all(==(first(a)), a) && all(==(first(b)), b)
        return parallel_transfer(p, first(a), first(b), v)
    end
    # A multiple of the input size lets us sample all harmonics of each
    # product on the original nodes after the last multiplication.
    stride = m+1
    fine = map(n -> Int(widemul(n,stride)), p.sizes)
    fft = RealTransforms(T, p.sizes)
    (; op, traces, ph) = trace_data(p, fft, a, v; fine)
    nodes = map(n -> 1:stride:n, fine)
    plane_traces = [copy(v)]
    for i in 2:m
        value = backward!(op.field, op.fft, traces[i])
        push!(plane_traces, value[nodes...])
    end
    terms = [copy(v)]
    potential = copy(v)
    if a == b
        # The target evaluation cancels its inverse at every positive degree.
        append!(terms, (zero(v) for _ in 1:order))
        return (; potential, terms, plane_traces)
    end
    # Keep the reported plane traces at z=0. The deep-water transfer itself
    # depends only on the two heights relative to a common vertical origin.
    shift = isinf(p.depth) ? sum(a)/length(a) : zero(T)
    if !iszero(shift)
        powers = graph_powers(op, lifted(op, nodal_spectrum(fft, a .- shift)), order)
        traces = compute_flat_traces(op, powers, ph, m)
        b = b .- shift
    end
    q = graph_powers(op, lifted(op, nodal_spectrum(fft, b)), order)
    for i in 2:m
        value = backward!(similar(op.field), op.fft, traces[i])
        for j in 1:i-1
            d = vertical_values!(op, traces[i-j], j)
            @. value += q[j] * d
        end
        push!(terms, value[nodes...])
        potential .+= terms[end]
    end
    (; potential, terms, plane_traces)
end

"""
    transfer_radius(k, a, depth)

Return the dimensionless convergence radius in the common height scale
for a mode of wavenumber `k` (rad/m) transferred between distinct constant
graphs. The denominator of the transfer defined by
[Bateman, Swan and Taylor (2003)](@cite:Bateman2003) is `cosh(k(depth+λa))`.
Its nearest zero gives the radius for source height `a` and depth in m.
A source at zero (`a = 0`) or deep water gives `Inf`. Identical graphs give
the identity independently of this test. A nonpositive wavenumber or depth,
or nonfinite wavenumber or source height, raises `DomainError`.

```jldoctest
julia> using InternalWaveKinematics

julia> transfer_radius(2, 0.6, 1) > 1 > transfer_radius(2, 1.5, 1)
true
```
"""
function transfer_radius(k::Real, a::Real, depth::Real)
    k, a, depth = float.(promote(k, a, depth))
    isfinite(k) && k > 0 || throw(DomainError(k, "wavenumber must be finite and positive"))
    depth > 0 || throw(DomainError(depth, "depth must be positive"))
    isfinite(a) || throw(DomainError(a, "source height must be finite"))
    T = typeof(k)
    (iszero(a) || isinf(depth)) && return T(Inf)

    # The pole distance is hypot(depth, π/(2k)) / |a|. Use a common
    # binary exponent for the two components so neither 1/k nor k*|a|
    # has to be representable. Scale back only after dividing by |a|.
    mk, ek = frexp(k)
    ma, ea = frexp(abs(a))
    mh, eh = frexp(depth)
    e = max(eh, -ek)
    realpart = ldexp(mh, eh-e)
    imagpart = ldexp(T(pi)/(2mk), -ek-e)
    ldexp(hypot(realpart, imagpart)/ma, e-ea)
end

# Near the circle, recover the sign from the original inputs, including
# both words of a double-double. Round the squared gap only after testing it.
function _exact_disc(inputs, ::Type{T}) where T
    ell, z_star, z_crest, d = map(inputs) do x
        _exact_rational(x isa Union{Integer,Rational,AbstractFloat} ? x : T(x))
    end
    h = z_crest - z_star
    r2 = ell^2 + h^2
    gap = r2 - 2d*h
    critical_d = h > 0 ? T(r2/(2h)) : T(Inf)
    (; value=T(gap), inside=gap < 0, critical_d)
end

"""
    disc_criterion(ell, z_star, z_crest, d)

Test a singularity at height `z_star`, displaced horizontally by `ell`
against the open vertical Taylor disc centred `d` below `z_crest`.
All lengths are in m. The result gives squared distance minus squared
radius (`value`, m²), strict membership (`inside`) and the threshold
`critical_d` in m. Membership excludes the boundary. Use `inside` even
when the squared gap is too small or large to represent in `value`.
Check each periodic image. Equality alone does not decide convergence.
See the periodic poles in
[Wilkening and Vasan (2015)](@cite:Wilkening2015), Eq. (3.23).
Nonfinite inputs or a negative radius raise `DomainError`.

```jldoctest
julia> using InternalWaveKinematics

julia> disc_criterion(pi/4, 0.12, 0.225, 3.6).inside
true
```
"""
function disc_criterion(ell::Real, z_star::Real, z_crest::Real, d::Real)
    inputs = (ell, z_star, z_crest, d)
    ell, z_star, z_crest, d = float.(promote(inputs...))
    T = typeof(d)
    all(isfinite, (ell, z_star, z_crest, d)) && d >= 0 ||
        throw(DomainError(d, "use finite coordinates and a nonnegative disc radius"))
    dz = z_star - z_crest
    # Compare dimensionless quantities before restoring the squared units.
    # A very large or small squared clearance may itself be unrepresentable.
    a = isfinite(dz) ? max(abs(ell),abs(dz)) : max(abs(ell),abs(z_star),abs(z_crest))
    # Rounding a large common height before subtraction can change even
    # a small integer separation. Preserve that difference exactly.
    if z_star != inputs[2] || z_crest != inputs[3]
        return _exact_disc(inputs, T)
    end
    iszero(a) && return (; value=zero(d), inside=false, critical_d=T(Inf))
    x = ell/a
    y = isfinite(dz) ? dz/a : z_star/a - z_crest/a
    r2 = x*x + y*y
    # Divide by a*s so even a large test radius does not erase r2.
    s = max(a,d)
    gap = (a/s)*r2 + 2*(d/s)*y
    # The two scaled terms are bounded by 5 and 4. Allow for rounding
    # in both terms, and for loss of relative accuracy at tiny scales.
    if abs(gap) <= 32eps(T) || a < floatmin(T)/eps(T)
        return _exact_disc(inputs, T)
    end
    critical_d = dz < 0 ? (a/(-2y))*r2 : T(Inf)
    value = a < 1 ? (gap*a)*s : (gap*s)*a
    (; value, inside=gap < 0, critical_d)
end

function fit_profile(k, z, h, r)
    iszero(k) && return one(k)
    v = exp(k*(z-r))
    isinf(h) ? v : v * ((1+exp(-2k*(z+h)))/(1+exp(-2k*(r+h))))
end

function fit_inputs(::Type{T}, eta, psi, reference, depth, periods, cols) where {T}
    size(eta) == size(psi) || throw(DimensionMismatch("eta and psi must have the same size"))
    0 < cols <= length(eta) || throw(ArgumentError("need at least one sample per unknown coefficient"))
    h, r = T(depth), T(reference)
    h > 0 && isfinite(r) && r >= -h || throw(ArgumentError("invalid depth or reference plane"))
    all(v -> isfinite(v) && v > 0, periods) || throw(ArgumentError("periods must be finite and positive"))
    all(z -> isfinite(z) && z >= -h, eta) && all(isfinite, psi) ||
        throw(ArgumentError("sample heights must be finite and above the bed, and potentials finite"))
    h, r, Matrix{T}(undef, length(eta), cols)
end

function fit_coordinate(x, L::T) where {T}
    y = T(x)
    isfinite(y) || throw(ArgumentError("sample coordinates must be finite"))
    rem(y,L)/L
end

function fit_coefficients(A::Matrix{T}, psi, profiles) where {T}
    all(isfinite, A) || throw(ArgumentError("nonfinite basis, check the nodes or move the reference plane"))
    v = vec(Array{T}(psi))
    # The factorization overwrites its input in the native path. Retain
    # the original design matrix to measure the actual nodal residual.
    factor = T <: Union{Float32,Float64} ? qr!(copy(A)) : qr(A)
    R = UpperTriangular(factor.R)
    scale = opnorm(R, 1)
    # The QR diagonal measures the part orthogonal to earlier columns.
    # Compare with the unmodulated vertical profile as well. A lone sine
    # sampled at its zeros can otherwise have condition number one.
    all(i -> abs(R[i,i]) > max(eps(T)*scale,8eps(T)*profiles[i]), axes(R,1)) ||
        throw(ArgumentError("the modal fit is rank deficient at this precision"))
    condition = scale * opnorm(R \ Matrix{T}(I, size(R)...), 1)
    c = factor \ v
    (; c, residual_max=norm(A*c-v, Inf), condition)
end

"""
    modal_fit(x, eta, psi, K; L=nothing, depth=Inf, reference=0, symmetric=false)
    modal_fit(xs, ys, eta, psi, band; lengths=nothing, depth=Inf, reference=0)

Fit a real harmonic potential to surface data by QR least squares using the
vertical profiles in [Dommermuth and Yue (1987)](@cite:Dommermuth1987),
Eqs. (2.9), (2.11) and (2.12). Positions, elevations, periods, depth and the
reference plane use m. With `L=nothing` or `lengths=nothing`, each period is
`2π` in the floating-point type inferred from the data.
Amplitudes and `residual_max` use m²/s. The dimensionless
`condition` is the one-norm condition number of the triangular QR factor.
Closely spaced samples can make this number large even when the nodal
residual is small. Check it before trusting individual coefficients.

On a line `c[1]` is the mean and `c[j+1]` and `s[j]` multiply the cosine and
sine of harmonic `j` on the reference plane. Set `symmetric=true` for a purely
odd potential, as for a symmetric gravity wave with the crest at zero
[Clamond and Dutykh (2018)](@cite:Clamond2018b). At period `2π` and reference zero, use `Harmonics(fit.c, fit.s)`.
On a rectangle pass coordinate vectors along the two axes of matching matrices
or one coordinate pair per observation. The dictionary `modes` holds signed
complex Fourier coefficients through the rectangular `band`, with both partners
of each conjugate pair. Invalid bands, insufficient or rank-deficient data and
inconsistent shapes raise `ArgumentError` or `DimensionMismatch`.

```jldoctest
julia> using InternalWaveKinematics

julia> x = (0:8) .* (2pi/9);

julia> fit = modal_fit(x, zero(x), sin.(x), 2; symmetric=true);

julia> fit.s[1] ≈ 1 && fit.residual_max < 1e-14
true
```
"""
function modal_fit(x::AbstractVector, eta::AbstractVector, psi::AbstractVector, K::Integer;
                   L=nothing, depth=Inf, reference=0, symmetric=false)
    length(x) == length(eta) || throw(DimensionMismatch("supply one x per sample"))
    0 <= K <= length(x) || throw(ArgumentError("invalid number of harmonics"))
    T = float(promote_type(eltype(x), eltype(eta), eltype(psi)))
    L = isnothing(L) ? 2T(pi) : T(L)
    h, r, A = fit_inputs(T, eta, psi, reference, depth, (L,), symmetric ? K : 2K+1)
    profiles = zeros(T,size(A,2))
    for (i, (xi, z)) in enumerate(zip(x, eta))
        u = fit_coordinate(xi,L)
        symmetric || (A[i,1] = one(T))
        for j in 1:K
            k = 2T(pi)*j/L
            v = fit_profile(k, T(z), h, r)
            sn, cs = sincospi(2rem(j*u,one(T)))
            profiles[end-K+j] = hypot(profiles[end-K+j],v)
            if !symmetric
                A[i,j+1] = v*cs
                profiles[j+1] = profiles[end-K+j]
            end
            A[i,end-K+j] = v*sn
        end
    end
    fit = fit_coefficients(A, psi, profiles)
    c = symmetric ? zeros(T,K+1) : fit.c[1:K+1]
    s = fit.c[end-K+1:end]
    (; c, s, fit.residual_max, fit.condition, reference=r, L, depth=h)
end

function modal_fit(xs, ys, eta, psi, band::NTuple{2,Int};
                   lengths=nothing, depth=Inf, reference=0)
    all(j -> 0 <= j <= length(eta), band) || throw(ArgumentError("invalid Fourier band"))
    T = float(promote_type(eltype(xs), eltype(ys), eltype(eta), eltype(psi)))
    lengths = isnothing(lengths) ? (2T(pi), 2T(pi)) : Tuple(T.(lengths))
    length(lengths) == 2 || throw(DimensionMismatch("supply two periods"))
    grid = size(eta) == (length(xs), length(ys))
    grid || length(xs) == length(ys) == length(eta) ||
        throw(DimensionMismatch("supply grid axes or one coordinate pair per observation"))
    h, r, A = fit_inputs(T, eta, psi, reference, depth, lengths, (2band[1]+1)*(2band[2]+1))
    keys = [(i,j) for i in 0:band[1] for j in -band[2]:band[2] if i > 0 || j > 0]
    ux = [fit_coordinate(x,lengths[1]) for x in xs]
    uy = [fit_coordinate(y,lengths[2]) for y in ys]
    profiles = zeros(T,size(A,2))
    A[:,1] .= one(T)
    for (b, (i,j)) in enumerate(keys)
        kx, ky = 2T(pi)*i/lengths[1], 2T(pi)*j/lengths[2]
        k = hypot(kx,ky)
        for (row, z) in enumerate(eta)
            x = ux[grid ? mod1(row,length(xs)) : row]
            y = uy[grid ? cld(row,length(xs)) : row]
            sn, cs = sincospi(2rem(i*x+j*y,one(T)))
            v = fit_profile(k, T(z), h, r)
            profiles[2b] = hypot(profiles[2b],v)
            A[row,2b], A[row,2b+1] = v*cs, v*sn
        end
        profiles[2b+1] = profiles[2b]
    end
    fit = fit_coefficients(A, psi, profiles)
    modes = Dict{Tuple{Int,Int},Complex{T}}((0,0) => complex(fit.c[1]))
    for (b, (i,j)) in enumerate(keys)
        a = complex(fit.c[2b], -fit.c[2b+1])/2
        modes[(i,j)], modes[(-i,-j)] = a, conj(a)
    end
    (; modes, fit.residual_max, fit.condition, reference=r, lengths, depth=h)
end
