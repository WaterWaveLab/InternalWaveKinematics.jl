# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function _mode_number(k, length_unit)
    m = _to_arb(k) * length_unit
    isfinite(m) || throw(ArgumentError("nonfinite modal index"))
    i = round(Int, BigFloat(midpoint(m)))
    _magbound(m - i) < 1 // 4 ||
        throw(ArgumentError("cannot identify the periodic Fourier index for wavenumber $k"))
    i
end

# Transfer a crest-referenced potential to still water. Factoring the
# exponentials avoids a quotient of enormous hyperbolic cosines.
function _to_still_water(κ, h, r)
    (iszero(κ) || iszero(r)) && return Arb(1)
    weight = exp(-κ * r)
    isinf(h) && return weight
    weight * (1 + exp(-2κ*h)) / (1 + exp(-2κ*(h+r)))
end

# Fast storage uses one representative Re(a exp(i k⋅x)) for each pair.
# The spectral dictionaries instead store a/2 and its conjugate at ±k.
function _snapshot_spectrum(modes, scale, h, reference=nothing)
    spectrum = Dict{ModeKey,Acb}()
    for (kx, ky, a) in modes
        i = _mode_number(kx, scale[1])
        j = length(scale) == 1 ? 0 : _mode_number(ky, scale[2])
        b = _to_acb(a)
        isfinite(b) || throw(ArgumentError("nonfinite snapshot coefficient at ($i,$j)"))
        iszero(b) && continue
        if iszero(i) && iszero(j)
            addmode!(spectrum, (0,0), Acb(real(b)))
            continue
        end
        if !isnothing(reference)
            κ = length(scale) == 1 ? Arb(abs(i))/scale[1] : frequency((i,j), scale)
            b *= _to_still_water(κ, h, reference)
        end
        addmode!(spectrum, (i,j), b/2)
        addmode!(spectrum, (-i,-j), conj(b)/2)
    end
    spectrum
end

function _snapshot_data(field)
    scale = map(L -> _to_arb(L) / (2Arb(π)), field.lengths)
    h = _to_arb(field.depth)
    r = _to_arb(field.reference)
    eta = _snapshot_spectrum(field.eta_modes, scale, h)
    psi = _snapshot_spectrum(field.psi_modes, scale, h)
    modes = ((m.kx, m.ky, m.a) for m in field.modes)
    trial = _snapshot_spectrum(modes, scale, h, r)
    (; scale, h, eta, psi, trial)
end

function _line_series(a, factor=Arb(1))
    n = maximum((k[1] for k in keys(a)); init=0)
    c, s = zeros(Arb, n+1), zeros(Arb, n)
    c[1] = real(get(a, (0,0), Acb(0))) * factor
    for ((i,_), b) in a
        i > 0 || continue
        c[i+1] = 2real(b) * factor
        s[i] = -2imag(b) * factor
    end
    Harmonics(c, s)
end

_bandwidth(a) = ntuple(i -> maximum((abs(k[i]) for k in keys(a)); init=0), 2)

"""
    certify_field(field::KinematicField{T,1}; n=512, σ=1//4, sample_count=n)
    certify_field(field::KinematicField{T,2}; band=nothing, Q=nothing, degree=14,
                  extra=(0,0,0), refinement=0, density=1)

Bound the velocity error of a retained modal snapshot. The supplied
surface and potential Fourier coefficients define the exact periodic
data for this calculation. The enclosure excludes errors from prior
time evolution, preparation of those data and floating-point evaluation
of the fast sampler. Reconstruct the integer modes, transfer the trial
from `field.reference` to `z = 0` and enclose all these operations at
`setprecision(Arb, bits)` with [Johansson (2017)](@cite:Johansson2017)
balls. The measured error includes the effect of discarding modes.

In one horizontal dimension the length unit is `length_scale = L/(2π)`.
The coordinates, elevation and bed depth are multiplied by
`depth_scale = 2π/L`, giving period `2π`. The potential is unchanged,
so differentiation in physical coordinates multiplies a velocity by
`velocity_scale = 2π/L`. Return `cert, grid, trial`, those scales and
the outward physical speed bound `graph_physical`. At local physical
depth `s`, use `bounds_at_depth(cert, depth_scale*s).best` and multiply
by `velocity_scale`.

For combined potential and rate bounds with [`certify_kinematics_1d`](@ref),
write `k₀ = 2π/L`. Divide both the physical Eulerian potential-rate
trace and its trial by `k₀²` before certifying them on the normalized
graph. Multiply the returned velocities by `k₀`, Hessians, pressure and
potential rate by `k₀²`, and Eulerian and material accelerations by `k₀³`.
The same factors apply to their error bounds.

In two horizontal dimensions the physical periods are `2π .* scale`.
Return `cert, geometry, trial, graph_physical` with no conversion.
By default the band covers the trace and retained trial and the grid
resolves the full product. The controls of [`certify_1d`](@ref) and
[`certify_2d`](@ref) apply. Invalid indices or nonfinite coefficients
raise `ArgumentError`. An unresolved graph, aliasing or a failed
depth check raises `ErrorException`.

```jldoctest
julia> using InternalWaveKinematics

julia> f = kinematics(10.0, zeros(9), zeros(9); order=1);

julia> r = certify_field(f; n=64);

julia> iszero(r.graph_physical) && 0.62 < r.velocity_scale < 0.63
true
```
"""
function certify_field(field::KinematicField{T,1}; n=512, σ=1//4, sample_count=n) where T
    a = _snapshot_data(field)
    length_scale = a.scale[1]
    k0 = inv(length_scale)
    depth = isinf(a.h) ? a.h : k0 * a.h
    surface = eulerian(_line_series(a.eta, k0), _line_series(a.psi), depth)
    grid = prepare(surface, n)
    trial = _line_series(a.trial)
    cert = certify_1d(grid, trial; σ, sample_count)
    (; cert, grid, trial, length_scale, velocity_scale=k0, depth_scale=k0,
       graph_physical=_hi(k0 * cert.graph))
end

function certify_field(field::KinematicField{T,2}; band=nothing, Q=nothing,
                       degree=14, extra=zero3(), refinement=0, density=1) where T
    a = _snapshot_data(field)
    if isnothing(band)
        band = max.(_bandwidth(a.psi), _bandwidth(a.trial))
    end
    if isnothing(Q)
        extent = band .+ _bandwidth(a.eta)
        Q = ntuple(i -> nextprod((2,3,5), max(8, 2extent[i] + 1)), 2)
    end
    g = geometry(a.eta, a.scale, a.h, Q)
    cert = certify_2d(g, a.psi, a.trial; band, degree, extra, refinement, density)
    (; cert, geometry=g, trial=a.trial, graph_physical=cert.graph)
end

"""
    certify_hos(problem, state; unsteady=false, cutoff=nothing,
                reference=:crest, strip=nothing, kwargs...)

Load `HighOrderSpectral` to activate `InternalWaveKinematicsHOSExt`.
Its method constructs a [`KinematicField`](@ref) from the supplied
surface, using the specified reference height and cutoff. Further
keywords pass to [`certify_field`](@ref). The same outward
[Johansson (2017)](@cite:Johansson2017) bounds at
`setprecision(Arb, bits)` apply to this snapshot. The one-dimensional
calculation uses a `2π` period, the two-dimensional one uses physical
periods `2π .* scale`, and both return `graph_physical`.
Calling without the extension raises `MethodError`. Invalid options
and unresolved covers propagate the errors of the two underlying calls.

```jldoctest
julia> using InternalWaveKinematics

julia> certify_hos isa Function
true
```
"""
function certify_hos end
