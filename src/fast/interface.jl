# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function point_coordinates(point, ::Val{D}) where {D}
    point isa Union{Tuple,AbstractVector} && length(point) == D+1 ||
        throw(DimensionMismatch("give $D horizontal coordinates followed by height"))
    ntuple(i -> point[i], Val(D)), point[end]
end

function surface_pair(state)
    if state isa NamedTuple && hasproperty(state, :eta) && hasproperty(state, :psi)
        return state.eta, state.psi
    elseif state isa Tuple && length(state) == 2
        return state
    end
    throw(ArgumentError("state must be (eta, psi) or a named tuple with eta and psi"))
end

"""
    subsurface_velocity(field::KinematicField, points; method=:modal, kwargs...)
    subsurface_velocity(p::KinematicsProblem, state, points; reference=:crest,
                        cutoff=nothing, strip=nothing, kwargs...)

Return a vector of velocities in m/s, one per wet coordinate tuple or vector
`(x,z)` or `(x,y,z)` in m. The last component points up. The state contains
the two surface arrays `(eta, psi)` of [Zakharov (1968)](@cite:Zakharov1968)
in m and m²/s, optionally named. Additional options go to `kinematic_point`.
A malformed state, point of the wrong dimension or dry point raises
`ArgumentError`, `DimensionMismatch` or `DomainError` respectively.

```jldoctest
julia> using InternalWaveKinematics

julia> p = KinematicsProblem(9, 2pi; order=1);

julia> x = (0:8) .* (2pi/9);

julia> only(subsurface_velocity(p, (zero(x), sin.(x)), [(0, -1)]))[1] ≈ exp(-1)
true
```
"""
function subsurface_velocity(f::KinematicField{T,D}, points; kwargs...) where {T,D}
    out = NTuple{D+1,T}[]
    for point in points
        x, z = point_coordinates(point, Val(D))
        v = kinematic_point(f, x, z; kwargs...)
        push!(out, D == 1 ? (v.u, v.w) : (v.u, v.v, v.w))
    end
    out
end

function subsurface_velocity(p::KinematicsProblem, state, points;
                             reference=:crest, cutoff=nothing, strip=nothing, kwargs...)
    eta, psi = surface_pair(state)
    field = kinematics(p, eta, psi; reference, cutoff, strip)
    subsurface_velocity(field, points; kwargs...)
end

"""
    subsurface_kinematics(field::KinematicField, points; density=field.density,
                          method=:modal, kwargs...)
    subsurface_kinematics(p::KinematicsProblem, state, points; reference=:crest,
                          cutoff=nothing, density=p.density, strip=nothing,
                          eta_t=nothing, psi_t=nothing, kwargs...)

Return a vector of named records for iterable points `(x,z)` or `(x,y,z)`
in m. Each gives `velocity` (m/s), material `acceleration` (m/s²) and dynamic
`pressure` (Pa), with the upward component last. Pressure excludes the
hydrostatic term and includes `density` (kg/m³). The potential and Bernoulli
convention follow [West et al. (1987)](@cite:West1987). Supply an unsteady
field or surface arrays as `(eta, psi)` or `(; eta, psi)`. The state form
computes rates unless both are provided. Point options are those of
`kinematic_acceleration`. Invalid density or missing time data raise
`ArgumentError`, dry points raise `DomainError` and wrong dimensions raise
`DimensionMismatch`.

```jldoctest
julia> using InternalWaveKinematics

julia> p = KinematicsProblem(9, 2pi; density=1000, order=1);

julia> state = (eta=fill(0.1, 9), psi=zeros(9));

julia> only(subsurface_kinematics(p, state, [(0,-1)])).pressure ≈ 100
true
```
"""
function subsurface_kinematics(f::KinematicField{T,D}, points;
                               density=f.density, kwargs...) where {T,D}
    f.unsteady isa Val{true} ||
        throw(ArgumentError("subsurface_kinematics requires a field built with unsteady=true"))
    rho = T(density)
    isfinite(rho) && rho > 0 || throw(ArgumentError("density must be finite and positive"))
    V = NTuple{D+1,T}
    out = NamedTuple{(:velocity,:acceleration,:pressure),Tuple{V,V,T}}[]
    for point in points
        x, z = point_coordinates(point, Val(D))
        a = evaluate_point(f, x, z, Val(true); kwargs...)
        push!(out, (velocity=a.motion.velocity, acceleration=a.motion.total, pressure=rho*a.pressure))
    end
    out
end

function subsurface_kinematics(p::KinematicsProblem, state, points;
                               reference=:crest, cutoff=nothing, density=p.density,
                               strip=nothing, eta_t=nothing, psi_t=nothing, kwargs...)
    eta, psi = surface_pair(state)
    f = kinematics(p, eta, psi; unsteady=true, reference, cutoff, strip, eta_t, psi_t)
    subsurface_kinematics(f, points; density, kwargs...)
end

function Base.show(io::IO, p::KinematicsProblem{T}) where {T}
    print(io, "KinematicsProblem{", T, "}(", join(p.sizes,'×'), ", order=", p.order,
          ", ", p.truncation, ", depth=", p.depth, ")")
end

function Base.show(io::IO, f::KinematicField{T,D,U}) where {T,D,U}
    print(io, "KinematicField{", T, "}(", join(f.sizes,'×'), ", reference=", f.reference,
          ", modes=", length(f.modes), ", unsteady=", U, ")")
end

function Base.show(io::IO, b::KinematicIndicator)
    print(io, "KinematicIndicator(velocity=", b.velocity, ", phi=", b.phi,
          ", physical=", b.physical, ")")
end

function Base.show(io::IO, s::KinematicSample)
    s.wet || return print(io, "KinematicSample(dry)")
    print(io, "KinematicSample(phi=", s.phi, ", u=", s.u, ", v=", s.v, ", w=", s.w, ")")
end

function Base.show(io::IO, ::MIME"text/plain", p::KinematicsProblem)
    show(io, p)
    print(io, "\n  Periods ", p.lengths, ", gravity ", p.gravity, ", density ", p.density)
end

function Base.show(io::IO, ::MIME"text/plain", f::KinematicField)
    show(io, f)
    print(io, "\n  Depth ", f.depth, ", order ", f.order, ", cutoff ", f.cutoff)
end

function Base.show(io::IO, ::MIME"text/plain", b::KinematicIndicator)
    show(io, b)
    print(io, "\n  Last velocity increment ", b.order_increment)
    isnothing(b.phi_t) || print(io, ", rate error ", b.phi_t, ", pressure error ", b.dynamic_pressure)
end

function Base.show(io::IO, ::MIME"text/plain", s::KinematicSample)
    show(io, s)
    s.wet || return
    isnothing(s.phi_t) || print(io, "\n  Eulerian rate ", s.phi_t,
                                ", dynamic pressure per density ", s.dynamic_pressure)
    print(io, "\n  ", s.indicator)
end
