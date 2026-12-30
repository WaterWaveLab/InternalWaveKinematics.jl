# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module InternalWaveKinematicsHOSExt

import InternalWaveKinematics as K
using HighOrderSpectral: HOSProblem, WaveState, West, physical!, flat_traces!, rhs!, velocity_grid

"""
    kinematics(p::HOSProblem, state::WaveState; unsteady=false, cutoff=nothing,
               reference=:crest, strip=nothing)

Read the periodic elevation and potential spectra from HighOrderSpectral
and recover an independent snapshot in the units of the problem (m and s
in SI). The flat traces of [Dommermuth and Yue (1987)](@cite:Dommermuth1987)
come from `flat_traces!`. For `unsteady=true` the surface rates come from
`rhs!` with the chosen truncation. The cutoff and strip limits are those of
`kinematics` on nodal data. Malformed spectra raise `DimensionMismatch` or
`ArgumentError`. A surface or reference below the bed raises `DomainError`.

```jldoctest
julia> using InternalWaveKinematics, HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9, 2pi); order=2);

julia> kinematics(p, WaveState(p)).sizes
(9,)
```
"""
function K.kinematics(p::HOSProblem{T,D}, state::WaveState{T,D};
                      unsteady::Bool=false, cutoff=nothing, reference=:crest,
                      strip=nothing) where {T,D}
    all(isfinite,state.eta) && all(isfinite,state.psi) ||
        throw(ArgumentError("elevation and potential spectra must be finite"))
    d = p.domain
    truncation = p.truncation isa West ? :west : :dommermuth_yue
    problem = K.KinematicsProblem(d.sizes, d.lengths; T, p.depth, p.gravity,
                                  p.density, p.order, truncation)
    eta = physical!(zeros(T,d.sizes), p, state.eta)
    zmin = minimum(eta)
    zmin >= -p.depth || throw(DomainError(zmin, "surface lies below the bed at z=$(-p.depth)"))
    psi = physical!(similar(eta), p, state.psi)
    grid = velocity_grid(p)
    traces = [zeros(Complex{T}, grid.spectral_size) for _ in 1:p.order]
    # Compute the gravity term on the original surface, even if the
    # potential traces below use a translated vertical coordinate.
    rates = if unsteady
        du = rhs!(WaveState(p), p, state)
        (; eta=du.eta, psi=du.psi)
    else
        nothing
    end
    origin = zero(T)
    source = state
    if isinf(p.depth) && p.order > 1
        reference === :crest || reference isa Real ||
            throw(ArgumentError("reference must be :crest or a height"))
        origin = reference === :crest ? maximum(eta) : T(reference)
        isfinite(origin) || throw(DomainError(origin, "reference must be finite"))
        if !iszero(origin)
            source = copy(state)
            source.eta[1] -= origin
        end
    end
    flat_traces!(traces, p, source)
    K.KinematicField(problem, eta, psi, grid.sizes, state.eta, traces;
                     rates, cutoff, reference, strip, trace_origin=origin)
end

"""
    certify_hos(p::HOSProblem, state::WaveState; unsteady=false, cutoff=nothing,
                reference=:crest, strip=nothing, kwargs...)

Enclose the error of a harmonic reconstruction from surface data using the
truncation of [Dommermuth and Yue (1987)](@cite:Dommermuth1987) or
[West et al. (1987)](@cite:West1987). Geometry uses the problem length unit
(m in SI). The result of `certify_field` bounds errors in the retained
snapshot and excludes time evolution error. Invalid options or unresolved
bounds propagate the errors of `kinematics` and `certify_field`.

```jldoctest
julia> using InternalWaveKinematics, HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9, 2pi); order=1);

julia> iszero(certify_hos(p, WaveState(p); n=64).graph_physical)
true
```
"""
function K.certify_hos(p::HOSProblem{T,D}, state::WaveState{T,D};
                       unsteady=false, cutoff=nothing, reference=:crest, strip=nothing,
                       kwargs...) where {T,D}
    field = K.kinematics(p, state; unsteady, cutoff, reference, strip)
    K.certify_field(field; kwargs...)
end

end
