# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

_exact_rational(x::Union{Integer,Rational,Float16,Float32,Float64}) = Rational{BigInt}(x)
function _exact_rational(x::BigFloat)
    # Scaling a BigFloat directly rounds it to the ambient MPFR precision.
    # Copy its bits at their original precision and shift the exact point
    # by a power of two to obtain the signed integer significand.
    isinteger(x) && return BigInt(x) // 1
    shift = precision(x) - 1 - exponent(x)
    n = BigInt(ldexp(Arb(x; prec=precision(x)), shift))
    n // (BigInt(1) << shift)
end
_exact_rational(x::AbstractFloat) = _exact_rational(x.hi) + _exact_rational(x.lo)

"""
    decision(hi, tolerance; scale=1)
    decision(lo, hi, tolerance; scale=1)

Compare a nonnegative error enclosure with a physical tolerance.
The result is `:pass` if `scale * hi ⩽ tolerance`, `:fail` if
`scale * lo > tolerance`, and `:refine` otherwise. The first form uses
zero as the lower bound and therefore cannot prove failure.

For a `2π` rescaling use the physical velocity multiplier from
[`certify_field`](@ref). Periods `2π .* scale` in [`geometry`](@ref)
already give velocities in physical units, so leave this multiplier at one.
Integers, rationals, binary floating inputs through `BigFloat` and
double-doubles are compared exactly as rationals, independently of
the ambient precision. Otherwise [Johansson (2017)](@cite:Johansson2017) balls at
`setprecision(Arb, bits)` give outward endpoints and uncertain comparisons
request refinement, in the spirit of [Rump (2010)](@cite:Rump2010).
Nonfinite, negative or reversed bounds, invalid tolerance or nonpositive
conversion factor raise `ArgumentError`.

```jldoctest
julia> using InternalWaveKinematics

julia> decision(1 // 10, 1 // 10), decision(2, 3, 1), decision(3, 2)
(:pass, :fail, :refine)
```
"""
function decision(lo, hi, tolerance; scale=1)
    data=(lo,hi,tolerance,scale)
    if all(x -> (x isa Union{Integer,Rational,Float16,Float32,Float64,BigFloat} ||
                 _two_words(x)) && isfinite(x), data)
        l,u,t,v = _exact_rational.(data)
    else
        a,b,t,v = _to_arb.(data)
        l,u=lbound(Arb,a),ubound(Arb,b)
    end
    isfinite(l) && isfinite(u) && l >= 0 && l <= u && t >= 0 && isfinite(t) && v > 0 && isfinite(v) ||
        throw(ArgumentError("invalid error interval [lo=$lo, hi=$hi], tolerance=$tolerance, or scale=$scale (require 0 ⩽ lo ⩽ hi, tolerance ⩾ 0, and finite scale > 0)"))
    v*u <= t ? :pass : v*l > t ? :fail : :refine
end

decision(hi, tolerance; scale=1) = decision(0,hi,tolerance;scale)
