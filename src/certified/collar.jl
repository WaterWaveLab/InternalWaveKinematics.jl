# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

_hi(x) = ubound(Arb, x)
_lo(x) = lbound(Arb, x)
_magbound(x) = abs_ubound(Arb, x)

# A double-double represents the sum of its two words. Keep both without
# requiring the optional floating-point package to be loaded.
_two_words(x) = x isa AbstractFloat && hasproperty(x, :hi) && hasproperty(x, :lo)

_to_arb(x) = Arb(x; prec=precision(Arb))
_to_arb(x::Arb) = x
_to_arb(x::Union{Float16,Float32,Float64}) = Arb(x; prec=precision(Arb))
function _to_arb(x::BigFloat)
    # The constructor copies the complete MPFR significand. An arithmetic
    # operation rounds it outwards if it exceeds the working precision.
    a = Arb(x; prec=precision(Arb))
    precision(x) > precision(a) ? a + 0 : a
end
function _to_arb(x::AbstractFloat)
    _two_words(x) && return _to_arb(x.hi) + _to_arb(x.lo)
    _to_arb(Rational{BigInt}(x))
end

_to_acb(x::Real) = Acb(_to_arb(x))
_to_acb(z::Complex) = Acb(_to_arb(real(z)), _to_arb(imag(z)))
_to_acb(z) = Acb(z)

"""
    upper_bound(x)

Round the upper endpoint of a real Arb ball upwards to `Float64` and
allow one more floating-point step for printing its shortest decimal.
Exact zero stays zero. Overflow may give infinity. The units are unchanged,
whether the periods are `2π` or `2π .* scale`. Construct the input at the
desired `setprecision(Arb, bits)` as in [Johansson (2017)](@cite:Johansson2017).
A non-real input is outside the method's domain.

```jldoctest
julia> using InternalWaveKinematics

julia> using Arblib: Arb

julia> upper_bound(Arb(1 // 10)) > 0.1
true
```
"""
upper_bound(x::Arb) = iszero(x) ? 0.0 : nextfloat(Float64(ubound(x), RoundUp))

"""
    lower_bound(x)

Round the lower endpoint of a real Arb ball downwards to `Float64` and
allow one further step so that the shortest printed decimal is outward too.
Exact zero stays zero. Overflow may give negative infinity. The units for
periods `2π` or `2π .* scale` are unchanged. Set `setprecision(Arb, bits)`
when constructing the input, following [Johansson (2017)](@cite:Johansson2017).
A non-real input is outside the method's domain.

```jldoctest
julia> using InternalWaveKinematics

julia> using Arblib: Arb

julia> lower_bound(Arb(1 // 10)) < 0.1
true
```
"""
lower_bound(x::Arb) = iszero(x) ? 0.0 : prevfloat(Float64(lbound(x), RoundDown))

"""
    collar_bound(oscillation, gradient, laplacian, slope, curvature, thickness)

Bound the speed error right up to a periodic graph. Supply upper bounds
`D, G, A` for the oscillation, horizontal gradient norm and absolute
Laplacian of the surface residual, upper bounds `S, Q` for the slope and
absolute Laplacian of the graph, and a lower bound `H` for the fluid
thickness. Use consistent lengths for periods `2π` or `2π .* scale`.

The maximum principle in [Axler et al. (2001)](@cite:Axler2001) applied
to exponential barriers gives two constraints on the vertical error.
For rate `γ > Q` and width `0 < δ < H` take the larger of
`D γ / (1 − exp(−γ δ))` and `A exp(γ δ) / (γ − Q)`.
Balancing them and minimizing in the rate gives the open-layer optimum
`B_z* = Q D + 2√(D A)` at `γ = Q + a`, `δ = log(1 + γ/a)/γ`,
where `a = √(A/D)`. If the bed limits the width, the infimum is
approached from inside the layer. Bisection balances the constraints at
a strictly admissible width, then both constraints are evaluated again.
The vector bound is `hypot(G + S B_z, B_z)`. A constant residual gives
zero velocity and needs no rate or width.

The returned `vertical` and `velocity` are outward upper endpoints at
`setprecision(Arb, bits)`. Invalid nonnegative bounds or nonpositive
thickness raise `ArgumentError`. Insufficient precision to separate the
parameters raises `ErrorException`.

```jldoctest
julia> using InternalWaveKinematics

julia> collar_bound(1, 0, 1, 0, 0, Inf).vertical == 2
true
```
"""
function collar_bound(oscillation, gradient, laplacian, slope, curvature, thickness)
    D,G,A,S,Q = _hi.(_to_arb.((oscillation,gradient,laplacian,slope,curvature)))
    H = _lo(_to_arb(thickness))
    all(x -> isfinite(x) && x >= 0, (D,G,A,S,Q)) && H > 0 ||
        throw(ArgumentError("collar_bound requires finite nonnegative (oscillation=$oscillation, gradient=$gradient, laplacian=$laplacian, slope=$slope, curvature=$curvature) and positive thickness=$thickness"))
    if iszero(D) || iszero(A)
        return (; velocity=Arb(0), vertical=Arb(0), rate=nothing, width=nothing)
    end
    a = sqrt(A/D)
    rate = Q+a
    width = log1p(rate/a)/rate
    if rate > Q && 0 < width < H
        vertical = _hi(Q*D+2sqrt(D*A))
    else
        # Stay strictly inside the open layer, even for a rounded depth.
        # At this width the two terms cross below x = a, where x = γ-Q.
        # Their ratio there is increasing in x. With u = A/D times the
        # integral of exp(Qs) from zero to width, the root belongs to
        # [u,2u], since a*width ⩽ log(2). Only the final max is used as
        # an upper bound, even if the sign test is inconclusive.
        p = precision(Arb)
        width = _lo(min(H,_lo(width))*(1-Arb(2)^min(-1,8-p)))
        u = (A/D)*(iszero(Q) ? width : expm1(Q*width)/Q)
        left,right = _lo(u),_hi(min(2u,a))
        for _ in 1:p
            x = midpoint(Arb,(left+right)/2)
            γ = Q+x
            diff = D*γ*x-A*expm1(γ*width)
            if diff > 0
                right = x
            elseif diff < 0
                left = x
            else
                break
            end
        end
        rate = _hi(Q+right)
        rate > Q && 0 < width < H || error("increase precision to separate collar parameters")
        vertical = _hi(max(D*rate/(-expm1(-rate*width)),A*exp(rate*width)/(rate-Q)))
    end
    velocity = _hi(hypot(G+S*vertical,vertical))
    (; velocity,vertical,rate,width)
end
