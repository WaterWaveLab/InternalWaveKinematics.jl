# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using InternalWaveKinematics
using Arblib: Arb

# Use the modes of Dommermuth and Yue (1987), Eqs. (2.11)–(2.12),
# enclosed in 192-bit ball arithmetic (Johansson, 2017).
mm_arb(fn) = setprecision(fn, Arb, 192)
mm_zero = Harmonics([0])
mm_cos = Harmonics([0, 1])
mm_grid, mm_cert, mm_one, mm_exact, mm_tol = mm_arb() do
    g = prepare(eulerian(mm_zero, mm_cos, Inf), 256)
    c = certify_1d(g, mm_zero; σ=1)
    (g, c, bounds_at_depth(c, 1), exp(-Arb(1)), Arb(2)^(-140))
end
@assert 1 <= mm_cert.R < 1 + mm_tol
@assert 3 <= mm_cert.graph < 3 + mm_tol
@assert abs(mm_one.best - 4/Arb(π)) < mm_tol
@assert mm_exact < mm_one.best
println("Surface speed error 1, collar ⩽ ",
        round(upper_bound(mm_cert.graph), RoundUp; digits=6))
println("Depth-one error ≈ ",
        round(upper_bound(mm_exact); digits=6),
        ", ball ⩽ ",
        round(upper_bound(mm_one.best), RoundUp; digits=6))
##
# Apply Kresin and Maz’ya (2010), Corollary 3.2, on the disc.
mm_at_top, mm_at_one, mm_hess, mm_cut = mm_arb() do
    at_top = decision(mm_cert.graph, 13//10)
    at_one = decision(mm_one.best, 13//10)
    hess = hessian_bound_1d(mm_cert, 1)
    @assert (at_top, at_one) == (:refine, :pass)
    cut = 4 * mm_cert.R / (Arb(π) * (13//10))
    b97 = bounds_at_depth(mm_cert, 97//100).best
    b98 = bounds_at_depth(mm_cert, 98//100).best
    @assert decision(b97, 13//10) == :refine
    @assert decision(b98, 13//10) == :pass
    @assert mm_exact < hess.interior
    @assert abs(hess.interior - 8/Arb(π)) < mm_tol
    (at_top, at_one, hess, cut)
end
println("At 1.3 the surface gives ", mm_at_top,
        " and depth one gives ", mm_at_one)
println("The disc suffices from depth ", upper_bound(mm_cut))
println("Hessian norm ≈ ", round(upper_bound(mm_exact); digits=6),
        ", upper bound ", upper_bound(mm_hess.interior))
##
mm_H = 1//8
mm_width, mm_open = mm_arb() do
    a = sqrt(Arb(1//2))
    rate = 1 + a
    w = log1p(rate/a) / rate
    (w, collar_bound(2, 1, 1, 1, 1, Inf))
end
@assert mm_width > mm_H
println("Unrestricted width ≈ ",
        round(upper_bound(mm_width); digits=6),
        " exceeds water ", Float64(mm_H))
println("Unrestricted vertical bound ⩽ ",
        round(upper_bound(mm_open.vertical), RoundUp; digits=6))
##
mm_b, mm_fail = mm_arb() do
    b = collar_bound(2, 1, 1, 1, 1, mm_H)
    t = b.rate * b.width
    left = 2 * b.rate / (-expm1(-t))
    right = exp(t) / (b.rate - 1)
    @assert 0 < b.width < mm_H
    @assert abs(left - right) < Arb(2)^(-150)
    @assert b.vertical > mm_open.vertical
    # Return to the known surface error of the deep-water mode.
    fail = decision(1, mm_cert.graph, 9//10)
    @assert decision(mm_cert.graph, 9//10) == :refine
    @assert fail == :fail
    (b, fail)
end
println("The bed is clear. Constrained vertical bound ⩽ ",
        upper_bound(mm_b.vertical))
println("A lower bound of 1 at tolerance 0.9 gives ", mm_fail)
##
mm_bed, mm_units, mm_si, mm_peak = mm_arb() do
    strip = conformal_surface([0.0], 1, 1, 0.0, 0.0)
    finite = certify_1d(prepare(strip, 256), mm_cos; σ=1)
    bed = strip_bound(finite, 1)
    @assert abs(bed - inv(cosh(Arb(1)))) < mm_tol
    speed = sqrt(9.81 / (2pi / 50.0))
    units = sqrt(Arb(981//100) * 25 / Arb(π))
    si = decision(bed, 6; scale=speed)
    @assert si == decision(bed, 6; scale=units) == :pass
    @assert decision(bed, 5; scale=units) == :refine
    peak = inv(cosh(Arb(1)))
    @assert decision(peak, bed, 5; scale=units) == :fail
    (bed, units, si, peak)
end
println("Bed velocity error limit ⩽ ",
        upper_bound(mm_bed * mm_units), " m/s")
println("For wavelength 50 m, tolerance 6 m/s gives ", mm_si)
println("With the known bed maximum, 5 m/s gives ",
        decision(mm_peak, mm_bed, 5; scale=mm_units))
