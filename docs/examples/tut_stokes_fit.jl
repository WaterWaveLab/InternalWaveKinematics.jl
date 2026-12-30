# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using InternalWaveKinematics
using Arblib: Arb
import SteadyWaterWaves as sf_SW

# Conformal coordinates of Clamond and Dutykh (2018), pp. 497–498,
# certified in 192-bit Arb arithmetic (Johansson, 2017).
sf_arb(fn) = setprecision(fn, Arb, 192)
sf_wave = sf_SW.ssgw(Inf, 0.40; nodes=512, clustering=1.0)
sf_coef = sf_SW.coefficients(sf_wave).ordinate_cos_u
sf_m, sf_Y = sf_coef[1], sf_coef[2:321]
sf_c = sf_wave.speed
sf_grid, sf_top, sf_steep = sf_arb() do
    face = conformal_surface(sf_Y, Inf, Inf, sf_m, sf_c)
    grid = prepare(face, 4096)
    top = grid.y[1]
    (grid, top, (top - grid.y[2049])/2)
end
@assert all(>(0), sf_Y) && sf_grid.x_min > 0
@assert abs(sf_steep - 2//5) < 1e-10
@assert abs(sf_top - sf_wave.crest) < 1e-10
sf_short(a) = round(upper_bound(a), RoundUp; sigdigits=6)
println("Steepness ≈ ", round(upper_bound(sf_steep); sigdigits=6),
        ", speed ≈ ", round(sf_c; digits=6),
        ", crest ≈ ", round(upper_bound(sf_top); sigdigits=6))
println("Slope bound ", upper_bound(sf_grid.slope))
println("Second-derivative bound |η''| ",
        upper_bound(sf_grid.curvature))
##
# Invert X(q) at the independent points on half a physical period.
function sf_fit(Y, m, c, K, n)
    x = [2pi*j/n for j in 1:(n÷2 - 1)]
    q = copy(x)
    for i in eachindex(x)
        for _ in 1:12
            t = q[i]
            dx = sum(y*sin(j*t) for (j,y) in pairs(Y))
            dp = sum(j*y*cos(j*t) for (j,y) in pairs(Y))
            q[i] -= (t + dx - x[i]) / (1 + dp)
        end
        err = q[i] + sum(y*sin(j*q[i]) for (j,y) in pairs(Y))
        @assert abs(err - x[i]) < 1e-13
    end
    z = [m + sum(y*cos(j*t) for (j,y) in pairs(Y)) for t in q]
    # Fit the modal equation of Dommermuth and Yue (1987), p. 271.
    modal_fit(x, z, c .* (x .- q), K; symmetric=true)
end
sf_cert(g, f) = sf_arb() do
    certify_1d(g, Harmonics(f.c, f.s); σ=1//20)
end

# At x = 0 the conformal depth b solves Z(b) = z, with Z′ ⩽ −1.
function sf_error(Y, m, c, top, f, depth)
    sf_arb() do
        z = top - depth
        Z(b) = m - b + sum(y*exp(-j*b) for (j,y) in pairs(Y))
        J(b) = sum(j*Arb(y)*exp(-j*b) for (j,y) in pairs(Y))
        b = Arb(0)
        for _ in 1:6
            b += (Z(b) - z) / (1 + J(b))
        end
        d = J(b + Arb((-1, 1))*abs(Z(b) - z))
        u = c*d/(1 + d)
        abs(u - sum(j*Arb(a)*exp(j*z) for (j,a) in pairs(f.s)))
    end
end

sf_base = sf_fit(sf_Y, sf_m, sf_c, 24, 8*24)
sf_clean = sf_cert(sf_grid, sf_base)
sf_err(f, s) = sf_error(sf_Y, sf_m, sf_c, sf_top, f,
                        sf_arb(() -> Arb(s)))
sf_half = sf_arb(() -> bounds_at_depth(sf_clean, 1//2).best)
sf_top_err = sf_err(sf_base, 0)
sf_deep_err = sf_err(sf_base, 1//2)
@assert sf_top_err < sf_clean.graph && sf_deep_err < sf_half
println("Crest error ≈ ", sf_short(sf_top_err),
        ", bound ≈ ", sf_short(sf_clean.graph))
println("Half a unit down, error ≈ ", sf_short(sf_deep_err),
        ", bound ≈ ", sf_short(sf_half))
##
# Keep 48 sines throughout the sampling test.
sf_control = sf_fit(sf_Y, sf_m, sf_c, 48, 192)
sf_sparse = sf_fit(sf_Y, sf_m, sf_c, 48, 100)
sf_bad = sf_cert(sf_grid, sf_sparse)
sf_x, sf_z = sf_grid.x[9], sf_grid.y[9]
sf_gap = sf_arb() do
    pred = sum(Arb(a)*sin(j*sf_x)*exp(j*sf_z)
               for (j,a) in pairs(sf_sparse.s))
    abs(sf_grid.psi[9] - pred)
end
sf_bad_u = sf_err(sf_sparse, 0)
sf_control_u = sf_err(sf_control, 0)
@assert sf_arb(() -> 0 < sf_x < 2Arb(π)/100)
@assert sf_sparse.residual_max < 1e-15
@assert sf_bad.R > 100 * sf_sparse.residual_max
@assert 4//1000 < sf_gap < sf_bad.R
@assert 1//5 < sf_bad_u < sf_bad.graph
@assert 10^5 * sf_control_u < sf_bad_u
println("Crest error with 192 points ≈ ", sf_short(sf_control_u))
println("Fit residual ≈ ",
        round(sf_sparse.residual_max; sigdigits=3),
        ", between nodes ≈ ", sf_short(sf_gap))
println("Crest error ≈ ", sf_short(sf_bad_u),
        ", bound ≈ ", sf_short(sf_bad.graph))
##
sf_dense = sf_fit(sf_Y, sf_m, sf_c, 48, 8*48)
sf_good = sf_cert(sf_grid, sf_dense)
sf_good_u = sf_err(sf_dense, 0)
@assert 10^6 * sf_good.R < sf_bad.node_lower
@assert 10^6 * sf_good.graph < sf_bad.graph
@assert sf_good_u < sf_good.graph < sf_bad_u
sf_at, sf_line = sf_arb() do
    (bounds_at_depth(sf_good, 7//8),
     contour_bound(sf_Y, Inf, Inf, sf_m, sf_c, sf_dense.s,
                   1//2; depth=7//8, n=2048, K=192))
end
@assert sf_line.clearance < 855//1000 < 7//8
@assert 10 * sf_line.bound < sf_at.interior
println("Residual bounds ≈ ", sf_short.((sf_bad.R, sf_good.R)))
println("Speed bounds ≈ ",
        sf_short.((sf_bad.graph, sf_good.graph)))
println("Recovered crest error ≈ ", sf_short(sf_good_u))
println("Contour clearance ", upper_bound(sf_line.clearance))
##
sf_limits = (sf_good.graph, sf_at.interior,
             sf_at.strip, sf_line.bound)
sf_names = ("Surface", "Ball", "Strip", "Contour")
sf_tol = 1//10^13
@assert all(a -> Arb(upper_bound(a)) > a, sf_limits)
@assert all(a -> decision(a, sf_tol) == :refine, sf_limits[1:3])
@assert decision(sf_line.bound, sf_tol) == :pass
println("At depth 7/8     Velocity error bound   Tolerance 1e-13")
for (sf_name, sf_limit) in zip(sf_names, sf_limits)
    println(rpad(sf_name, 17), rpad(upper_bound(sf_limit), 24),
            decision(sf_limit, sf_tol))
end
