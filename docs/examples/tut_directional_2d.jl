# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using InternalWaveKinematics
using Arblib: Arb, Acb, contains, midpoint

# Deep-water modes of Dommermuth and Yue (1987), Eq. (2.11),
# enclosed in 192-bit Arb arithmetic (Johansson, 2017).
d2_arb(fn) = setprecision(fn, Arb, 192)
d2_pair(a) = merge(a, Dict(.-k => conj(v) for (k,v) in a))
d2_cos = d2_pair(Dict((1,1) => 1//2))
d2_flat, d2_unit, d2_len, d2_speed,
    d2_ball, d2_hess, d2_eps = d2_arb() do
    flat = geometry(Dict(), (1,1), Inf, (8,8))
    unit = certify_2d(flat, d2_cos, Dict(); band=(1,1), degree=2)
    len = sqrt(Arb(2))
    speed = len * exp(-len)
    # Ball estimate: Kresin and Maz’ya (2010), Corollary 3.2.
    ball = atdepth(unit, 1)
    hess = hessian_bound_2d(unit, 1).interior
    eps = Arb(2)^(-140)
    @assert abs(gradient(d2_cos, (0,0), 0, flat)[3] - len) < eps
    @assert abs(gradient(d2_cos, (0,0), -1, flat)[3] -
                speed) < eps
    @assert speed < ball == 3//2
    @assert abs(hess - 20/(3sqrt(Arb(3)))) < eps
    (flat, unit, len, speed, ball, hess, eps)
end
d2_show(a) = round(upper_bound(a); sigdigits=6)
d2_up(a) = round(upper_bound(a), RoundUp; sigdigits=6)
println("Speed at surface and depth one ≈ ",
        d2_show.((d2_len, d2_speed)))
println("Ball and Hessian bounds ⩽ ", d2_up.((d2_ball, d2_hess)))
##
# The three components reach their maxima at the same point.
d2_eta = d2_pair(Dict((1,0) => -3im//50, (0,1) => -im//25,
                      (1,1) => -1//50))
# Prescribe the sixth Taylor polynomial by direct convolution.
function d2_trace(g, trial, k)
    data = arbspectrum(trial)
    p = data
    for j in 6:-1:1
        prev = p
        p = copy(data)
        for (m,u) in g.eta, (n,v) in prev
            i = m .+ n
            p[i] = get(p, i, Acb(0)) + (k/j)*u*v
        end
    end
    p
end
d2_band = (7,7)
d2_g, d2_crest, d2_xy, d2_k, d2_v, d2_psi, d2_coarse = d2_arb() do
    g = geometry(d2_eta, (2,1), Inf, (18,18))
    crest = crest_enclosure(g; levels=5)
    xy = (Arb(π), Arb(π)/2)
    @assert crest.low <= 6//25 <= crest.high
    @assert crest.xlo <= xy[1] <= crest.xhi
    @assert crest.ylo <= xy[2] <= crest.yhi
    k = sqrt(Arb(5))/2
    v = gradient(d2_cos, xy, -1//4, g)
    @assert abs(v[3] + k*exp(-k/4)) < d2_eps
    psi = d2_trace(g, d2_cos, k)
    coarse = certify_2d(g, psi, d2_cos;
                        band=d2_band, degree=4, density=1)
    @assert coarse.graph < 1e-3
    (g, crest, xy, k, v, psi, coarse)
end
println("Crest height in m between ", lower_bound(d2_crest.low),
        " and ", upper_bound(d2_crest.high))
println("Crest boxes left ", d2_crest.cells,
        ", trial vertical velocity ≈ ", d2_show(d2_v[3]), " m/s")
println("Uniform velocity error bound ⩽ ",
        upper_bound(d2_coarse.graph), " m/s")
##
d2_rejected = d2_arb() do
    small = geometry(d2_eta, (2,1), Inf, (16,18))
    try
        certify_2d(small, d2_psi, d2_cos;
                   band=d2_band, degree=4)
        false
    catch d2_exc
        is_alias = d2_exc isa ErrorException &&
                   occursin("alias", d2_exc.msg)
        is_alias || rethrow()
        true
    end
end
@assert d2_rejected
@assert d2_coarse.trunc[1] > d2_coarse.R/2
println("The grid with 16 points in x would alias products.")
println("Tail and total residual bounds ⩽ ",
        d2_up.((d2_coarse.trunc[1], d2_coarse.R)))
println("Gradient and Laplacian bounds ⩽ ",
        d2_up.((d2_coarse.D1, d2_coarse.D2)))
##
d2_refine(data, trial) = d2_arb() do
    certify_2d(d2_g, data, trial; band=d2_band,
               degree=12, density=2, refinement=2)
end
d2_fine = d2_refine(d2_psi, d2_cos)
d2_exact, d2_motion = d2_arb() do
    @assert d2_fine.trunc[1] < 1e-12
    @assert d2_fine.D1 < d2_coarse.D1 && d2_fine.D2 < d2_coarse.D2
    @assert d2_fine.graph < d2_coarse.graph/1000
    # The omitted tail peaks at the crest, where cos(θ) = −1.
    t = d2_k * (6//25)
    exact = exp(t) - sum(t^j / factorial(j) for j in 0:6)
    @assert d2_fine.Rlow <= exact <= d2_fine.R
    s = d2_pair(Dict((1,1) => -im//2))
    rate = d2_refine(d2_trace(d2_g, s, d2_k), s)
    motion = certify_kinematics_2d(d2_fine, rate, d2_cos, s,
                                   d2_xy, -1//4, d2_g;
                                   density=1025)
    # Check the analytic trial exp(κ z) cos(θ − t) separately
    # from the degree-six trace: at θ = π, χ = u = v = 0,
    # w = −κ exp(κ z), w_z = −κ² exp(κ z), a_z = κ³ exp(2κ z).
    amp = exp(-d2_k / 4)
    w_trial = -d2_k * amp
    az_trial = (d2_k^3) * amp^2
    p_trial = -1025 * (w_trial^2 / 2)
    @assert contains(motion.velocity[3], w_trial)
    @assert contains(motion.acceleration[3], az_trial)
    @assert contains(motion.pressure, p_trial)
    @assert abs(midpoint(motion.velocity[3]) - w_trial) < d2_eps
    @assert abs(midpoint(motion.acceleration[3]) -
                az_trial) < d2_eps
    @assert abs(midpoint(motion.pressure) -
                p_trial) < 1025 * d2_eps
    @assert motion.acceleration_bound < 1e-6
    @assert motion.pressure_bound < 1e-4
    (exact, motion)
end
println("Gradient and Laplacian bounds ⩽ ",
        d2_up.((d2_fine.D1, d2_fine.D2)))
println("Taylor tail ⩽ ", upper_bound(d2_fine.trunc[1]))
println("Maximum residual ≈ ", d2_show(d2_exact))
println("Uniform velocity error bound ⩽ ",
        upper_bound(d2_fine.graph), " m/s")
println("Acceleration error ⩽ ",
        upper_bound(d2_motion.acceleration_bound), " m/s²")
println("Pressure error ⩽ ",
        upper_bound(d2_motion.pressure_bound), " Pa")
println("Dynamic pressure ≈ ",
        d2_show(d2_motion.pressure), " Pa")
##
# Consistent-order truncation of West et al. (1987), p. 11805.
d2_a = (0:12) .* (2pi/13)
d2_b = transpose(d2_a)
d2_z = 0.12sin.(d2_a) .+ 0.08sin.(d2_b) .-
       0.04cos.(d2_a .+ d2_b)
d2_p = exp.((sqrt(5)/2).*d2_z) .* cos.(d2_a .+ d2_b)
d2_f = kinematics((4pi, 2pi), d2_z, d2_p; order=4, gravity=9.81,
                  density=1025, unsteady=true)
d2_G = kinematic_acceleration(d2_f, (pi, pi/2), -0.25).gradient
@assert d2_G.ux + d2_G.vy + d2_G.wz == 0
d2_wz_ref = -(5 / 4) * exp(-sqrt(5) / 8)
@assert abs(d2_G.wz - d2_wz_ref) < 2e-2
d2_live, d2_result = d2_arb() do
    live = certify_field(d2_f; degree=8)
    (live, decision(live.graph_physical, 1//50))
end
@assert d2_result == :pass
println("Divergence ", d2_G.ux + d2_G.vy + d2_G.wz,
        " 1/s, vertical derivative wz ≈ ",
        round(d2_G.wz; digits=5))
println("Snapshot error ⩽ ",
        upper_bound(d2_live.graph_physical),
        " m/s, at 0.02 m/s: ", d2_result)
