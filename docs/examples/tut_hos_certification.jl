# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using InternalWaveKinematics
import HighOrderSpectral as hc_H
import Arblib as hc_A

# Evolve the conformal wave of Clamond and Dutykh (2018) with
# HighOrderSpectral (West et al., 1987; Dommermuth and Yue, 1987)
# and certify in 192-bit Arb arithmetic (Johansson, 2017).
hc_problem(m) = hc_H.HOSProblem(hc_H.PeriodicDomain(65, 2pi);
                                depth=Inf, gravity=1.0, order=m)
hc_p = hc_problem(7)
hc_wave = hc_H.stokes_wave(hc_p; steepness=0.12)
hc_quarter = (2pi / hc_wave.speed) / 4
hc_run = hc_H.evolve!(hc_wave.state, hc_p, hc_quarter)
hc_f = kinematics(hc_p, hc_wave.state;
                  reference=:crest, cutoff=32, unsteady=true)
hc_points = [(pi / 2, -0.25)]
hc_v = only(subsurface_velocity(hc_f, hc_points))
hc_obs = only(subsurface_kinematics(hc_f, hc_points;
                                    density=1025))
@assert hc_run.time == hc_quarter && hc_run.accepted > 0
@assert argmax(hc_f.eta) == 17
@assert hc_obs.velocity == hc_v && hc_v[1] > 0
@assert isfinite(hc_obs.pressure)
@assert all(isfinite, hc_obs.acceleration)
hc_fmt(x) = round(x; sigdigits=4)
hc_up(x) = round(x, RoundUp; sigdigits=4)
println("Probe velocity in m/s ≈ ", hc_fmt.(hc_v))
println("Dynamic pressure in Pa ≈ ", hc_fmt(hc_obs.pressure))
##
# Hold the evolved state fixed as reconstruction order changes.
hc_arb(fn) = setprecision(fn, hc_A.Arb, 192)
hc_cert(p, state, r, k) = hc_arb() do
    certify_hos(p, state; n=512, σ=0.08, reference=r, cutoff=k)
end
hc_orders = [hc_cert(hc_problem(m), hc_wave.state, :crest, 32)
             for m in (3, 5, 7)]
hc_R = [upper_bound(c.cert.R) for c in hc_orders]
hc_U = [upper_bound(c.graph_physical) for c in hc_orders]
@assert hc_R[1] > hc_R[2] > hc_R[3]
@assert hc_U[1] > hc_U[2] > hc_U[3] && hc_U[3] < 1e-4
println("Residual bounds at orders 3, 5 and 7 ⩽ ", hc_up.(hc_R))
println("Surface velocity error bounds in m/s ⩽ ", hc_up.(hc_U))
##
# Continue the full padded spectrum upward from still water.
hc_steep = hc_H.stokes_wave(hc_p; steepness=0.25)
hc_state = hc_steep.state
hc_full = hc_cert(hc_p, hc_state, 0, nothing)
@assert hc_full.graph_physical > 1
@assert decision(hc_full.graph_physical, 1//1000) == :refine
hc_show(c) = hc_up.((upper_bound(c.cert.R),
                     upper_bound(c.graph_physical)))
println("Still-water full spectrum (R, err) ⩽ ",
        hc_show(hc_full))
##
hc_native = hc_cert(hc_p, hc_state, 0, 32)
hc_crest = hc_cert(hc_p, hc_state, :crest, 32)
hc_s = kinematics(hc_p, hc_state)
hc_fit = modal_fit((0:64) .* (2pi / 65), hc_s.eta, hc_s.psi, 24;
                   symmetric=true)
hc_modal = hc_arb() do
    trial = Harmonics(hc_fit.c, hc_fit.s)
    certify_1d(hc_crest.grid, trial; σ=0.08)
end
hc_band = hc_native.graph_physical
hc_top = hc_crest.graph_physical
hc_best = hc_arb(() -> hc_modal.graph * hc_crest.velocity_scale)
@assert hc_full.graph_physical > hc_band > hc_top > hc_best
@assert hc_full.cert.R > hc_native.cert.R > hc_crest.cert.R
@assert hc_crest.cert.R > hc_modal.R
@assert decision(hc_top, 1//1000) == :pass
@assert decision(hc_best, 1//1000) == :pass
println("Native band from still water ⩽ ", hc_show(hc_native))
println("Native band from the crest ⩽ ", hc_show(hc_crest))
println("Sine fit ⩽ ",
        hc_up.((upper_bound(hc_modal.R),
                upper_bound(hc_best))))

# Test both traces on a travelling harmonic at t = 0.
hc_box = hc_arb() do
    sea = Harmonics([0])
    phi(a) = Harmonics([0, 0], [a])
    chi(a) = Harmonics([0, -a])
    cover(h) = prepare(eulerian(sea, h, Inf), 128)
    v, t = phi(255//1024), chi(255//1024)
    p = certify_1d(cover(phi(1//4)), v; σ=1)
    q = certify_1d(cover(chi(1//4)), t; σ=1)
    box = certify_kinematics_1d(p, q, v, t, 1//3, -1;
                                density=1025)
    @assert box.hessian_bound == hessian_bound_1d(p, 1).interior
    box
end
println("Acceleration error bound in m/s² ⩽ ",
        hc_up(upper_bound(hc_box.acceleration_bound)))
##
# Check the high-precision enclosure of each exact component.
hc_truth = setprecision(hc_A.Arb, 256) do
    b = exp(hc_A.Arb(-1)) / 4
    sn, cs = sincos(hc_A.Arb(1//3))
    (; v=(b * cs, b * sn), a=(b * sn, b^2 - b * cs),
       pressure=1025 * (b * cs - b^2 / 2))
end
@assert all(hc_A.contains.(hc_box.velocity, hc_truth.v))
@assert all(hc_A.contains.(hc_box.acceleration, hc_truth.a))
@assert hc_A.contains(hc_box.pressure, hc_truth.pressure)
hc_mm = decision(hc_box.velocity_bound, 2; scale=1000)
@assert hc_mm == :pass
@assert decision(hc_box.velocity_bound, 1; scale=1000) == :refine
println("Velocity, acceleration and pressure enclosed")
println("Velocity at a tolerance of 2 mm/s ", hc_mm)
