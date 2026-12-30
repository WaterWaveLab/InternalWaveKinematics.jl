# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using InternalWaveKinematics
import SteadyWaterWaves as cp_SW
import WaterWaveBase as cp_B

# Start with a flat source (Bateman, Swan and Taylor, 2003,
# Eq. (19)) and compare with the misprint in Eq. (23), p. 82.
cp_k, cp_d, cp_a, cp_b = 2, 1.0, 0.0, 0.1
cp_mode = cos.(cp_k .* (0:8) .* (2pi / 9))
cp_h2 = h2_transfer(cp_a, cp_b, cp_mode, 2pi;
                    depth=cp_d, order=12)
cp_gain(z) = cosh(cp_k * (cp_d + z))
cp_linear = cp_b * cp_k * tanh(cp_k * cp_d)
cp_quadratic = (cp_b * cp_k)^2 / 2
cp_printed = cp_quadratic - cp_linear^2
@assert cp_h2.terms[2] ≈ cp_linear .* cp_mode
@assert cp_h2.terms[3] ≈ cp_quadratic .* cp_mode
cp_ratio = cp_gain(cp_b) / cp_gain(cp_a)
@assert cp_h2.potential ≈ cp_ratio .* cp_mode
@assert cp_printed < 0 < cp_quadratic
cp_fmt(x) = round(x; sigdigits=5)
println("Linear and quadratic terms ",
        cp_fmt.((cp_linear, cp_quadratic)))
println("Printed quadratic term ", cp_fmt(cp_printed),
        " with bias ", cp_fmt(-cp_linear^2))
##
# Compare with the conformal wave of Clamond and Dutykh (2018).
cp_wave = cp_SW.ssgw(Inf, 0.30; nodes=512)
cp_data = cp_SW.sample_uniform(cp_wave, (0:64) .* (2pi / 65))
cp_field(m, r) = kinematics((2pi,), cp_data.eta, cp_data.psi;
    depth=Inf, order=m, reference=r, unsteady=true)
cp_f = cp_field(7, :crest)
cp_z = cp_wave.crest - 0.1
cp_ref = cp_SW.bulk_fields(cp_wave, 0.0, cp_z)
cp_v = kinematic_point(cp_f, (0.0,), cp_z)
cp_acc = kinematic_acceleration(cp_f, (0.0,), cp_z)
cp_c, cp_g = cp_wave.speed, cp_acc.gradient
cp_rate = -cp_c * cp_ref.velocity[1] + cp_c^2 / 2 -
          cp_wave.bernoulli
cp_err(v) = hypot(v.u - cp_ref.velocity[1],
                  v.w - cp_ref.velocity[2])
@assert cp_err(cp_v) < 1e-5
@assert abs(cp_v.phi_t - cp_rate) < 1e-5
@assert abs(cp_v.dynamic_pressure - cp_ref.pressure) < 1e-5
@assert cp_g.ux + cp_g.wz == 0 && cp_g.uz == cp_g.wx
# Check an independent nonzero spatial derivative on one mode.
cp_h_x = (0:64) .* (2pi / 65)
cp_h_f = kinematics((2pi,), zeros(65), cos.(cp_h_x);
                    depth=Inf, order=1, unsteady=true)
cp_h_g = kinematic_acceleration(cp_h_f, (0.0,), -0.5).gradient
@assert abs(cp_h_g.wz - exp(-0.5)) < 1e-13
@assert abs(cp_h_g.ux + exp(-0.5)) < 1e-13
cp_ax = (cp_v.u - cp_c) * cp_g.ux + cp_v.w * cp_g.uz
@assert abs(cp_acc.total[1] - cp_ax) < 1e-12
@assert abs(cp_acc.total[1] - cp_ref.acceleration[1]) < 1e-5
cp_azerr(a) = abs(a.total[2] - cp_ref.acceleration[2])
cp_finer = kinematic_acceleration(cp_field(9, :crest),
                                  (0.0,), cp_z)
@assert cp_azerr(cp_finer) < 1e-5 < cp_azerr(cp_acc)
println("Velocity error at order seven ", cp_fmt(cp_err(cp_v)))
println("Vertical acceleration errors at orders seven and nine ",
        cp_fmt.((cp_azerr(cp_acc), cp_azerr(cp_finer))))
##
cp_zero = kinematic_point(cp_field(7, 0), (0.0,), cp_z)
cp_radius = transfer_radius(2.0, 1.5, 1.0)
@assert cp_err(cp_zero) > 1e6
@assert cp_radius < 1 && isinf(transfer_radius(2.0, 1.5, Inf))
println("Velocity error from still water ",
        cp_fmt(cp_err(cp_zero)))
println("Shape radius at unit depth ", cp_fmt(cp_radius))
##
cp_errors = [cp_err(kinematic_point(cp_field(m, :crest),
                                    (0.0,), cp_z))
             for m in (3, 5, 7)]
@assert cp_errors[1] > cp_errors[2] > cp_errors[3]
cp_grid = kinematic_grid(cp_f, 0:0.05:1;
                         geometry=:terrain, bottom=-3.0)
@assert size(cp_grid) == (65, 21) && all(v -> v.wet, cp_grid)
cp_points = [(0.0, cp_z)]
cp_obs = only(cp_B.subsurface_kinematics(cp_f, cp_points;
                                         density=1025.0))
@assert cp_obs.pressure ≈ 1025 * cp_v.dynamic_pressure
@assert cp_obs.acceleration == cp_acc.total
println("Crest errors at orders 3, 5 and 7 ", cp_fmt.(cp_errors))
println("Dynamic pressure in Pa ", cp_fmt(cp_obs.pressure))
##
# Periodic pole packet inspired by Wilkening and Vasan (2015),
# pp. 190–193; the Taylor disc threshold is derived here.
cp_packet(x) = 0.15 * (1 + 0.5cos(4x)) * cos(8x)
cp_clearance = 0.12 - cp_packet(pi / 4)
cp_disc(l) = disc_criterion(pi / 4, 0.12, 0.225, l)
cp_crit = cp_disc(0).critical_d
@assert cp_packet(0) ≈ 0.225 && cp_clearance ≈ 0.045
@assert !cp_disc(2.9).inside && cp_disc(3.0).inside
@assert cp_crit ≈ ((pi / 4)^2 + 0.105^2) / 0.21
println("Pole clearance above local surface ",
        round(cp_clearance; digits=3))
println("Critical upward step ≈ ", round(cp_crit; digits=6))
println("Squared disc clearances ", cp_fmt.((cp_disc(2.9).value,
                                             cp_disc(3.0).value)))
