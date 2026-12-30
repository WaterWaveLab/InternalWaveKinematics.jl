# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module EcosystemTests

using Test
using Arblib
using DoubleFloats: Double64
using HighOrderSpectral
using SteadyWaterWaves
import WaterWaveBase as B
import WaterWaveTestSuite as S
using InternalWaveKinematics

const PRECISION_TYPES = (Float32, Float64, Double64, BigFloat)

@testset "WaterWaveBase subsurface contracts and generic precision" begin
    box = B.PeriodicBoxDomain{1, Float64}((2pi,), (33,), 2.0, 9.81, 1025.0)
    xs = collect(0:32) .* (2pi / 33)
    eta = zeros(Float64, 33)
    psi = 0.05 .* sin.(xs)
    p = KinematicsProblem(box; order = 3)
    f = kinematics(p, eta, psi; reference = :crest, unsteady = true)

    pts = [(0.3, -0.4), (1.7, -1.2), (4.1, -2.0)]
    vels = B.subsurface_velocity(f, pts)
    kins = B.subsurface_kinematics(f, pts)
    @test length(vels) == 3
    @test length(kins) == 3
    for (i, (x, z)) in enumerate(pts)
        # Exact linear standing mode on a flat bed d = 2:
        # phi(x, z) = 0.05 * cosh(z + 2) / cosh(2) * sin(x)
        c = cosh(z + 2.0) / cosh(2.0)
        s = sinh(z + 2.0) / cosh(2.0)
        u_exact = 0.05 * c * cos(x)
        w_exact = 0.05 * s * sin(x)
        @test abs(vels[i][1] - u_exact) < 1e-14
        @test abs(vels[i][2] - w_exact) < 1e-14
        @test kins[i].velocity == vels[i]
        # Dynamic pressure includes fluid density rho = 1025 kg/m^3.
        pt = kinematic_point(f, (x,), z)
        @test isapprox(kins[i].pressure, 1025.0 * pt.dynamic_pressure; rtol = 1e-13, atol = 1e-13)
    end
    @test B.subsurface_velocity(p, (eta, psi), pts) == vels
    @test B.subsurface_kinematics(p, (eta, psi), pts) == kins

    # Generic precision check across Float32, Float64, Double64, and BigFloat.
    # DoubleFloats 1.12 lacks BigFloat(::Double64; precision=...), so test Double64
    # explicitly alongside WaterWaveTestSuite.check_precision on standard float types.
    ref = setprecision(BigFloat, 256) do
        T = BigFloat
        k = one(T)
        h = T(2)
        z = -T(1) / 2
        x = T(3) / 10
        c = cosh(k * (z + h)) / cosh(k * h)
        s = sinh(k * (z + h)) / cosh(k * h)
        (T(1) / 20 * c * cos(x), T(1) / 20 * s * sin(x))
    end
    solve_at_type = T -> begin
        L = 2 * T(pi)
        n = 17
        xs_T = [L * T(j) / n for j in 0:n-1]
        e_T = zeros(T, n)
        p_T = (T(1) / 20) .* sin.(xs_T)
        field_T = kinematics((L,), e_T, p_T; depth = T(2), order = 1)
        pt = kinematic_point(field_T, (T(3) / 10,), -T(1) / 2)
        (pt.u, pt.w)
    end
    prec = S.check_precision(solve_at_type, ref;
                             types = (Float32, Float64, BigFloat),
                             atol = 200 * eps(BigFloat))
    @test S.passed(prec)
    u_d64, w_d64 = solve_at_type(Double64)
    @test u_d64 isa Double64 && w_d64 isa Double64
    setprecision(BigFloat, 256) do
        @test abs(BigFloat(u_d64) - ref[1]) < 200 * eps(Double64)
        @test abs(BigFloat(w_d64) - ref[2]) < 200 * eps(Double64)
    end
end

@testset "HighOrderSpectral extension and SteadyWaterWaves cross-validation" begin
    # Compare fast crest-referenced kinematics and certified 1D bounds against
    # exact conformal Stokes wave velocities from SteadyWaterWaves.jl.
    p_hos = HOSProblem(PeriodicDomain(65, 2pi); depth = Inf, gravity = 1.0, order = 7)
    w_hos = stokes_wave(p_hos; steepness = 0.20)
    f_hos = kinematics(p_hos, w_hos.state; reference = :crest, unsteady = true)
    crest = maximum(f_hos.eta)
    pt = kinematic_point(f_hos, (0.0,), crest - 0.1)
    @test pt.wet && isfinite(pt.u) && isfinite(pt.dynamic_pressure)
    @test abs(pt.w) < 1e-12

    # Certify the live HOS snapshot directly via the extension bridge.
    setprecision(Arb, 192) do
        res = certify_hos(p_hos, w_hos.state; n = 512, σ = 0.08, cutoff = 32)
        @test upper_bound(res.cert.R) < 1e-5
        @test decision(res.graph_physical, 1e-3) == :pass
        # Check against SteadyWaterWaves conformal reference at depth 0.5 below crest.
        sw = ssgw(Inf, 0.20; nodes = 256)
        u_sw, w_sw = only(B.subsurface_velocity(sw, [(0.0, crest - 0.5)]))
        pt_half = kinematic_point(f_hos, (0.0,), crest - 0.5)
        err_half = hypot(pt_half.u - u_sw, pt_half.w - w_sw)
        @test err_half <= upper_bound(res.velocity_scale * bounds_at_depth(res.cert, 0.5).best)

        # Moderate wave steepness = 0.12 certifies well below 1e-4 at the surface.
        w_mod = stokes_wave(p_hos; steepness = 0.12)
        res_mod = certify_hos(p_hos, w_mod.state; n = 512, σ = 0.08, cutoff = 32)
        @test upper_bound(res_mod.cert.R) < 1e-6
        @test decision(res_mod.graph_physical, 1e-4) == :pass
    end
end

end
