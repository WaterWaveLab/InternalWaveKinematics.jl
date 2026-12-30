# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module CertifiedTests

using Test
using Arblib: Arb, Acb, ArbSeries, lbound, ubound
using DoubleFloats: Double64
using InternalWaveKinematics

const IWK = InternalWaveKinematics
const tiny = 1 // big(2)^150

encloses(x, y) = lbound(Arb, x) <= lbound(Arb, y) && ubound(Arb, x) >= ubound(Arb, y)

# Manufactured Dirichlet data for φ = A exp(κz) sin(k⋅x − ωt).
# The potential rate and the surface potential are prescribed independently.
# The convective term is vertical because |∇φ|² is independent of x.
function travelling_wave(k, xy, z, time, density)
    setprecision(Arb, 320) do
        A, ω = Arb(1 // 4), Arb(3 // 2)
        κ = sqrt(sum(x -> Arb(x)^2, k))
        B = A * exp(κ * z)
        θ = sum(Arb.(k) .* xy) - ω*time
        sn, cs = sincos(θ)
        u = (map(q -> q*B*cs, k)..., κ*B*sn)
        ut = (map(q -> q*ω*B*sn, k)..., -κ*ω*B*cs)
        adv = (map(_ -> Arb(0), k)..., κ^3*B^2)
        χ = -ω*B*cs
        p = -density * (χ + κ^2*B^2/2)
        (; u, ut, adv, χ, p, speed=κ*B, hessian=κ^2*B)
    end
end

function check_wave(r, wave, fraction)
    @test all(encloses.(r.velocity, wave.u))
    @test all(encloses.(r.eulerian_acceleration, wave.ut))
    @test all(encloses.(r.acceleration, wave.ut .+ wave.adv))
    @test encloses(r.potential_rate, wave.χ)
    @test encloses(r.pressure, wave.p)
    if fraction == 1
        @test r.velocity_bound < tiny
        @test r.hessian_bound < tiny
        @test r.acceleration_bound < tiny
        @test r.pressure_bound < tiny
        @test all(encloses.(r.acceleration .- r.eulerian_acceleration, wave.adv))
    else
        @test (1-fraction)*wave.speed < r.velocity_bound
        @test (1-fraction)*wave.hessian < r.hessian_bound
        @test r.acceleration_bound >= r.eulerian_accel_bound
        @test r.pressure_bound > 0
    end
end

setprecision(Arb, 192) do
    @testset "Missing mode and the two dimensions" begin
        flat = prepare(eulerian(Harmonics([0]), Harmonics([0]), Inf), 256)
        c = certify_1d(flat, Harmonics([0, 1]); σ = 1)
        @test 1 <= c.R < 1 + Arb(2)^(-145)
        @test 3 <= c.graph < 3 + Arb(2)^(-140)
        @test exp(-Arb(1)) < bounds_at_depth(c, 1).best < Arb(1.274)
        @test_throws DomainError bounds_at_depth(c, -1)
        @test_throws ArgumentError certify_1d(flat, Harmonics([0]); σ = 0)
        @test_throws ArgumentError strip_bound(c, 0)
        strip = prepare(conformal_surface([0.0], 1, 1, 0.0, 0.0), 256)
        finite = certify_1d(strip, Harmonics([0, 1]); σ = 1)
        @test abs(strip_bound(finite, 1) - inv(cosh(Arb(1)))) < Arb(2)^(-140)

        box = geometry(Dict(), (1, 1), Inf, (16, 16))
        a = Dict((1, 1) => 0.5, (-1, -1) => 0.5)
        d = certify_2d(box, Dict(), a; band = (2, 2), degree = 4, density = 2)
        @test sqrt(Arb(2)) < d.graph <= 5
        @test exp(-sqrt(Arb(2))) * sqrt(Arb(2)) < atdepth(d, 1) < 2
        @test iszero(certify_2d(box, Dict(), Dict(); band = (2, 2)).graph)
        @test_throws ErrorException certify_2d(box, Dict(), a; band = (8, 8))
        shallow = geometry(Dict(), (1, 1), 1 // 8, (16, 16))
        t = certify_2d(shallow, Dict(), a; band = (2, 2), degree = 4)
        @test 0 < t.collar.width < shallow.minwet
        @test t.collar.rate > shallow.norms[3]
    end

    @testset "Positive metrics on coarse conformal covers" begin
        for n in (16, 32)
            g = prepare(conformal_surface([0.8], Inf, Inf, 0, 1), n)
            @test 0 < g.x_min <= 1 - Arb(0.8)
            @test isfinite(g.slope) && g.slope >= Arb(0.8)
            # At q = π the graph curvature is a/(1−a)². At q = 0 the
            # inverse vertical metric is 1/(1+a).
            @test isfinite(g.curvature) && g.curvature >= Arb(0.8)/(1-Arb(0.8))^2
            @test isfinite(g.inv_vertical) && 0 < g.inv_vertical <= 1/(1+Arb(0.8))
            c = certify_1d(g, Harmonics([0]); σ=1)
            @test isfinite(c.graph) && isfinite(bounds_at_depth(c, 1).strip)
        end
    end

    @testset "Constant potentials and nonzero Fourier tails" begin
        h, t = Harmonics([0]), Harmonics([1])
        for depth in (2, Inf)
            grid = prepare(eulerian(h, t, depth), 64)
            c = certify_1d(grid, t; σ=1//4)
            @test all(iszero, (c.R, c.D1, c.D2, c.graph, c.tail1))
            @test all(iszero, c.amp)
            offset = certify_1d(grid, h; σ=1//4)
            @test offset.R == offset.node == 1
            @test all(iszero, (offset.D1, offset.D2, offset.graph, offset.tail1))
        end
        # A sine at the sampling frequency vanishes at every node. Removing
        # the constant must leave its continuous residual and derivatives covered.
        n = 16
        trace = Harmonics([3; zeros(Int,n)], [zeros(Int,n-1); 1])
        g = prepare(eulerian(h, trace, Inf), n)
        aliased = certify_1d(g, Harmonics([3]); σ=1//4)
        @test iszero(aliased.node) && aliased.R >= 1
        @test aliased.D1 >= n && aliased.D2 >= n^2
    end

    @testset "Strictly admissible collars" begin
        for convert_bound in (identity, Arb)
            f = (args...) -> collar_bound(map(convert_bound, args)...)
            @test iszero(f(0, 0, 1, 1, 1, 1).velocity)
            @test iszero(f(1, 1, 0, 1, 1, 1).velocity)
            @test_throws ArgumentError f(1, 1, 1, 1, 1, 0)
            for q in (0, 1, 10)
                b = f(2, 1, 1, 1, q, 1 // 8)
                @test q < b.rate && 0 < b.width < Arb(1 // 8)
                @test Arb(1 // 8) - b.width < Arb(2)^(-170)
                u = 2 * b.rate / (-expm1(-b.rate * b.width))
                v = exp(b.rate * b.width) / (b.rate - q)
                @test abs(u - v) < Arb(2)^(-154)
                @test abs(b.velocity - hypot(1 + u, u)) < Arb(2)^(-152)
            end
            equal = f(1, 1, 1, 0, 0, log(Arb(2)))
            @test equal.width < log(Arb(2))
            @test abs(equal.vertical - 2) < Arb(2)^(-155)
            open = f(1, 2, 4, 1, 3, Inf)
            @test open.rate == 5 && open.vertical == 7
            @test abs(open.width - log(Arb(7 // 2)) / 5) < tiny
            @test abs(open.velocity - sqrt(Arb(130))) < tiny
        end
    end

    @testset "Velocity on an interior contour" begin
        # At q=0 the exact velocity of the map Z(w)=w+iY exp(-iw)
        # is Y exp(-b)/(1+Y exp(-b)) for unit speed. The trial is zero.
        a = Arb(1 // 100)
        r = contour_bound([a], Inf, Inf, 0, 1, [0], 1 // 2; n = 1024, K = 80)
        @test r.clearance < Arb(7 // 8)
        @test a / (exp(Arb(1 // 2)) + a) <= r.bound < Arb(7 // 1000)
        @test_throws ArgumentError contour_bound([a], Inf, Inf, 0, 1, [0], 1 // 2; depth = 1 // 4)
        finite = contour_bound([a], 2, 2, 0, 1, [a], 1 // 2; n=1024, K=80)
        @test 0 < finite.bound < 1 // 1000
        @test 0 < finite.m1 && finite.wide_delta < 1
        @test_throws ArgumentError contour_bound([a], Inf, Inf, 0, 1, [0], 1 // 2; n=16, K=80)
        @test_throws ArgumentError contour_bound([-a], Inf, Inf, 0, 1, [0], 1 // 2)
    end

    @testset "Tolerances in physical units" begin
        @test decision(1 // 10, 1 // 10, 1 // 10) == :pass
        @test decision(0.1, 1 // 10) == :refine
        @test decision(1, 2, 2) == :pass
        @test decision(2, 3, 2) == :refine
        @test decision(2, 3, 1) == :fail
        @test decision(3, 1; scale = 1 // 4) == :pass
        @test decision(3, 2) == :refine
        @test_throws ArgumentError decision(1, 0, 1)
        @test_throws ArgumentError decision(1, 2; scale = 0)
        @test decision(Arb(2), Arb(3), Arb(1); scale=Arb(2)) == :fail
        @test decision(Arb(3), Arb(2); scale=Arb(1 // 2)) == :pass
        @test decision(Arb((1,2)), Arb((3,4)), Arb(2)) == :refine
        @test decision(Arb(1), Arb(1); scale=Arb((1 // 2,2))) == :refine
        @test_throws ArgumentError decision(Inf, 1)
        @test_throws ArgumentError decision(Arb(-1), Arb(2), 1)
        @test_throws ArgumentError decision(1, 2, NaN)
        @test_throws ArgumentError decision(1, 2; scale=Inf)
    end

    @testset "Exact decisions across working precisions" begin
        x, y, z = setprecision(BigFloat, 256) do
            bit = ldexp(BigFloat(1), -180)
            (1 + bit, 1 - bit, ldexp(BigFloat(3), -1500))
        end
        bit = big(1) // (big(1) << 180)
        setprecision(BigFloat, 64) do
            @test (decision(x, x, 1), decision(x, 1), decision(1, 1; scale=x)) ==
                  (:fail, :refine, :refine)
            @test decision(x, 1 + bit) == :pass
            @test decision(1, 1, y) == :fail
            @test decision(z, z, 0) == :fail
            @test IWK._exact_rational(x) == 1 + bit
            @test IWK._exact_rational(y) == 1 - bit
            @test IWK._exact_rational(z) == 3 // (big(1) << 1500)
            @test IWK._exact_rational(BigFloat(-1.5)) == -3 // 2
            @test IWK._exact_rational(ldexp(BigFloat(1), 400)) == big(1) << 400
            @test iszero(IWK._exact_rational(BigFloat(-0.0)))
            @test decision(BigFloat(0), 0) == :pass
            @test_throws ArgumentError decision(BigFloat(-1.5), 1)
            for (T, n) in ((Float16,24), (Float32,149), (Float64,1074))
                @test IWK._exact_rational(nextfloat(zero(T))) == 1 // (big(1) << n)
            end
            setprecision(Arb, 64) do
                exact = Arb(x; prec=256)
                a = IWK._to_arb(x)
                @test precision(a) == 64
                @test lbound(Arb, a) < exact < ubound(Arb, a)
                @test isequal(Harmonics([x]).c[1], a)
                @test decision(x, x, Arb(1)) == :refine
            end
        end
    end

    @testset "Double-double coefficients and physical parameters" begin
        d = Double64(1.0, 2.0^-90)
        exact = 1 + big(1) // (big(1) << 90)
        @test decision(Double64(1), 1) == :pass
        @test decision(d, exact) == :pass
        @test decision(d, d, 1) == :fail
        @test decision(1, 1; scale=d) == :refine
        @test decision(d, d, Arb(1)) == :fail
        @test Harmonics(Double64[1]).c == [1]
        m = Harmonics(Double64[0,d], Double64[-d])
        @test m.c[2] == Arb(exact) && m.s[1] == -Arb(exact)
        @test arbspectrum(Dict((1,1)=>Double64(1)))[(1,1)] == 1
        a = Dict((1,0)=>complex(d, -d))
        @test arbspectrum(a)[(1,0)] == Acb(Arb(exact), -Arb(exact))
        @test collar_bound(Double64.((1,0,1,0,0,Inf))...).vertical == 2
        line = contour_bound(Double64[0.01], Double64(Inf), Double64(Inf), Double64(0),
                             Double64(1), Double64[0], Double64(0.5);
                             depth=Double64(0.875), n=1024, K=80)
        @test 0 < line.bound < 7 // 1000
        strip = conformal_surface(Double64[0], Double64(2), Double64(2),
                                  Double64(0), Double64(1))
        zero_mode = Harmonics(Double64[0])
        c = certify_1d(prepare(strip, 64), zero_mode; σ=Double64(1))
        @test iszero(strip_bound(c, Double64(1)))
        @test iszero(bounds_at_depth(c, d).best)
        @test iszero(hessian_bound_1d(c, d).interior)
        p = certify_1d(prepare(eulerian(zero_mode, m, Double64(2)), 128), m; σ=d)
        r = certify_kinematics_1d(p, p, m, m, Double64(0), -d; density=Double64(1025))
        @test isfinite(r.pressure) && all(isfinite, r.acceleration)
        s = certify_kinematics_1d(p, p, (d,d), Double64[1 0; 0 -1], d; density=d)
        @test isfinite(s.acceleration_bound)
        g = geometry(Dict(), (Double64(1),d), Double64(2), (8,8))
        @test g.scale[2] == Arb(exact)
        q = certify_2d(g, a, a; band=(1,1), degree=2, extra=Double64.((0,0,0)))
        @test iszero(atdepth(q, d)) && iszero(hessian_bound_2d(q, d).interior)
        xy = (Double64(0), d)
        u = gradient(a, xy, -d, g)
        t = certify_kinematics_2d(q, q, a, a, xy, -d, g; density=d)
        @test all(isfinite, u) && isfinite(t.pressure)
        @test iszero(certify_kinematics_2d(q, q, (d,d,d), d, d).acceleration_bound)
    end

    @testset "Printed decimal endpoints remain outside the ball" begin
        @test upper_bound(Arb(0)) === lower_bound(Arb(0)) === 0.0
        for x in (Arb(1), Arb(1 // 10), Arb(π), Arb(-1 // 7), Arb((-2,3)),
                  Arb(2)^(-1075), -Arb(2)^(-1075), Arb(2)^900)
            lo, hi = lower_bound(x), upper_bound(x)
            @test Arb(lo) < x < Arb(hi)
            @test Arb(string(lo)) < x < Arb(string(hi))
        end
    end

    @testset "Compact display and actionable errors" begin
        h = Harmonics([0.0, 0.1, 0.01], [0.0, 0.0])
        @test occursin("modes=2", sprint(show, h))
        @test occursin("Arb precision", sprint(show, MIME("text/plain"), h))
        @test length(sprint(show, MIME("text/plain"), h)) < 250

        s_eul = eulerian(h, Harmonics([0.0, 0.0, 0.0]), 2.0)
        s_cnf = conformal_surface([0.05], 2.0, 2.0, 0.0, 1.0)
        @test occursin("eulerian", sprint(show, s_eul))
        @test occursin("Eulerian graph", sprint(show, MIME("text/plain"), s_eul))
        @test occursin("conformal(", sprint(show, s_cnf))
        @test occursin("Conformal surface", sprint(show, MIME("text/plain"), s_cnf))

        g = geometry(Dict((1, 0) => 0.05, (-1, 0) => 0.05), (1, 1), 2.0, (16, 16))
        @test occursin("Q=(16, 16)", sprint(show, g))
        @test occursin("certified min wet thickness", sprint(show, MIME("text/plain"), g))
        @test length(sprint(show, MIME("text/plain"), g)) < 350

        ce = crest_enclosure(g; levels = 5)
        @test ce.low <= Arb(0.1) <= ce.high

        vel = gradient(Dict((1, 0) => 0.5, (-1, 0) => 0.5), (0.0, 0.0), 0.0, geometry(Dict(), (1, 1), Inf, (16, 16)))
        @test abs(vel[1]) < Arb(1e-40) && abs(vel[2]) < Arb(1e-40) && abs(vel[3] - 1) < Arb(1e-40)

        for (fn, expected) in (
            (() -> prepare(s_eul, 7), "n=7"),
            (() -> certify_1d(prepare(s_eul, 16), h; σ = 0), "σ="),
            (() -> certify_2d(g, Dict(), Dict((1, 1) => 0.5); band = (8, 8)), "alias"),
            (() -> contour_bound([Arb(1 // 100)], Inf, Inf, 0, 1, [0], 1 // 2; depth = 1 // 4, n = 1024, K = 80), "clearance"),
            (() -> decision(2, 1, 1), "lo=2"),
        )
            err = try
                fn()
                nothing
            catch e
                e
            end
            @test err !== nothing
            @test occursin(expected, sprint(showerror, err))
        end
    end

    @testset "Sharp Hessian constants on balls" begin
        h = Harmonics([0])
        line = certify_1d(prepare(eulerian(h, h, Inf), 256), Harmonics([0,1]); σ=1)
        g = geometry(Dict(), (1,1), Inf, (8,8))
        box = certify_2d(g, Dict(), Dict((1,0)=>1); band=(1,1), degree=3)
        for (bound, cert, constant) in ((hessian_bound_1d, line, 8/Arb(π)),
                                       (hessian_bound_2d, box, 20/(3sqrt(Arb(3)))))
            @test isinf(bound(cert, 0).interior)
            @test iszero(bound(cert, 0).radius)
            for depth in (-1, Inf, NaN)
                @test_throws DomainError bound(cert, depth)
            end
            for s in (Arb(1 // 4), Arb(1), Arb(3))
                b = bound(cert, s)
                @test b.radius == s
                @test abs(b.interior * s^2 - constant) < tiny
                # The Hessian of exp(z) cos(x) has norm exp(z).
                @test exp(-s) < b.interior
            end
        end

        # Differentiate the full Poisson kernels, without using the
        # quadratic expansion from either bound implementation.
        for t in Arb.([-1, -2 // 3, 0, 1 // 7, 1])
            r = ArbSeries([0,1]; degree=2)
            d = 1 - 2t*r + r^2
            for n in 2:3
                kernel = (1 - r^2) / (n == 3 ? d*sqrt(d) : d)
                @test abs(kernel[0] - 1) < tiny
                @test abs(kernel[1] - n*t) < tiny
                @test abs(2kernel[2] - (n+2)*(n*t^2-1)) < tiny
            end
        end

        # The harmonic polynomials x²−z² and z²−(x²+y²)/2 have
        # unit boundary norm and Hessian norm two. The second identity
        # integrates (15t²−5)(3t²−1)/2 using the even moments of t.
        angles = [2Arb(π)*j/32 for j in 0:31]
        @test abs(sum(4cos(2θ)^2 for θ in angles)/32 - 2) < tiny
        @test abs((45/Arb(5) - 30/Arb(3) + 5)/2 - 2) < tiny
        @test 2 < hessian_bound_1d(line, 1).interior
        @test 2 < hessian_bound_2d(box, 1).interior

        # Integrate sign(cos 2θ) against the differentiated kernel
        # on arcs whose boundaries include its four zeros.
        Δ = 2Arb(π)/64
        arc = sum(sign(cos((2j+1)*Δ)) * (sin(2(j+1)*Δ) - sin(2j*Δ))
                  for j in 0:63)/Arb(π)
        @test abs(arc - 8/Arb(π)) < tiny
        # Positive Fejér averaging keeps the boundary modulus at most
        # one and multiplies frequency two by 1−2/(N+1).
        @test arc*(1 - 2/Arb(1025)) > 0.998 * hessian_bound_1d(line, 1).interior

        # The polar zones change sign at ±1/√3. The primitive of the
        # second derivative kernel is 5(t³−t).
        F = t -> 5*(t^3-t)
        zones = t -> (F(1)-F(t)) - (F(t)-F(0))
        exact = zones(inv(sqrt(Arb(3))))
        @test abs(exact - 20/(3sqrt(Arb(3)))) < tiny
        @test abs(exact - hessian_bound_2d(box, 1).interior) < tiny
        @test 0 < exact - zones(Arb(9459 // 16384)) < 1 // 10000000
    end

    @testset "Velocity, acceleration and pressure of travelling harmonic modes" begin
        h = Harmonics([0])
        g = geometry(Dict(), (2,1 // 2), Inf, (16,12))
        xy, z = (1 // 3, -1 // 7), -3 // 8
        ρ = 1025
        for time in (0, 1 // 3), fraction in (0, 3 // 4, 1)
            sn, cs = sincos(Arb(3 // 2)*time)
            a = Acb(-sn, -cs)/4
            b = Acb(-cs, sn)*3/8
            line = v -> Harmonics([Arb(0), Arb(0), real(v)], [Arb(0), -imag(v)])
            trial = line(fraction*a)
            rate = line(fraction*b)
            p = certify_1d(prepare(eulerian(h, line(a), Inf), 256), trial; σ=1)
            q = certify_1d(prepare(eulerian(h, line(b), Inf), 256), rate; σ=1)
            r = certify_kinematics_1d(p, q, trial, rate, xy[1], z; density=ρ)
            wave = travelling_wave((2,), (xy[1],), z, time, ρ)
            check_wave(r, wave, fraction)
            u = fraction .* wave.u
            G = fraction * wave.hessian
            e = certify_kinematics_1d(p, q, u, G, -z; density=ρ)
            @test e.depth == -z && e.potential_rate_bound == q.R
            @test abs(e.acceleration_bound - r.acceleration_bound) < tiny
            @test abs(e.pressure_bound - r.pressure_bound) < tiny

            pair = v -> Dict((3,-1)=>v/2, (-3,1)=>conj(v)/2)
            φ, χ = pair(fraction*a), pair(fraction*b)
            p2 = certify_2d(g, pair(a), φ; band=(3,1), degree=2)
            q2 = certify_2d(g, pair(b), χ; band=(3,1), degree=2)
            r2 = certify_kinematics_2d(p2, q2, φ, χ, xy, z, g; density=ρ)
            oblique = travelling_wave((3 // 2, -2), xy, z, time, ρ)
            check_wave(r2, oblique, fraction)
            U = fraction .* oblique.u
            e2 = certify_kinematics_2d(p2, q2, U, fraction*oblique.hessian, -z; density=ρ)
            @test e2.depth == -z && e2.potential_rate_bound == q2.R
            @test abs(e2.pressure_bound - r2.pressure_bound) < tiny
            @test all(encloses.(gradient(pair(a), xy, z, g), oblique.u))
        end
    end

    @testset "Boundary conditions, graph inversion and incompatible inputs" begin
        h = Harmonics([0])
        one = Harmonics([0,1])
        p = certify_1d(prepare(eulerian(h, one, 2), 256), one; σ=1)
        q = certify_1d(prepare(eulerian(h, h, 2), 256), h; σ=1)
        r = certify_kinematics_1d(p, q, one, h, 0, -2)
        @test all(v -> encloses(v, Arb(0)), r.velocity)
        @test all(v -> abs(v) < tiny, r.velocity)
        @test abs(r.pressure) < tiny
        @test encloses(r.pressure, Arb(0))
        @test_throws ArgumentError certify_kinematics_1d(p, q, h, h, 0, -1)
        @test_throws DomainError certify_kinematics_1d(p, q, one, h, 0, 0)
        @test_throws DomainError certify_kinematics_1d(p, q, one, h, 0, -3)
        @test_throws ArgumentError certify_kinematics_1d(p, q, (0,0), 1, 1; density=0)
        @test_throws DimensionMismatch certify_kinematics_1d(p, q, (0,), 1, 1)
        @test_throws DimensionMismatch Harmonics(Int[])
        @test_throws DimensionMismatch Harmonics([0,1], [1,2])
        @test_throws ArgumentError Harmonics([Inf])
        @test_throws ArgumentError certify_1d(p.grid, one; σ=1, sample_count=3)
        @test_throws ErrorException prepare(eulerian(Harmonics([-2]), h, 1), 16)
        @test_throws ErrorException prepare(Surface(Harmonics([0,0],[2]), h, h, 1), 16)
        @test_throws ArgumentError conformal_surface([1], 1, Inf, 0, 1)

        graph = conformal_surface([1 // 16], Inf, Inf, 0, 1)
        c = certify_1d(prepare(graph, 128), h; σ=1)
        θ = Arb(1 // 3)
        x = θ + sin(θ)/16
        result = certify_kinematics_1d(c, c, h, h, x, -1)
        @test abs(result.depth - (1 + cos(θ)/16)) < tiny
        @test_throws ArgumentError certify_kinematics_1d(p, c, (0,0), 1, 1)
        @test_throws DomainError strip_bound(c, -1)
        @test strip_bound(c, 1) < strip_bound(c, 0)
        @test hessian_bound_1d(c, 1).radius < 1

        g = geometry(Dict(), (2,1), 2, (12,16))
        a = Dict((1,-1)=>1)
        d = certify_2d(g, a, a; band=(1,1), degree=2)
        vel = gradient(a, (1,0), -2, g)
        @test abs(vel[3]) < tiny
        @test abs(vel[1] + sin(Arb(1 // 2))/(2cosh(sqrt(Arb(5))))) < tiny
        @test_throws DomainError certify_kinematics_2d(d, d, (0,0,0), 1, -1)
        @test_throws DomainError certify_kinematics_2d(d, d, a, a, (0,0), 1, g)
        @test_throws DomainError certify_kinematics_2d(d, d, a, a, (0,0), -3, g)
        @test_throws ArgumentError certify_kinematics_2d(d, d, Dict(), a, (0,0), -1, g)
        @test_throws ArgumentError atdepth(d, -1)
        @test_throws ArgumentError arbspectrum(Dict((0,1)=>Inf))
        @test_throws ArgumentError arbspectrum(Dict((1,2,3)=>1))
        @test_throws InexactError geometry(Dict(), (1,1), 1, (typemax(Int),2))
        @test_throws ErrorException geometry(Dict((1,0)=>1), (1,1), 1, (8,8))
        @test_throws ErrorException certify_2d(g, a, a; band=(1,0))
        @test_throws ErrorException certify_2d(g, a, a; band=(1,1), degree=1)
        @test_throws ErrorException certify_2d(g, a, a; band=(1,1), density=0)
        @test_throws ArgumentError crest_enclosure(g; levels=-1)
    end

    @testset "Certificate inputs and non-dyadic bed clearance" begin
        h = Harmonics([0])
        depth = 1 // 10
        p = certify_1d(prepare(conformal_surface([0], depth, depth, 0, 1), 64), h; σ=1)
        @test_throws ArgumentError certify_kinematics_1d(p, (0,0), 0, 1)
        @test_throws ArgumentError certify_kinematics_1d(p, h, h, 0, -1)
        @test_throws ArgumentError certify_kinematics_1d(nothing, p, (0,0), 0, 1)
        @test_throws ArgumentError certify_kinematics_1d(p, (; grid=p.grid), (0,0), 0, 1)
        @test_throws ArgumentError certify_kinematics_1d(p, nothing, h, h, 0, -1)
        @test_throws DomainError strip_bound(p, depth)
        @test_throws DomainError certify_kinematics_1d(p, p, h, h, 0, -depth)
        inside = depth - 1 // 10^6
        @test iszero(strip_bound(p, inside))
        @test iszero(certify_kinematics_1d(p, p, h, h, 0, -inside).pressure)
        g = geometry(Dict(), (1,1), depth, (8,8))
        d = certify_2d(g, Dict(), Dict(); band=(0,0), degree=2)
        @test_throws DomainError certify_kinematics_2d(d, d, Dict(), Dict(), (0,0), -depth, g)
        @test iszero(certify_kinematics_2d(d, d, Dict(), Dict(), (0,0), -inside, g).pressure)
    end

    @testset "Real elevation and bounded crest refinement" begin
        flat = geometry(Dict((1,0)=>im, (-1,0)=>im), (1,1), Inf, (4,4))
        @test isempty(flat.eta) && all(iszero, flat.norms) && all(iszero, flat.samples)
        f = crest_enclosure(flat; levels=40)
        @test f.cells == 16 && iszero(f.low) && iszero(f.high)
        a = geometry(Dict((1,0)=>1, (0,1)=>1), (1,1), Inf, (8,8))
        @test length(a.eta) == 4 && all(==(1//2), values(a.eta))
        @test a.samples[1] == 2 && a.samples[5] == 0 && a.samples[37] == -2
        b = crest_enclosure(a; levels=4)
        @test b.low <= 2 <= b.high
        ridge = geometry(Dict((1,0)=>-im, (0,0)=>im), (1,1), Inf, (8,8))
        @test !haskey(ridge.eta, (0,0)) && ridge.eta[(1,0)] == -im//2
        @test ridge.eta[(-1,0)] == conj(ridge.eta[(1,0)])
        r = crest_enclosure(ridge; levels=40, maxcells=256)
        @test r.cells <= 256 && r.low <= 1 <= r.high
        @test r.xlo <= Arb(π)/2 <= r.xhi && r.ylo <= 0 && r.yhi >= 7Arb(π)/4
        @test isequal(crest_enclosure(ridge; levels=40, maxcells=1),
                      crest_enclosure(ridge; levels=0))
        @test_throws ArgumentError crest_enclosure(flat; maxcells=0)
    end

    @testset "Continuous residual, discarded modes and crest localization" begin
        g = geometry(Dict((1,0)=>1 // 10), (1,2), Inf, (12,8))
        a = Dict((1,0)=>1)
        r = certify_2d(g, Dict(), a; band=(1,0), degree=4, refinement=2, density=2)
        @test r.Rlow <= exp(Arb(1 // 10)) <= r.R
        @test all(>(0), r.dropped) && all(>(0), r.trunc)
        @test hessian_bound_2d(r, 1).radius < 1
        far = certify_2d(g, Dict(), a; band=(0,0), degree=3)
        @test far.far[1] >= lbound(Arb, exp(Arb(1 // 10)))
        @test far.R >= far.far[1] && iszero(far.Rlow)
        e = certify_2d(g, Dict(), Dict(); band=(1,0), extra=(1,2,3))
        @test (e.R,e.D1,e.D2) == (1,2,3)
        @test_throws ArgumentError certify_kinematics_2d(r, e, Dict(), Dict(), (0,0), -1, g)
        shifted = geometry(Dict((1,0)=>-im, (0,1)=>-im), (2,3), Inf, (12,12))
        ce = crest_enclosure(shifted; levels=6)
        @test ce.low <= 2 <= ce.high
        @test ce.xlo <= Arb(π) <= ce.xhi && ce.ylo <= 3Arb(π)/2 <= ce.yhi
        @test ce.xhi - ce.xlo < 1 // 10
        @test_throws ArgumentError certify_kinematics_2d(r, e, a, Dict(), (0,0), -1, shifted)
    end

    @testset "Physical scales and reference heights" begin
        phase = [2π*j/16 for j in 0:15]
        for L in (2π, 10.0)
            # Suppress the entire unit-amplitude sine. Its exact velocity
            # at physical depth s has magnitude k₀ exp(−k₀ s).
            k0 = 2Arb(π)/Arb(L)
            f = kinematics(L, zero(phase), sin.(phase); order=1, cutoff=0)
            a = certify_field(f; n=256, σ=1, sample_count=16)
            @test abs(a.cert.R - 1) < 1e-13
            @test abs(a.velocity_scale - k0) < tiny
            @test abs(a.depth_scale * a.length_scale - 1) < tiny
            @test abs(a.graph_physical - 3k0) < 1e-12
            bound = a.velocity_scale * bounds_at_depth(a.cert, 1/k0*a.depth_scale).best
            @test k0*exp(-Arb(1)) < bound < 1.274*k0

            # The finite-depth case overflows a binary64 cosh quotient.
            for h in (Inf, 2.0, 2000.0)
                eta = fill(0.25, 16)
                f = kinematics(L, eta, sin.(phase); order=1, depth=h, reference=:crest)
                r = certify_field(f; n=256, σ=1)
                weight = isinf(h) ? exp(-k0/4) : cosh(k0*h)/cosh(k0*(Arb(h)+1 // 4))
                @test abs(r.trial.s[1] - weight) < 1e-13
                @test abs(r.grid.surface.elevation.c[1] - k0/4) < tiny
                @test r.cert.R < 1e-13 && r.graph_physical < 1e-11
                if isfinite(h)
                    @test abs(r.grid.surface.depth - k0*h) < tiny
                end
            end
        end
        for T in (Float32, Double64, BigFloat)
            x = T.(0:8) .* (2T(π)/9)
            f = kinematics(T(10), zero(x), sin.(x); order=1)
            r = certify_field(f; n=128, σ=1)
            @test abs(r.trial.s[1] - 1) < 1e-6
            @test abs(r.velocity_scale - Arb(π)/5) < tiny
            @test r.cert.R < 1e-20
        end

        # A sine on a rectangular torus is split between opposite modes.
        # The marker (1,−1) tests the sign of the transverse wavenumber.
        xy = (10.0,14.0)
        p = phase[1:2:end]
        psi = sin.(p .- transpose(p))
        for h in (Inf, 2.0, 2000.0)
            f = kinematics(xy, fill(0.25, size(psi)), psi; order=1, depth=h)
            r = certify_field(f; degree=14)
            k = 2Arb(π)*hypot(Arb(1 // 10), Arb(1 // 14))
            w = isinf(h) ? exp(-k/4) : cosh(k*h)/cosh(k*(Arb(h)+1 // 4))
            @test abs(imag(r.trial[(1,-1)]) + w/2) < 1e-13
            @test abs(r.trial[(1,-1)] - conj(r.trial[(-1,1)])) < tiny
            @test all(abs.(2Arb(π) .* r.geometry.scale .- xy) .< tiny)
            @test r.cert.R < 1e-12 && r.graph_physical < 1e-10
            @test r.graph_physical == r.cert.graph
            v = gradient(r.trial, (0,0), 0, r.geometry)
            @test abs(v[1] - w*2Arb(π)/10) < 1e-13
            @test abs(v[2] + w*2Arb(π)/14) < 1e-13
            @test abs(v[3]) < 1e-13
        end
        f = kinematics(xy, zero(psi), psi; order=1, cutoff=(0,0))
        r = certify_field(f; band=(4,4), Q=(12,12), degree=2, density=2)
        @test abs(r.cert.R - 1) < 1e-13
        @test abs(atdepth(r.cert, 1) - 3 // 2) < 1e-12
    end

    @testset "Combined potential and rate in a 100 metre period" begin
        L, ρ = 100, 1025
        x, z = 7, -3
        physical_k = setprecision(Arb, 320) do
            2Arb(π) / L
        end
        wave = travelling_wave((physical_k,), (x,), z, 0, ρ)
        # At time zero the surface trace is sin(k₀x)/4 and the physical
        # rate is −3cos(k₀x)/8. The four sampled values are exact.
        for cutoff in (0, 1)
            f = kinematics(L, zeros(4), [0., 0.25, 0., -0.25]; order=1, cutoff)
            a = certify_field(f; n=256, σ=1)
            k0 = a.velocity_scale
            surface = a.grid.surface
            trace = Harmonics([Arb(0), -3/(8k0^2)])
            rate = iszero(cutoff) ? Harmonics([0]) : trace
            g = prepare(eulerian(surface.elevation, trace, surface.depth), 256)
            q = certify_1d(g, rate; σ=1)
            r = certify_kinematics_1d(a.cert, q, a.trial, rate, k0*x, k0*z; density=ρ)
            @test all(encloses.(k0 .* r.velocity, wave.u))
            @test all(encloses.(k0^3 .* r.eulerian_acceleration, wave.ut))
            @test all(encloses.(k0^3 .* r.acceleration, wave.ut .+ wave.adv))
            @test encloses(k0^2 * r.potential_rate, wave.χ)
            @test encloses(k0^2 * r.pressure, wave.p)
            if iszero(cutoff)
                @test k0 * r.velocity_bound >= wave.speed
                @test k0^2 * r.hessian_bound >= wave.hessian
                @test k0^3 * r.eulerian_accel_bound >= 3wave.speed/2
                @test k0^2 * r.pressure_bound >= abs(wave.p)
            else
                @test k0^2 * r.hessian_bound < tiny
                @test k0^3 * r.acceleration_bound < tiny
                @test k0^2 * r.pressure_bound < tiny
            end
        end
    end

    @testset "Public help is executable" begin
        for name in (:Harmonics, :Surface, :eulerian, :conformal_surface, :prepare,
                     :certify_1d, :bounds_at_depth, :strip_bound, :contour_bound,
                     :hessian_bound_1d, :certify_kinematics_1d, :ModeKey, :Geometry,
                     :geometry, :certify_2d, :atdepth, :crest_enclosure, :gradient,
                     :arbspectrum, :hessian_bound_2d, :certify_kinematics_2d,
                     :collar_bound, :decision, :upper_bound, :lower_bound,
                     :certify_field, :certify_hos)
            entry = Base.Docs.meta(IWK)[Base.Docs.Binding(IWK, name)]
            @test any(d -> occursin("jldoctest", join(d.text)), values(entry.docs))
        end
    end
end

end
