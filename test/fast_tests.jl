# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module FastKinematicsTests

using Test
using InternalWaveKinematics
using HighOrderSpectral: HOSProblem, PeriodicDomain, WaveState, West, DommermuthYue,
                         rhs!, flat_traces!, velocity_grid, physical!, stokes_wave
using DoubleFloats: Double64
import WaterWaveBase as B
import SteadyWaterWaves as SW

const K = InternalWaveKinematics

# An independent sum of real harmonic functions with a reflecting bed,
# Dommermuth and Yue (1987), Eqs. (2.11) and (2.12). The large-depth
# Nyquist example has a reflected part far below the working precision.
function harmonic_field(modes, x, z, h)
    T = typeof(z)
    phi = u = v = w = zero(T)
    for ((mx,my), c, s) in modes
        k = hypot(T(mx),T(my))
        sn, cs = sincos(mx*x[1]+my*x[2])
        if iszero(k)
            phi += c
            continue
        elseif isinf(h) || k*h > 500
            even = odd = exp(k*z)
        else
            even = cosh(k*(z+h))/cosh(k*h)
            odd = sinh(k*(z+h))/cosh(k*h)
        end
        amp = c*cs+s*sn
        phi += amp*even
        u += mx*(s*cs-c*sn)*even
        v += my*(s*cs-c*sn)*even
        w += k*amp*odd
    end
    (; phi, u=(u,v), w)
end

function speed_error(a,b)
    v = length(b.u) == 2 ? b.u[2] : zero(a.v)
    sqrt((a.u-b.u[1])^2+(a.v-v)^2+(a.w-b.w)^2)
end

@testset "Harmonic fields on physical grids" begin
    modes = [((2,1),0.12,-0.05),((1,-2),0.08,0.06),
             ((0,0),0.17,0.)]

    nx,ny = 19,16
    nodes = [(2pi*i/nx,2pi*j/ny) for i in 0:nx-1,j in 0:ny-1]
    for h in (Inf,1.3)
        top = map(nodes) do x
            eta = 0.008 + 0.025cos(x[1]-x[2]+0.12)
            (; eta, psi=harmonic_field(modes,x,eta,h).phi)
        end
        p = HOSProblem(PeriodicDomain((nx,ny),(2pi,2pi));depth=h,order=6,gravity=1)
        s = WaveState(p,getproperty.(top,:eta),getproperty.(top,:psi))
        f = kinematics(p,s;reference=:crest)
        direct = kinematics(p.domain.lengths, getproperty.(top,:eta), getproperty.(top,:psi);
                            depth=h, order=6)
        @test kinematic_point(direct, (0.21,-0.37), -0.4).u ≈ kinematic_point(f, (0.21,-0.37), -0.4).u
        a = kinematic_point(f,(0.21,-0.37),-0.4)
        b = harmonic_field(modes,(0.21,-0.37),-0.4,h)
        @test abs(a.phi-b.phi) < 2e-8
        @test speed_error(a,b) < 5e-8
        @test a.phi_t === nothing && a.dynamic_pressure === nothing
        @test !a.indicator.physical
        plane = kinematic_grid(f,[-0.4,0.02])
        @test all(getproperty.(plane[:,:,1],:wet))
        @test any(t -> !t.wet && isnan(t.phi),plane[:,:,2])
        @test kinematic_section(f,[-0.4];axis=1,index=7)[:,1] == plane[:,7,1]
        @test kinematic_section(f,[-0.4];axis=2,index=3)[:,1] == plane[3,:,1]
        bottom = isinf(h) ? -1.8 : -h
        terrain = kinematic_grid(f,[0.,0.4,1.];geometry=:terrain,bottom,atol=1e-11)
        surface = kinematic_surface(f;atol=1e-11)
        @test terrain[:,:,end] == surface
        coarse = kinematic_surface(f;plane=-0.1,degree=2)
        for I in (CartesianIndex(1,1),CartesianIndex(9,7),CartesianIndex(16,4))
            v = kinematic_point(f,nodes[I],f.eta[I])
            s = coarse[I]
            @test abs(v.phi-s.phi) <= s.indicator.phi
            @test hypot(hypot(v.u-s.u,v.v-s.v),v.w-s.w) <= s.indicator.velocity
        end
        isfinite(h) && @test all(iszero,getproperty.(terrain[:,:,1],:w))
        for I in CartesianIndices(nodes), l in 1:3
            eta = top[I].eta
            z = (bottom, bottom+0.4*(eta-bottom),eta)[l]
            b = harmonic_field(modes,nodes[I],z,h)
            @test speed_error(terrain[I,l],b) < 4e-7
            @test abs(terrain[I,l].phi-b.phi) < 8e-8
        end
        @test_throws DomainError kinematic_point(f,(0.,0.),1.)
        @test_throws ArgumentError kinematic_grid(f,[-0.2];geometry=:terrain,bottom=0.8)
        @test_throws DimensionMismatch kinematic_grid!(similar(plane),f,[-0.2])
        isinf(h) && @test_throws ArgumentError kinematic_grid(f,[0.4];geometry=:terrain)
    end
end

@testset "Nyquist representatives, native grids and generic arithmetic" begin
    for T in (Float32,Float64,Double64,BigFloat)
        p = HOSProblem(PeriodicDomain((8,6),(2T(pi),2T(pi));T);depth=T(200),order=1)
        psi = [T((-1)^(i+j)) for i in 0:7,j in 0:5]
        f = kinematics(p,WaveState(p,zero(psi),psi))
        x,y,z = T(0.113),T(0.222),-T(0.13)
        a = kinematic_point(f,(x,y),z)
        direct = kinematics((2T(pi),2T(pi)),zero(psi),psi; depth=T(200),order=1)
        @test abs(kinematic_point(direct,(x,y),z).phi-a.phi) < 200eps(one(T))
        ref = harmonic_field([((4,3),one(T)/2,zero(T)),
                              ((4,-3),one(T)/2,zero(T))],(x,y),z,T(200))
        @test a.phi isa T
        @test speed_error(a,ref) < 700eps(one(T))
        @test abs(a.phi-ref.phi) < 200eps(one(T))
        plane = kinematic_grid(f,[z])
        @test maximum(abs,getproperty.(plane,:u)) < 900eps(one(T))
        @test maximum(abs,getproperty.(plane,:v)) < 900eps(one(T))
        @test abs(plane[1,1,1].w-5exp(5z)) < 1200eps(one(T))
    end
end

@testset "The first and second graph-transfer coefficients" begin
    h,k,b = 0.85,2,-0.14
    n=17
    x=collect(0:n-1)*(2pi/n)
    p=HOSProblem(PeriodicDomain(n,2pi);order=1,depth=h)
    f=kinematics(p,WaveState(p,zero(x),cos.(k*x)))
    at(j) = kinematic_point(f,(0.,),b;method=:taylor,plane=0,degree=j).phi
    @test at(1)-at(0) ≈ b*k*tanh(k*h)
    @test at(2)-at(1) ≈ (b*k)^2/2
    # Scaling a nonzero constant source and target exercises the mixed term as well.
    a,b = 0.09,0.05
    coefficients=Float64[]
    for order in 1:3
        p=HOSProblem(PeriodicDomain(n,2pi);order,depth=h)
        f=kinematics(p,WaveState(p,fill(a,n),cos.(k*x));reference=b)
        push!(coefficients,kinematic_point(f,(0.,),b).phi)
    end
    @test coefficients[2]-coefficients[1] ≈ (b-a)*k*tanh(k*h)
    @test coefficients[3]-coefficients[2] ≈ (b^2-a^2)*k^2/2 + (a^2-a*b)*(k*tanh(k*h))^2
end

@testset "Modal and Taylor indicators against independent truths" begin
    n=49
    p=HOSProblem(PeriodicDomain(n,2pi);order=1,depth=Inf)
    s=WaveState(p)
    α=exp(-0.6)
    for k in 1:n÷2
        s.psi[k+1]=α^k/2
    end
    strip=(width=0.3,potential=inv(expm1(0.3)))
    f=kinematics(p,s;cutoff=8,strip)
    for x in (0.,0.31,2.84), z in (0.,-0.15,-0.8)
        w=α*exp(z+im*x)
        phi=real(w/(1-w))
        g=w/(1-w)^2
        for a in (kinematic_point(f,(x,),z),kinematic_point(f,(x,),z;method=:taylor,plane=-0.25,degree=3))
            @test a.indicator.physical
            @test abs(a.phi-phi) <= a.indicator.phi
            @test hypot(a.u+imag(g),a.w-real(g)) <= a.indicator.velocity
        end
    end
    # A constant elevated source has a known exact trace at zero. The stated
    # strip is intentionally narrower than the local disc above the target.
    a=0.125
    p=HOSProblem(PeriodicDomain(n,2pi);order=6)
    x=collect(0:n-1)*(2pi/n)
    strip=(width=0.07,potential=cosh(0.07),coefficient_error=1e-7)
    f=kinematics(p,WaveState(p,fill(a,n),exp(a).*cos.(x));reference=0,strip)
    @test isinf(kinematic_point(f,(0.2,),0.1).indicator.velocity)
    disc=(radius=0.5,potential=exp(0.5),velocity=exp(0.5))
    v=kinematic_point(f,(0.2,),0.1;method=:taylor,plane=0.,degree=5,disc)
    @test isfinite(v.indicator.velocity)
    @test hypot(v.u+exp(0.1)*sin(0.2),v.w-exp(0.1)*cos(0.2)) <= v.indicator.velocity
    @test_throws DomainError kinematic_point(f,(0.,),0.1;method=:taylor,plane=0.,disc=merge(disc,(radius=0.04,)))
    # Malformed bounds name the fields they need.
    @test_throws ArgumentError kinematic_point(f,(0.2,),0.1;method=:taylor,plane=0.,degree=5,disc=0.5)
    @test_throws ArgumentError kinematic_point(f,(0.2,),0.1;method=:taylor,plane=0.,degree=5,disc=(radius=0.5,potential=1.))
    @test_throws ArgumentError kinematics(p,WaveState(p,fill(a,n),exp(a).*cos.(x));strip=0.07)
    @test_throws ArgumentError kinematics(p,WaveState(p,fill(a,n),exp(a).*cos.(x));strip=(width=0.07,))
    # A real two-dimensional mode tests both independent finite-sum remainders.
    d=PeriodicDomain((17,13),(2pi,2pi))
    p=HOSProblem(d;order=1,depth=0.9)
    s=WaveState(p)
    s.psi[3,2]=0.2-0.1im
    s.psi[6,3]=-0.014+0.03im
    modes=[((2,1),0.4,0.2),((5,2),-0.028,-0.06)]
    f=kinematics(p,s;cutoff=(3,2))
    for z in (-0.85,-0.35,-0.12), x in ((0.,0.),(0.32,0.15))
        v=kinematic_point(f,x,z;method=:taylor,plane=-0.3,degree=2)
        exact=harmonic_field(modes,x,z,0.9)
        @test abs(v.phi-exact.phi) <= v.indicator.phi
        @test speed_error(v,exact) <= v.indicator.velocity
    end
    # An infinite set of oblique harmonics on a rectangular torus has a closed sum.
    p=HOSProblem(PeriodicDomain((33,29),(2pi,4pi));order=1)
    s=WaveState(p)
    κ=hypot(1.,0.5)
    σ=0.8
    for n in 1:14
        s.psi[n+1,n+1]=exp(-σ*κ*n)/2
    end
    s.psi[2,2]+=0.001
    f=kinematics(p,s;cutoff=(7,9),strip=(width=σ,potential=0.5,coefficient_error=0.001))
    for x in ((0.12,0.31),(2.,-0.44)), z in (0.,-0.7,-3.)
        t=exp(κ*(z-σ)+im*(x[1]+x[2]/2))
        phi=t/(1-t)
        g=t/(1-t)^2
        a=kinematic_point(f,x,z)
        @test a.indicator.physical
        @test abs(a.phi-real(phi)) <= a.indicator.phi
        @test hypot(hypot(a.u+imag(g),a.v+imag(g)/2),a.w-κ*real(g)) <= a.indicator.velocity
    end
end

@testset "Eulerian time differentiation and Bernoulli pressure" begin
    for truncation in (West(),DommermuthYue()), reference in (0.,0.04,:crest)
        p=HOSProblem(PeriodicDomain(17,2pi);order=4,gravity=1,depth=0.7,truncation)
        x=collect(0:16)*(2pi/17)
        s=WaveState(p,0.03*cos.(x),0.08*sin.(2x)+0.03*cos.(x))
        f=kinematics(p,s;unsteady=true,reference)
        a=kinematic_point(f,(0.27,),-0.14)
        direct=kinematics(2pi,0.03*cos.(x),0.08*sin.(2x)+0.03*cos.(x);
                          order=4,depth=0.7,unsteady=true,reference,
                          truncation=truncation isa West ? :west : :dommermuth_yue)
        @test kinematic_point(direct,(0.27,),-0.14).phi_t ≈ a.phi_t
        dt=1e-5
        du=rhs!(WaveState(p),p,s)
        function moved(step)
            v=WaveState(s.eta+step*du.eta,s.psi+step*du.psi)
            kinematic_point(kinematics(p,v;reference),(0.27,),-0.14).phi
        end
        @test abs(a.phi_t-(moved(dt)-moved(-dt))/(2dt)) < 2e-11
        @test a.dynamic_pressure ≈ -a.phi_t-(a.u^2+a.w^2)/2
        b=kinematic_point(f,(0.27,),-0.14;method=:taylor,plane=-0.35,degree=3)
        @test abs(a.phi_t-b.phi_t) <= b.indicator.phi_t
        @test abs(a.dynamic_pressure-b.dynamic_pressure) <= b.indicator.dynamic_pressure
        plane=kinematic_grid(f,[-0.14])
        @test plane[2].phi_t ≈ kinematic_point(f,(x[2],),-0.14).phi_t
        still=kinematics(p,WaveState(p,fill(.08,17),fill(.25,17));unsteady=true)
        v=kinematic_point(still,(.14,),-.3)
        @test v.phi_t ≈ -.08
        @test v.dynamic_pressure ≈ .08
    end
end

# The independent conformal wave uses the height normalization of
# Clamond and Dutykh (2018), Sections 5.3 to 5.5.
@testset "Stokes velocities at and beneath the crest" begin
    for h in (3.,Inf), steepness in (0.10,0.30,0.35)
        wave = SW.ssgw(h,steepness;nodes=1024)
        crest = wave.crest
        errors = Dict{Tuple{Int,Int},Vector{Float64}}()
        for n in (33,65), order in (3,7)
            data = SW.sample_uniform(wave, (0:n-1)*(2pi/n))
            srf = data.eta
            p = HOSProblem(PeriodicDomain(n,2pi);depth=h,gravity=1,order)
            state = WaveState(p,srf,data.psi)
            f = kinematics(p,state;reference=:crest,unsteady=true)
            errors[n,order] = map([0.,0.1,0.4,0.8]) do offset
                z = crest-offset
                exact = SW.bulk_fields(wave,0.,z)
                a = kinematic_point(f,(0.,),z)
                hypot(a.u-exact.velocity[1],a.w-exact.velocity[2])
            end
            # An off-axis query exercises two nonzero components and potential.
            x = 0.24
            z = only(SW.sample_uniform(wave,[x]).eta)-0.12
            exact = SW.bulk_fields(wave,x,z)
            a = kinematic_point(f,(x,),z)
            if n == 65 && order == 7
                @test hypot(a.u-exact.velocity[1],a.w-exact.velocity[2]) < 8e-4
                @test abs(a.phi-exact.potential) < 1e-4
                # SteadyWaterWaves stores the Bernoulli head, i.e. half
                # the speed-squared convention used by HighOrderSpectral.
                rate = -wave.speed*exact.velocity[1]+wave.speed^2/2-wave.bernoulli
                pressure = -rate-(exact.velocity[1]^2+exact.velocity[2]^2)/2
                @test abs(a.phi_t-rate) < 2e-4
                @test abs(a.dynamic_pressure-pressure) < 2e-4
                @test abs(a.dynamic_pressure-exact.pressure) < 2e-4
            end
        end
        @test maximum(errors[65,7]) < 3e-5
        @test maximum(errors[65,7][2:4]) < maximum(errors[65,3][2:4])/20
        if steepness >= 0.30
            @test errors[65,7][1] < errors[33,7][1]/100
        end
    end
end

@testset "Corrected transfer from two graphs and limits of continuation" begin
    x = collect(0:16)*(2pi/17)
    k, b = 2, -0.14
    v = cos.(k*x)
    for h in (0.85, Inf), a in (0., 0.09)
        r = h2_transfer(fill(a,17),fill(b,17),v,(2pi,);depth=h,order=12)
        λ = k*tanh(k*h)
        @test r.terms[1] == r.plane_traces[1] == v
        @test r.terms[2] ≈ (b-a)*λ*v
        @test r.terms[3] ≈ ((b*b-a*a)*k*k/2 + (a*a-a*b)*λ*λ)*v
        @test r.plane_traces[2] ≈ -a*λ*v atol=2e-14
        factor = isinf(h) ? exp(k*(b-a)) : cosh(k*(h+b))/cosh(k*(h+a))
        @test maximum(abs,r.potential-factor*v) < 5e-13
        @test r.potential ≈ sum(r.terms)
    end
    large = cos.(2 .* (0:64) .* (2pi/65))
    translated = h2_transfer(0.6,0.05,large,2pi;order=16)
    @test maximum(abs,translated.potential-exp(-1.1)*large) < 1e-8
    e = 0.02cos.(x)
    @test h2_transfer(e,e,v,2pi).potential ≈ v
    @test h2_transfer(e,b,v,2pi;order=0).potential == v
    @test_throws ArgumentError h2_transfer(e,b,v,2pi;order=-1)
    # A product of oblique modes verifies that both graph factors act
    # after the vertical multiplier and that the mixed term has its sign.
    v2 = [cos(2a-b) for a in x, b in x]
    e2 = [0.03cos(a+b) for a in x, b in x]
    r2 = h2_transfer(e2,2*e2,v2,(2pi,2pi);order=2)
    @test r2.terms[2] ≈ sqrt(5)*e2 .* v2
    mixed = [0.015sqrt(5)*(3cos(3a)+sqrt(5)*cos(a-2b)) for a in x, b in x]
    @test r2.terms[3] ≈ 7.5 * e2 .* e2 .* v2 - e2 .* mixed
    @test transfer_radius(2, 0.6, 1) ≈ hypot(1,pi/4)/0.6
    @test transfer_radius(2,-1.5,1) < 1
    @test isinf(transfer_radius(2,1,Inf)) && isinf(transfer_radius(2,0,2))
    @test_throws DomainError transfer_radius(0,1,1)
    @test_throws DomainError transfer_radius(2,1,-1)
    @test_throws DomainError disc_criterion(1,0,1,-1)
    @test !disc_criterion(1,0,1,1).inside
    @test isinf(disc_criterion(0,1,1,3).critical_d)
    # The packet's periodic poles are above the low crest and below the
    # high one. The geometric velocity tail grows only at the latter.
    eta(x) = 0.15*(1+0.5cos(4x))*cos(8x)
    pole = pi/4
    q(x) = exp(eta(x)-0.12-im*(x-pole))
    packet(x) = sum(j*c*exp(j*(eta(x)-im*x)) for (j,c) in zip((4,8,12),(.010,.015,.004)))
    for x0 in (0.,pole)
        t = q(x0)
        exact = packet(x0)+0.025t/(1-t)
        for j in (12,24)
            approx = packet(x0) + 0.025sum(t^i for i in 1:j)
            @test abs(approx-exact) ≈ 0.025abs(t)^(j+1)/abs(1-t)
        end
    end
    @test abs(q(0.)) > 1 > abs(q(pole))
    for d in (0.48,1.30,2.70,3.60)
        disc = disc_criterion(pole,0.12,eta(0.),d)
        @test disc.critical_d ≈ 2.989882262228975
        @test disc.value ≈ (pi/4)^2+(d-0.105)^2-d*d
        @test disc.inside == (d > disc.critical_d)
    end
end

@testset "Strict Taylor discs and extreme shape radii" begin
    # The squared gap is exactly 15² + 25² - 50d = 50(17 - d).
    boundary = disc_criterion(15, 0, 25, 17)
    @test boundary === (value=0.0, inside=false, critical_d=17.0)
    for d in (prevfloat(17.0), nextfloat(17.0))
        result = disc_criterion(15, 0, 25, d)
        @test result.value == 50*(17-d)
        @test result.inside == (d > 17)
    end
    # Converting both heights to Float64 first changes the separation.
    @test disc_criterion(1, 2^53+1, 2^53+2, 1).value == 0
    @test disc_criterion(3//10, 0, 1//2, 17//50).value == 0
    # Strict membership survives even if the squared gap rounds to zero.
    s = 1e-200
    tiny = disc_criterion(s, 0, s, nextfloat(s))
    @test tiny.inside && iszero(tiny.value) && tiny.critical_d == s
    @test !disc_criterion(s, 0, s, prevfloat(s)).inside
    # The difference of the heights overflows, but the threshold is finite.
    huge = disc_criterion(1.0, -1e308, 1e308, 1.5e308)
    @test huge.inside && huge.critical_d ≈ 1e308
    @test huge.value == -Inf
    @test disc_criterion(1.0, -1e308, 1e308, 1e308).value == 1
    @test disc_criterion(0.0, 0.0, 0.25, 1e308).value ≈ -5e307
    @test transfer_radius(1e-309, 1e308, 1.0) ≈ 15.707963267948966

    for T in (Float32, Float64, Double64, BigFloat)
        for offset in (-16eps(T), zero(T), 16eps(T))
            result = disc_criterion(T(15), zero(T), T(25), T(17)+offset)
            @test result.value isa T && result.value == -50offset
            @test result.inside == (offset > 0)
            @test result.critical_d isa T && result.critical_d == T(17)
        end
        # With k*a = 1/4 the imaginary component is 2π regardless of
        # the exponent. The unscaled 1/k overflows in fixed-width types.
        e = T === Float32 ? 127 : T === BigFloat ? 4096 : 1023
        a = ldexp(one(T), e)
        k = ldexp(one(T), -e-2)
        radius = transfer_radius(k, -a, one(T))
        @test radius isa T && isapprox(radius, 2T(pi); rtol=8eps(T))
        @test isapprox(transfer_radius(k, a, a), hypot(one(T), 2T(pi)); rtol=8eps(T))
        # The product k*a overflows here, even though the radius is finite.
        @test transfer_radius(a, a, one(T)) == ldexp(one(T), -e)
        if T !== BigFloat
            @test isinf(transfer_radius(k, k, one(T)))
        end
    end
end

@testset "Fourier normalization, Nyquist projection and harmonic least squares" begin
    for T in (Float32, Float64, Double64, BigFloat)
        L = 2T(pi)
        tol = 500eps(T)
        for ns in ((8,), (7,), (8,6), (7,5))
            fft = K.RealTransforms(T,ns)
            a = reshape([cos(T(j)) for j in 1:prod(ns)],ns)
            c = K.forward!(similar(fft.scratch),fft,a)
            @test abs(c[1]-sum(a)/length(a)) < tol
            @test maximum(abs,K.backward!(similar(a),fft,c)-a) < tol
            z = zeros(Complex{T},K.packed_size(K.padded_sizes(T,ns,2)))
            K.lift_spectrum!(z,c,ns)
            @test K.restrict_spectrum!(similar(c),z,ns) ≈ c atol=tol
        end
        x = [L*i/13 for i in 0:12]
        y = [L*i/9 for i in 0:8]
        for h in (T(2), T(Inf))
            C(k,z) = isinf(h) ? exp(k*z) : cosh(k*(h+z))/cosh(k*h)
            e = cos.(x)/25
            odd = [C(2,z)*sin(2u) for (u,z) in zip(x,e)]
            v = [1+C(1,z)*cos(u) for (u,z) in zip(x,e)] + odd
            fit = modal_fit(x,e,v,3; depth=h)
            @test fit.c ≈ T[1,1,0,0] atol=tol
            @test fit.s ≈ T[0,1,0] atol=tol
            @test fit.residual_max < tol
            @test isfinite(fit.condition) && fit.condition >= 1
            T == Float64 && @test Harmonics(fit.c,fit.s) isa Harmonics
            r = -T(1)/8
            symmetric = modal_fit(x,e,odd,3;depth=h,reference=r,symmetric=true)
            @test all(iszero,symmetric.c)
            @test symmetric.s ≈ T[0,C(2,r),0] atol=tol
            eta = [cos(u+v)/40 for u in x,v in y]
            psi = [1 + C(sqrt(T(2)),cos(u+v)/40)*sin(u-v) for u in x,v in y]
            fit2 = modal_fit(x,y,eta,psi,(1,1);depth=h,reference=r)
            @test fit2.residual_max < tol
            @test fit2.modes[(0,0)] ≈ one(T) atol=tol
            @test fit2.modes[(1,-1)] ≈ -im*C(sqrt(T(2)),r)/2 atol=tol
            @test fit2.modes[(-1,1)] == conj(fit2.modes[(1,-1)])
            @test length(fit2.modes) == 9
        end
    end
    @test_throws ArgumentError modal_fit(zeros(5),zeros(5),ones(5),1)
    @test_throws ArgumentError modal_fit([0.,1.],zeros(2),ones(2),1)
    @test_throws DimensionMismatch modal_fit(ones(4),zeros(3),ones(4),1)
    @test_throws ArgumentError modal_fit(zeros(5),zeros(5),zeros(5),ones(5),(-1,0))
end

@testset "Time derivative, gradient and material acceleration" begin
    for depth in (1.6, Inf), D in (1,2)
        ny = D == 1 ? 1 : 11
        sizes = D == 1 ? (15,) : (15,ny)
        lengths = ntuple(_ -> 2pi,D)
        # The harmonic wave travels at speed c along x. The given rates
        # make the advected-wave identity exact for this manufactured field.
        kx, ky = 2, D == 1 ? 0 : -1
        k = hypot(kx,ky)
        phase = reshape([2pi*(kx*i/15+ky*j/ny) for i in 0:14,j in 0:ny-1],sizes)
        c = 0.87
        psi = 0.12sin.(phase)
        eta = zero(psi)
        psi_t = -0.12c*kx*cos.(phase)
        p = KinematicsProblem(sizes,lengths;depth,order=3,density=1025)
        f = kinematics(p,eta,psi;unsteady=true,eta_t=eta,psi_t)
        x = D == 1 ? (0.29,) : (0.29,-0.13)
        z = -0.17
        a = kinematic_acceleration(f,x,z)
        s = kinematic_point(f,x,z)
        g = a.gradient
        @test a.velocity == (D == 1 ? (s.u,s.w) : (s.u,s.v,s.w))
        @test s.phi_t ≈ -c*s.u
        @test g.ux+g.wz+(D == 1 ? 0.0 : g.vy) ≈ 0 atol=5e-16
        @test g.ux ≈ -kx*kx*s.phi
        @test g.wz ≈ k*k*s.phi
        @test g.uz ≈ s.u*(isinf(depth) ? k : k*tanh(k*(depth+z)))
        if D == 1
            @test g.uz == g.wx
            @test a.total[1] ≈ (s.u-c)*g.ux+s.w*g.uz
            @test a.total[2] ≈ (s.u-c)*g.wx+s.w*g.wz
        else
            @test g.uy ≈ -kx*ky*s.phi
            @test g.vy ≈ -ky*ky*s.phi
            @test g.vz ≈ ky/kx*g.uz
            @test a.total[2] ≈ (s.u-c)*g.uy+s.v*g.vy+s.w*g.vz
            @test a.total[3] ≈ (s.u-c)*g.uz+s.v*g.vz+s.w*g.wz
        end
        @test a.total == a.eulerian .+ a.convective
        taylor = kinematic_acceleration(f,x,z;method=:taylor,plane=-0.4,degree=16)
        @test maximum(abs,taylor.total .- a.total) < 1e-13
        dt = 1e-5
        function shifted(t)
            v = kinematics(p,eta,psi+t*psi_t)
            only(B.subsurface_velocity(v, [(x...,z)]))
        end
        approx = (shifted(dt) .- shifted(-dt)) ./ (2dt)
        @test maximum(abs,approx .- a.eulerian) < 5e-11
        pts = [(x...,z),(x...,-0.34)]
        velocities = B.subsurface_velocity(f,(collect(pt) for pt in pts))
        vals = B.subsurface_kinematics(f,pts)
        @test eltype(velocities) == NTuple{D+1,Float64}
        @test eltype(vals) == NamedTuple{(:velocity,:acceleration,:pressure),
                                         Tuple{NTuple{D+1,Float64},NTuple{D+1,Float64},Float64}}
        @test vals[1].velocity == velocities[1] == a.velocity
        @test vals[1].acceleration == a.total
        @test vals[1].pressure == 1025s.dynamic_pressure
        @test B.subsurface_kinematics(f,pts;density=1)[1].pressure == s.dynamic_pressure
        @test B.subsurface_kinematics(p,(;eta,psi),pts;eta_t=eta,psi_t) == vals
        @test B.subsurface_velocity(p,(eta,psi),pts) == velocities
        @test isempty(B.subsurface_kinematics(f,()))
        @test_throws ArgumentError B.subsurface_kinematics(f,pts;density=-1)
        @test_throws DimensionMismatch B.subsurface_velocity(f,[x])
        @test_throws DomainError B.subsurface_velocity(f,[(x...,0.1)])
        steady = kinematics(p,eta,psi)
        @test_throws ArgumentError kinematic_acceleration(steady,x,z)
        @test_throws ArgumentError B.subsurface_kinematics(steady,pts)
        for v in (p,f,s,s.indicator)
            @test !isempty(sprint(show,v))
            @test !isempty(sprint(show,MIME"text/plain"(),v))
        end
    end

    # At a tie all nodes have the same height, but only the fastest one
    # gives the right derivative of the sampled crest. A fixed plane and
    # a moving plane differ at finite truncation order.
    x = collect(0:16)*(2pi/17)
    e = fill(0.15,17)
    v = sin.(x)
    et = -cos.(x)
    vt = 0.02cos.(2x)
    sample(t,r) = kinematic_point(kinematics(2pi,e+t*et,v+t*vt;order=2,reference=r),(0.31,),-0.2)
    for reference in (:crest,0.15)
        f = kinematics(2pi,e,v;order=2,unsteady=true,eta_t=et,psi_t=vt,reference)
        dt = 1e-5
        y0, y1, y2 = sample(0.,reference), sample(dt,reference), sample(2dt,reference)
        value = kinematic_point(f,(0.31,),-0.2)
        accel = kinematic_acceleration(f,(0.31,),-0.2)
        @test abs(value.phi_t-(-3y0.phi+4y1.phi-y2.phi)/(2dt)) < 1e-9
        @test abs(accel.eulerian[1]-(-3y0.u+4y1.u-y2.u)/(2dt)) < 1e-9
        @test abs(accel.eulerian[2]-(-3y0.w+4y1.w-y2.w)/(2dt)) < 1e-9
    end
end

@testset "Surface rates and all flat traces on the public HOS grid" begin
    for dims in ((8,), (7,6)), depth in (1.2,Inf), order in (1,3),
        (scheme,truncation) in ((West(),:west),(DommermuthYue(),:dommermuth_yue))
        lengths = map(_->2pi,dims)
        p = HOSProblem(PeriodicDomain(dims,lengths); depth,order,gravity=1,truncation=scheme)
        e = reshape([0.02sin(j)+0.03 for j in 1:prod(dims)],dims)
        v = reshape([0.04cos(j) for j in 1:prod(dims)],dims)
        state = WaveState(p,e,v)
        grid = velocity_grid(p)
        ter = flat_traces!([zeros(ComplexF64,grid.spectral_size) for _ in 1:order],p,state)
        problem = KinematicsProblem(dims,lengths;depth,order,truncation)
        f = kinematics(problem,e,v;unsteady=true)
        a = K.trace_data(problem,f.work.fft,e,v)
        @test all(isapprox.(ter,a.traces;atol=1e-14))
        de,dp = K.surface_rates(problem,a)
        du = rhs!(WaveState(p),p,state)
        @test de ≈ du.eta atol=2e-14
        @test dp ≈ du.psi atol=2e-14
        via_hos = kinematics(p,state;unsteady=true)
        if order == 1 && depth == Inf && truncation === :west
            @test_throws DimensionMismatch KinematicField(problem,e,v,grid.sizes,state.eta,empty(ter))
            @test_throws ArgumentError KinematicField(problem,e,v,dims,state.eta,ter)
            @test_throws DimensionMismatch KinematicField(problem,e,v,grid.sizes,similar(state.eta,dims),ter)
        end
        pt = map(_->0.18,dims)
        @test kinematic_point(via_hos,pt,-0.1).phi_t ≈ kinematic_point(f,pt,-0.1).phi_t atol=3e-14
        @test maximum(abs,kinematic_acceleration(via_hos,pt,-0.1).total .-
                          kinematic_acceleration(f,pt,-0.1).total) < 3e-13
    end
    x = collect(0:10)*(2pi/11)
    e, v = 0.01cos.(x), 0.04sin.(x)
    r = K.compute_flat_trace_rates(2pi,0.8,4,e,v,v,e)
    trace(t) = K.compute_flat_traces(2pi,0.8,4,e+t*v,v+t*e)
    dt = 1e-5
    approx = (trace(dt)-trace(-dt))/(2dt)
    @test all(i -> maximum(abs,approx[i]-r[i]) < 2e-12, 1:4)
end

@testset "Analytic time bounds and oblique geometric sums on a Taylor disc" begin
    # An oblique geometric series has common radial factor q. A constant
    # multiple of the potential is its prescribed Eulerian derivative.
    n = 17
    σ = 0.9
    α = sqrt(2.)
    r = -0.15
    x = (0.2,-0.3)
    t = exp(α*(0.0-σ)+im*sum(x))
    truth = t/(1-t)
    slope = t/(1-t)^2
    p = HOSProblem(PeriodicDomain((n,n),(2pi,2pi));order=1)
    s = WaveState(p)
    for j in 1:8
        s.psi[j+1,j+1] = exp(-α*σ*j)/2
    end
    psi = physical!(zeros(n,n),p,s.psi)
    strip = (width=σ,potential=0.5,time_potential=1.,coefficient_error=1e-15,
             time_coefficient_error=2e-15)
    f = kinematics((2pi,2pi),zero(psi),psi;order=1,unsteady=true,eta_t=zero(psi),
                   psi_t=2psi,cutoff=(6,6),strip)
    radius = 0.45
    q = exp(α*(radius+r-σ))
    disc = (radius=radius,potential=q/(1-q),velocity=α*q/(1-q)^2,time_potential=2q/(1-q))
    a = kinematic_point(f,x,0.;method=:taylor,plane=r,degree=4,disc)
    b = kinematic_point(f,x,0.)
    for v in (a,b)
        @test v.indicator.physical
        @test isfinite(v.indicator.dynamic_pressure)
        @test abs(v.phi-real(truth)) <= v.indicator.phi
        @test abs(v.phi_t-2real(truth)) <= v.indicator.phi_t
        @test hypot(v.u+imag(slope),v.v+imag(slope),v.w-α*real(slope)) <= v.indicator.velocity
        @test abs(v.dynamic_pressure+2real(truth)+abs2(slope)) <= v.indicator.dynamic_pressure
    end
    @test a.u != b.u
end

@testset "Stokes waves on a line and a rectangle, two reference planes" begin
    for depth in (3., Inf), dims in ((33,), (33,5))
        lengths = map(_ -> 2pi,dims)
        p = HOSProblem(PeriodicDomain(dims,lengths); depth,gravity=1,order=9)
        w = stokes_wave(p; steepness=0.10)
        sw = SW.ssgw(depth,0.10;nodes=256)
        e, v = copy(w.state.eta), copy(w.state.psi)
        crest = kinematics(p,w.state;unsteady=true)
        still = kinematics(p,w.state;unsteady=true,reference=0)
        @test crest.reference == maximum(crest.eta)
        @test iszero(still.reference)
        @test w.state.eta == e && w.state.psi == v
        for x in (0.,0.2), z in (-0.4,0.05)
            point = length(dims) == 1 ? (x,) : (x,0.13)
            truth = SW.bulk_fields(sw,x,z)
            c = kinematic_point(crest,point,z)
            b = kinematic_point(still,point,z)
            @test hypot(c.u-truth.velocity[1],c.w-truth.velocity[2]) < 2e-7
            @test hypot(b.u-c.u,b.w-c.w) < 2e-7
            @test abs(c.v) < 1e-13
            @test abs(c.dynamic_pressure-truth.pressure) < 2e-7
            a = kinematic_acceleration(crest,point,z)
            @test hypot(a.total[1]-truth.acceleration[1],a.total[end]-truth.acceleration[2]) < 2e-6
        end
    end
    for dims in ((9,), (7,5))
        p = HOSProblem(PeriodicDomain(dims,map(_ -> 2pi,dims)); order=1)
        r = certify_hos(p, WaveState(p); cutoff=1)
        @test iszero(r.graph_physical)
    end
end

@testset "Nodal input, snapshot ownership, bounds and dry nodes" begin
    x = (0:16)*(2pi/17)
    e = 0.04cos.(x)
    v = sin.(x)
    box = B.PeriodicBoxDomain((2pi,), (17,); depth=1.5,gravity=9.81,density=1025.)
    p = KinematicsProblem(box;order=3)
    f = kinematics(box,e,v;order=3)
    @test f.lengths == p.lengths == (2pi,)
    @test f.density == p.density == 1025
    @test f.eta !== e && f.psi !== v
    @test f.eta == e && f.psi == v
    g = kinematic_grid(f,[-1.5,-0.1,0.,0.3])
    @test all(iszero,getproperty.(g[:,1],:w))
    @test all(s -> !s.wet && isnan(s.u) && isnan(s.indicator.velocity),g[:,end])
    @test any(s -> !s.wet,g[:,3]) && any(s -> s.wet,g[:,3])
    @test kinematic_section(f,[-0.1])[:,1] == g[:,2]
    @test kinematic_grid(f,[1.];geometry=:terrain)[:,1] == kinematic_surface(f)
    @test kinematic_point(f,(-0.5,),-0.1).u ≈ kinematic_point(f,(2pi-0.5,),-0.1).u
    @test_throws ArgumentError KinematicsProblem(1,2pi)
    @test_throws ArgumentError KinematicsProblem(9,2pi; order=0)
    @test_throws ArgumentError KinematicsProblem(9,2pi; truncation=:bogus)
    @test_throws ArgumentError kinematics(p,e,v;unsteady=true,eta_t=e)
    @test_throws ArgumentError kinematics(p,e,v;eta_t=e,psi_t=v)
    @test_throws ArgumentError kinematics(p,e,v;cutoff=25)
    @test_throws ArgumentError kinematics(p,e,v;reference=:mean)
    @test_throws DomainError kinematics(p,e,v;reference=-2.)
    @test_throws DimensionMismatch kinematics(p,zeros(9),v)
    @test_throws ArgumentError kinematics(p,e,fill(NaN,17))
    @test_throws DomainError kinematic_point(f,(0.,),-1.6)
    @test_throws DimensionMismatch kinematic_point(f,(0.,0.),-1.)
    @test_throws ArgumentError kinematic_point(f,(NaN,),-1.)
    @test_throws ArgumentError kinematic_point(f,(0.,),-1.;method=:other)
    @test_throws ArgumentError kinematic_point(f,(0.,),-1.;degree=1)
    @test_throws ArgumentError kinematic_point(f,(0.,),-1.;atol=0.)
    @test_throws DomainError kinematic_grid(f,[-0.1];geometry=:terrain)
    @test_throws ArgumentError kinematic_grid(f,[0.];geometry=:bogus)
    @test_throws ArgumentError kinematic_surface(f;degree=-1)
    @test_throws ArgumentError kinematic_section(f,[0.];axis=2)
    @test_throws ArgumentError kinematic_section(f,[0.];index=2)
end

@testset "Nodal wetness and physical length scales" begin
    e = repeat([0.,1.,0.,-1.],16)
    f = kinematics(13.,e,zero(e);order=1)
    @test kinematic_grid(f,[0.])[45,1].wet
    @test kinematic_point(f,(8.9375,),0.).wet
    for L in (1f-6,1f0)
        q = zeros(Float32,8)
        micro = kinematics(L,q,q;depth=L,order=1)
        @test_throws DomainError kinematic_point(micro,(0f0,),L)
        @test !kinematic_grid(micro,[L])[1,1].wet
        @test_throws DomainError kinematic_point(micro,(L/3,),nextfloat(0f0))
        wave = kinematics(L,L/16 .* Float32[0,1,0,-1],zeros(Float32,4);depth=L,order=1)
        @test_throws DomainError kinematic_point(wave,(L/8,),L/2)
    end

    for T in (Float32,Float64)
        Lx,Ly = T(13),T(29)
        n = 65
        v = [sinpi(T(64i)/n)+cospi(T(64i)/n) for i in 0:n-1]
        eta = v .* transpose(v)
        wave = kinematics((Lx,Ly),eta,zero(eta);order=1)
        surface = kinematic_surface(wave)
        @test all(s -> s.wet, surface)
        @test all(CartesianIndices(eta)) do I
            x = (Lx*(I[1]-1)/n,Ly*(I[2]-1)/n)
            kinematic_point(wave,x,eta[I]).wet
        end
    end
    bed = -0.5
    @test_throws DomainError kinematics(13.,e,zero(e);depth=-bed,order=1)
    @test_throws DomainError h2_transfer(e,0,e,13.;depth=-bed)
    @test_throws DomainError h2_transfer(0,e,e,13.;depth=-bed)
    @test kinematic_point(kinematics(13.,e/2,e;depth=-bed,order=1),(0.,),bed).wet
    p = HOSProblem(PeriodicDomain(length(e),13.);depth=-bed,order=2)
    @test_throws DomainError kinematics(p,WaveState(p,e,zero(e)))
end

@testset "Modal rank, periodic phases and finite coordinates" begin
    L = 17.3
    for x in ([8.65],[0.,L],[nextfloat(L/2)],[-L/2,3L/2])
        @test_throws ArgumentError modal_fit(x,zero(x),ones(length(x)),1;L,symmetric=true)
    end
    @test_throws ArgumentError modal_fit([NaN],[0.],[1.],0)
    @test_throws ArgumentError modal_fit([NaN],[0.],zeros(1,1),ones(1,1),(0,0))
    @test_throws ArgumentError modal_fit([0.],[Inf],[0.],[1.],(0,0))
    @test_throws ArgumentError modal_fit([0.,L/2,L],zeros(3),zeros(3),ones(3),(1,0);lengths=(L,L))
    # A tiny profile is well resolved at a sine maximum.
    fit = modal_fit([0.25],[-8.],[exp(-16pi)],1;L=1.,symmetric=true)
    @test fit.s[1] ≈ 1
    for s in (1e-170,1.,1e200)
        d = disc_criterion(s,0.,s,2s)
        @test d.inside && d.critical_d == s
        @test !disc_criterion(s,0.,s,s).inside
        @test !disc_criterion(s,0.,s,s/2).inside
    end
    @test !disc_criterion(0.,0.,0.,0.).inside
end

@testset "Graph identity and a common vertical shift" begin
    L = 17.3f0
    q = repeat(Float32[1,-1],32)
    a = 2f0 .+ repeat(Float32[1,0,-1,0],16)/64
    b = a .+ repeat(Float32[0,1,0,-1],16)/256
    for h in (Inf32,0.5f0)
        same = h2_transfer(a,copy(a),q,L;depth=h,order=8)
        @test same.potential == q == same.terms[1]
        @test all(iszero,same.terms[2:end])
        @test same.plane_traces[1] == q
        @test !iszero(same.plane_traces[2])
        other = h2_transfer(a,b,q,L;depth=h,order=8)
        @test other.plane_traces == same.plane_traces
        if isinf(h)
            centred = h2_transfer(a .- 2,b .- 2,q,L;order=8)
            @test other.terms == centred.terms
            @test other.potential == centred.potential
        end
    end
    for c in (0f0,2f0)
        field = kinematics(L,fill(c,64),q;order=8)
        t = kinematic_point(field,(0f0,),c)
        @test t.phi ≈ 1 && t.w ≈ 64Float32(pi)/L
    end
end

@testset "Strip bounds survive intermediate underflow" begin
    L = Float32(2pi)
    q = 5f-10 .* Float32[1,0,-1,0]
    width,B = 106f0,1f37
    @test Float64(first(q))*cosh(2pi*width/L) < B
    for (ls,v,x) in ((L,q,(0f0,)), ((L,L),repeat(q,1,4),(0f0,0f0)))
        strip = (; width,potential=B,time_potential=B)
        f = kinematics(ls,zero(v),v;order=1,cutoff=0,strip,unsteady=true,
                       eta_t=zero(v),psi_t=v)
        s = kinematic_point(f,x,0f0)
        @test s.indicator.physical && iszero(s.phi)
        @test s.indicator.phi >= first(q)
        @test s.indicator.velocity >= first(q)
        @test s.indicator.phi_t >= first(q)
        @test all(isfinite,(s.indicator.phi,s.indicator.velocity,s.indicator.phi_t))
    end
    for B in (0f0,floatmax(Float32))
        strip = (width=1f-15,potential=B)
        f = kinematics(L,zero(q),q;order=1,cutoff=0,strip)
        s = kinematic_point(f,(0f0,),0f0)
        @test all(iszero(B) ? iszero : isinf,(s.indicator.phi,s.indicator.velocity))
    end
end

@testset "Reject nonfinite precomputed spectra" begin
    p = KinematicsProblem(8,17.3;order=1)
    e = zeros(8)
    z = zeros(ComplexF64,5)
    t = zeros(ComplexF64,6)
    hos = HOSProblem(PeriodicDomain(8,17.3);order=2)
    for invalid in (NaN,Inf)
        bad = copy(z)
        bad[2] = invalid
        badtrace = copy(t)
        badtrace[end] = invalid
        @test_throws ArgumentError kinematics(hos,WaveState(bad,z))
        @test_throws ArgumentError kinematics(hos,WaveState(z,bad);unsteady=true)
        @test_throws ArgumentError KinematicField(p,e,e,(10,),bad,[t])
        @test_throws ArgumentError KinematicField(p,e,e,(10,),z,[badtrace])
        for rates in ((eta=bad,psi=z),(eta=z,psi=bad))
            @test_throws ArgumentError KinematicField(p,e,e,(10,),z,[t];rates)
        end
    end
end

# Differentiate the reconstructed potential and velocity at fixed physical
# coordinates. A forward stencil selects the right derivative at a tied crest.
function shifted_crest(T, scheme, tied)
    n, L = 8, 2T(pi)
    order, gravity = 2, T(3)/2
    truncation = scheme isa West ? :west : :dommermuth_yue
    p = HOSProblem(PeriodicDomain(n,L;T);order,gravity,truncation=scheme)
    s = WaveState(p)
    s.eta[1] = 2
    s.eta[tied ? 3 : 2] = one(T)/16
    s.psi[2] = -one(T)/8
    saved = (copy(s.eta),copy(s.psi))
    du = rhs!(WaveState(p),p,s)
    eta = physical!(zeros(T,n),p,s.eta)
    psi = physical!(zeros(T,n),p,s.psi)
    de = physical!(zeros(T,n),p,du.eta)
    dp = physical!(zeros(T,n),p,du.psi)
    @test de[1] < 0
    if tied
        @test eta[1] == eta[5] == maximum(eta)
        @test de[5] > 0
    end
    x,z = (T(3)/8,),T(7)/4
    direct = kinematics(L,eta,psi;order,gravity,truncation,unsteady=true)
    supplied = kinematics(L,eta,psi;order,gravity,truncation,unsteady=true,eta_t=de,psi_t=dp)
    hos = kinematics(p,s;unsteady=true)
    @test hos.reference == direct.reference == maximum(eta)
    @test (s.eta,s.psi) == saved
    function sample(f)
        v = kinematic_point(f,x,z)
        T[v.phi,v.u,v.w]
    end
    function derivative(f)
        q = kinematic_point(f,x,z)
        T[q.phi_t,kinematic_acceleration(f,x,z).eulerian...]
    end
    for field in (direct,supplied)
        @test maximum(abs,sample(field)-sample(hos)) < 500eps(T)
        @test maximum(abs,derivative(field)-derivative(hos)) < 500eps(T)
    end
    function moved(t)
        u = WaveState(s.eta+t*du.eta,s.psi+t*du.psi)
        sample(kinematics(p,u))
    end
    dt = eps(T)^(one(T)/5)
    forward = (-25moved(zero(T))+48moved(dt)-36moved(2dt)+16moved(3dt)-3moved(4dt))/(12dt)
    @test maximum(abs,forward-derivative(hos)) < 80eps(T)/dt
    # A translation changes the Bernoulli gauge by the gravity contribution.
    base = kinematics(L,eta .- 2,psi;order,gravity,truncation,unsteady=true)
    unshifted = kinematic_point(base,x,z-2)
    shifted = kinematic_point(direct,x,z)
    @test abs(shifted.phi_t + 2gravity - unshifted.phi_t) < 500eps(T)
    @test abs(shifted.dynamic_pressure - 2gravity - unshifted.dynamic_pressure) < 500eps(T)
end

@testset "Moving and tied crests with a shifted deep-water origin" begin
    for T in (Float32,Float64,Double64,BigFloat), scheme in (West(),DommermuthYue())
        for tied in (false,true)
            shifted_crest(T,scheme,tied)
        end
        # The flat Nyquist cosine is exactly one on its own reference plane.
        n,order,c = T === Float32 ? (64,8,2) : T === Float64 ? (64,12,10) : (8,4,2)
        L = T(17.3)
        p = HOSProblem(PeriodicDomain(n,L;T);order,truncation=scheme)
        eta = fill(T(c),n)
        psi = repeat(T[1,-1],n÷2)
        state = WaveState(p,eta,psi)
        truncation = scheme isa West ? :west : :dommermuth_yue
        for unsteady in (false,true)
            direct = kinematics(L,eta,psi;order,truncation,unsteady)
            hos = kinematics(p,state;unsteady)
            for field in (direct,hos)
                q = kinematic_point(field,(zero(T),),T(c))
                @test q.phi ≈ one(T)
                @test q.w ≈ n*T(pi)/L
                @test unsteady ? isfinite(q.phi_t) : isnothing(q.phi_t)
            end
        end
    end
end

function allocations(f,levels,geometry)
    out = kinematic_grid(f,levels;geometry)
    kinematic_grid!(out,f,levels;geometry)
    @allocated kinematic_grid!(out,f,levels;geometry)
end

@testset "Repeated grid samples reuse storage on lines and rectangles" begin
    for T in (Float32,Float64), dims in ((19,), (9,7))
        periods = map(_ -> 2T(pi), dims)
        x = reshape([2T(pi)*j/first(dims) for j in 0:prod(dims)-1],dims)
        f = kinematics(periods,T(0.02)*cos.(x),sin.(x); order=2,depth=2,unsteady=true)
        # The surface wrapper allocates its output. Check that the in-place
        # surface path uses the same samples, then measure only grid reuse.
        surface = kinematic_grid(f, (one(T),); geometry=:surface)
        @test selectdim(surface, length(dims)+1, 1) == kinematic_surface(f)
        for geometry in (:planes,:surface,:terrain)
            lo, hi = geometry === :planes ? (-T(2),zero(T)) : (zero(T),one(T))
            small = allocations(f,range(lo,hi;length=16),geometry)
            large = allocations(f,range(lo,hi;length=64),geometry)
            @test small == large == 0
        end
    end
end

end
