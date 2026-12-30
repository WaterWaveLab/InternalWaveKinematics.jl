# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Run from the package root with make measure. Use metres and seconds.
# The Stokes and evolution tests set gravity to one (West et al., 1987;
# Dommermuth and Yue, 1987; Clamond and Dutykh, 2018; Johansson, 2017).
# The directional example uses 9.81 m/s². Each frame number runs from 1 to 36.
using InternalWaveKinematics
using Arblib: Arb, Acb, ArbPoly, AcbPoly
using Printf: @sprintf
import HighOrderSpectral as HOS
import SteadyWaterWaves as SW

const destination = @__DIR__
const frames = 36

# Restrict serialization to finite numbers, labels, rows and named records.
# Keep insertion order so that the published files can be reproduced.
function json(io, x)
    if x isa Real
        @assert isfinite(x)
        print(io, x)
    elseif x isa AbstractString
        @assert all(c -> isprint(c) && c != '"' && c != '\\', x)
        print(io, '"', x, '"')
    elseif x isa NamedTuple
        print(io, '{')
        for (i, (k, v)) in enumerate(pairs(x))
            i == 1 || print(io, ", ")
            json(io, string(k))
            print(io, ": ")
            json(io, v)
        end
        print(io, '}')
    else
        print(io, '[')
        for (i, v) in enumerate(x)
            i == 1 || print(io, ", ")
            json(io, v)
        end
        print(io, ']')
    end
end

function numbers(entries)
    @assert allunique(first.(entries))
    open(joinpath(destination, "numbers.json"), "w") do io
        println(io, "{")
        for (i, (key, record)) in enumerate(entries)
            print(io, "  ")
            json(io, key)
            print(io, ": ")
            json(io, record)
            println(io, i == length(entries) ? "" : ",")
        end
        println(io, "}")
    end
end

scalar(value, digits) = (; value, digits)
scalar_text(value::AbstractString) = (; value, digits=0)
function table(header, digits, rows)
    @assert all(r -> length(r) == length(header) == length(digits), rows)
    (; header, digits, rows)
end

function csv(f, name, header)
    open(joinpath(destination, "data", name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        f(io)
    end
end

# Use full precision for the certified endpoints and fewer digits for
# plotting coordinates. No rounded plot coordinate enters a certificate.
plotnum(x) = round(x; sigdigits=10)
function row(io, values...)
    all(isfinite, values) || error("nonfinite measurement")
    join(io, values, ',')
    println(io)
end
displayed(x) = string(round(x; sigdigits=4))
ceiling_text(x) = string(round(x, RoundUp; sigdigits=4))
function sci_text(x; round_up=false)
    y = round_up ? round(x, RoundUp; sigdigits=4) : round(x; sigdigits=4)
    s = @sprintf("%.3e", y)
    replace(s, r"e([+-])0+(\d)" => s"e\1\2", "e+" => "e")
end

# The conformal solution of Clamond and Dutykh (2018) gives a separate
# velocity reference. Evaluate every method at precisely the same point.
function crest_data(entries)
    wave = SW.ssgw(Inf, 0.30; nodes=512)
    x = (0:64) .* (2pi / 65)
    data = SW.sample_uniform(wave, x)
    top = maximum(data.eta)
    probe = top - 0.1
    levels = [range(-1, 0; length=19); range(0, probe; length=13)[2:end];
              range(probe, top; length=6)[2:end]]
    @assert length(levels) == frames && probe in levels
    rows = Any[]
    csv("crest_plane_orders", "order,z,u_exact,w_exact,u_crest,w_crest,u_zero,w_zero,err_crest,err_zero") do orders
        csv("crest_plane_profiles", "frame,order,x,eta,z,depth,u_exact,w_exact,u_crest,w_crest,u_zero,w_zero,err_crest,err_zero") do profiles
            for m in (3, 5, 7)
                build(r) = kinematics((2pi,), data.eta, data.psi; depth=Inf,
                                      order=m, reference=r, unsteady=true)
                crest, still = build(:crest), build(0)
                for (frame, z) in enumerate(levels), j in -32:32
                    i = mod(j, 65) + 1
                    eta = data.eta[i]
                    z > eta && continue
                    xj = j * (2pi / 65)
                    u, w = SW.bulk_fields(wave, xj, z).velocity
                    a = kinematic_point(crest, (xj,), z)
                    b = kinematic_point(still, (xj,), z)
                    ea = hypot(a.u - u, a.w - w)
                    eb = hypot(b.u - u, b.w - w)
                    vals = (u, w, a.u, a.w, b.u, b.w, ea, eb)
                    row(profiles, frame, m, plotnum.((xj, eta, z, top-z, vals...))...)
                    if j == 0 && z == probe
                        row(orders, m, z, vals...)
                        push!(rows, (m, displayed(ea), displayed(eb)))
                        if m == 7
                            @assert ea < 1e-5 && eb > 1e6
                            push!(entries, "crest_err_ref_crest" => scalar_text(sci_text(ea)),
                                  "crest_err_ref_zero" => scalar_text(sci_text(eb)))
                        end
                    end
                end
            end
        end
    end
    @assert length(rows) == 3
    push!(entries, "crest-plane-orders" => table(
        ["Order", "Crest error", "Still-water error"], [0, 0, 0], rows))
    d = disc_criterion(pi/4, 0.12, 0.225, 3.0)
    @assert d.inside && 2.98 < d.critical_d < 3
    push!(entries, "pole_d_crit" => scalar(d.critical_d, 6))
end

# Bateman, Swan and Taylor (2003), Eqs. (19) and (23). The printed
# quadratic uses the target twice. With a = 0 the bias is −(bk tanh kd)².
function transfer_data()
    k = 2
    v = [1., -1., 1., -1.]  # cos(2x) on four nodes
    exact(a, b) = cosh(k * (1+b)) / cosh(k * (1+a))
    radius1, radius2 = transfer_radius.(k, (0.6, 1.5), 1.0)
    @assert radius1 > 1 > radius2
    csv("h2_transfer_comparison", "b,exact,corrected,printed,order,a06_exact,a06_partial,a15_exact,a15_partial,a06_radius,a15_radius") do io
        for b in -0.2:0.01:0.2
            transfer(a, m) = h2_transfer(a, b, v, 2pi; depth=1, order=m)
            corrected = transfer(0, 2).potential[1]
            printed = corrected - (b*k*tanh(k))^2
            @assert corrected ≈ 1 + b*k*tanh(k) + (b*k)^2 / 2
            sums(a) = cumsum(first.(transfer(a, 32).terms))
            p, q = sums(0.6), sums(1.5)
            @assert abs(p[end] - exact(0.6,b)) < 1e-8
            if b == 0.1
                @assert maximum(abs, q[end-3:end] .- exact(1.5,b)) > 1
            end
            for m in 0:32
                row(io, b, exact(0,b), corrected, printed, m, exact(0.6,b),
                    p[m+1], exact(1.5,b), q[m+1], radius1, radius2)
            end
        end
    end
end

# Both experiments keep A = D₁ = S = 1. The second uses the data of the
# shallow example in Tutorial 2. Lower endpoints preserve strict bed clearance.
function collar_data()
    heights = exp.(range(log(1.5), log(0.004); length=frames))
    heights[1], heights[end] = 1.5, 0.004
    heights[argmin(abs.(heights .- 0.06))] = 0.06
    heights[argmin(abs.(heights .- 0.125))] = 0.125
    @assert issorted(heights; rev=true)
    csv("shallow_collar_sweep", "frame,H,Q,Bz,velocity,width,open_width,open_Bz,D2_Bz,D2_velocity,D2_width,D2_open_width,D2_open_Bz") do io
        for (frame, h) in enumerate(heights), q in (0, 1, 10)
            function collar(d)
                b = collar_bound(d, 1, 1, 1, q, h)
                free = collar_bound(d, 1, 1, 1, q, Inf)
                @assert 0 < b.width < h
                (upper_bound(b.vertical), upper_bound(b.velocity), lower_bound(b.width),
                 lower_bound(free.width), upper_bound(free.vertical))
            end
            row(io, frame, h, q, collar(1//1000)..., collar(2)...)
        end
    end
end

# For the missing cosine, the speed and the Hessian norm both equal exp(-s).
function flat_data(entries)
    surf = eulerian(Harmonics([0]), Harmonics([0, 1]), Inf)
    cert = certify_1d(prepare(surf, 256), Harmonics([0]); σ=1)
    d1 = bounds_at_depth(cert, 1).best
    h1 = hessian_bound_1d(cert, 1).interior
    @assert 1 <= cert.R < 1 + Arb(2)^(-140)
    @assert 3 <= cert.graph < 3 + Arb(2)^(-140)
    rows = Any[]
    for s in (0., 0.25, 0.5, 1., 2.)
        u = bounds_at_depth(cert, s)
        h = hessian_bound_1d(cert, s).interior
        @assert exp(-s) <= u.best && exp(-s) <= h
        # The exact flat collar gives sqrt(1 + (2sqrt(2))^2) = 3.
        # For the other entries print short upper endpoints.
        text(b) = isinf(b) ? "∞" : string(round(upper_bound(b), RoundUp; digits=6))
        best = u.interior >= cert.graph ? "3" : text(u.interior)
        push!(rows, (s, exp(-s), text(u.interior), best, exp(-s), text(h)))
    end
    push!(entries,
        "missing_mode_R" => scalar(round(upper_bound(cert.R), RoundUp; digits=6), 6),
        "missing_mode_collar" => scalar(round(upper_bound(cert.graph), RoundUp; digits=6), 6),
        "missing_mode_depth1" => scalar(round(upper_bound(d1), RoundUp; digits=6), 6),
        "missing_mode_hessian1" => scalar(round(upper_bound(h1), RoundUp; digits=7), 7),
        "missing-mode-summary" => table(
            ["Depth", "Speed", "Ball", "Best", "Hessian", "Hessian bound"],
            [2, 5, 0, 0, 5, 0], rows))

    # Integrate the differentiated Poisson kernels of Axler, Bourdon and
    # Ramey (2001), p. 12, against the boundary sign of each kernel. Use
    # exact antiderivatives on arcs or zones where the sign is constant.
    arcs = [j*Arb(π)/4 for j in 0:8]
    disc = sum(abs(sin(2arcs[i+1]) - sin(2arcs[i])) for i in 1:8) / Arb(π)
    primitive3(t) = 5(t^3-t)
    a = inv(sqrt(Arb(3)))
    sphere = abs(primitive3(a)-primitive3(0)) + abs(primitive3(1)-primitive3(a))
    g = geometry(Dict(), (1,1), Inf, (8,8))
    c = certify_2d(g, Dict((1,1)=>1//2, (-1,-1)=>1//2), Dict();
                   band=(1,1), degree=2)
    h2 = hessian_bound_2d(c, 1).interior
    sharp = Any[]
    for (dim, label, integral, bound, formula) in
        ((2, "8/π", disc, h1, 8/Arb(π)),
         (3, "20/(3√3)", sphere, h2, 20/(3sqrt(Arb(3)))))
        @assert abs(integral-formula) < Arb(2)^(-140)
        @assert abs(bound-formula) < Arb(2)^(-140)
        val = @sprintf("%.9f", round(upper_bound(bound), RoundUp; digits=9))
        push!(sharp, (dim, label, val, "< 2⁻¹⁴⁰"))
    end
    push!(entries, "hessian_const_1d" => scalar(round(upper_bound(h1), RoundUp; digits=8), 8),
          "hessian_const_2d" => scalar(round(upper_bound(h2), RoundUp; digits=8), 8),
          "hessian-sharpness" => table(
              ["Space dimension", "Exact constant", "Upper value", "192-bit agreement"],
              [0, 0, 0, 0], sharp))
end

# Tutorial 3 uses an unclustered conformal coordinate. Fix the number of
# positive cosines in each map so that both certificates apply to identical
# finite data. The bounds exclude the error of the preceding wave solve.
function stokes_map(steepness, modes)
    w = SW.ssgw(Inf, steepness; nodes=512, clustering=1.0)
    coeff = SW.coefficients(w).ordinate_cos_u
    m, Y, c = coeff[1], coeff[2:modes+1], w.speed
    @assert all(>(0), Y) && abs(m + sum(Y) - w.crest) < 1e-10
    grid = prepare(conformal_surface(Y, Inf, Inf, m, c), 4096)
    (; steepness, m, Y, c, grid)
end

# Invert the conformal map at independent points of the uniform physical
# mesh. Symmetry supplies the other half and forces zero at both ends.
function fit_wave(mapdata, K, n)
    (; m, Y, c) = mapdata
    x = [2pi*j/n for j in 1:n÷2-1]
    q = copy(x)
    for i in eachindex(x)
        for _ in 1:12
            t = q[i]
            dx = sum(y*sin(j*t) for (j,y) in pairs(Y))
            dp = sum(j*y*cos(j*t) for (j,y) in pairs(Y))
            q[i] -= (t + dx - x[i]) / (1 + dp)
        end
        @assert abs(q[i] + sum(y*sin(j*q[i]) for (j,y) in pairs(Y)) - x[i]) < 1e-13
    end
    z = [m + sum(y*cos(j*t) for (j,y) in pairs(Y)) for t in q]
    modal_fit(x, z, c .* (x .- q), K; symmetric=true)
end

function stokes_fit(w, K, n)
    f = fit_wave(w, K, n)
    c = certify_1d(w.grid, Harmonics(f.c, f.s); σ=1//20)
    line = contour_bound(w.Y, Inf, Inf, w.m, w.c, f.s, 1//2;
                         depth=7//8, n=2048, K=192)
    ball = bounds_at_depth(c, 7//8).interior
    @assert line.clearance < 7//8
    (; f, n, K, nodal=f.residual_max, R=upper_bound(c.R), graph=upper_bound(c.graph),
       ball=upper_bound(ball), contour=upper_bound(line.bound))
end

function stokes_row(w, fit)
    (w.steepness, fit.K, fit.n, displayed(fit.nodal),
     ceiling_text(fit.R), ceiling_text(fit.graph),
     ceiling_text(fit.ball), ceiling_text(fit.contour))
end

function stokes_data(entries)
    rows = Any[]
    for (s, modes) in ((0.10, 20), (0.25, 55), (0.35, 142))
        w = stokes_map(s, modes)
        push!(rows, stokes_row(w, stokes_fit(w, 24, 192)))
    end
    wave = stokes_map(0.40, 320)
    grid = wave.grid
    # Concentrate frames near two nodes per mode, where the residual
    # varies fastest. Changes with resolution need not be monotone.
    counts = [collect(100:2:124); round.(Int, range(68, 192; length=23)) .* 2]
    @assert length(counts) == frames && allunique(counts)
    fits = map(n -> stokes_fit(wave, 48, n), counts)
    sparse, dense = first(fits), last(fits)
    @assert sparse.R > 100sparse.nodal && dense.R < sparse.R / 1e6
    @assert dense.contour < dense.ball / 10
    push!(rows, stokes_row(wave, sparse), stokes_row(wave, dense))
    push!(entries, "stokes_adverse_nodal" => scalar_text(sci_text(sparse.nodal)),
          "stokes_adverse_R" => scalar_text(sci_text(sparse.R; round_up=true)),
          "stokes_refined_R" => scalar_text(sci_text(dense.R; round_up=true)),
          "contour_ratio_drop" => scalar(dense.ball / dense.contour, 2),
          "stokes-certification" => table(
            ["Steepness", "Trial sines", "Fit nodes", "Nodal", "R", "Collar", "Ball", "Contour"],
            [2, 0, 0, 0, 0, 0, 0, 0], rows))
    csv("stokes_adverse_anim", "frame,oversampling,x,eta,residual,nodal_max,cert_R,cert_graph,interior_bound,contour_bound,n_fit,modes") do io
        for (frame, fit) in enumerate(fits)
            # Evaluate the sine series in ball arithmetic before converting
            # the signed residual to a plotting ordinate.
            poly = AcbPoly(ArbPoly([0.; fit.f.s]))
            for j in 1:8:grid.n
                x, y = grid.x[j], grid.y[j]
                r = grid.psi[j] - imag(poly(exp(Acb(y,x))))
                @assert abs(r) <= fit.R
                row(io, frame, fit.n / fit.K, plotnum(Float64(x)), plotnum(Float64(y)),
                    plotnum(Float64(r)), fit.nodal, fit.R, fit.graph, fit.ball,
                    fit.contour, fit.n, fit.K)
            end
        end
    end
end

# A Stokes carrier of wavenumber one (Clamond and Dutykh, 2018) with a cosine
# modulation on a double period, evolved with HighOrderSpectral (West et al.,
# 1987; Dommermuth and Yue, 1987). The two sidebands make a group, so the last
# snapshot need not repeat the first. Time spans one period of the initial carrier.
function wave_group()
    p = HOS.HOSProblem(HOS.PeriodicDomain(65, 4pi); order=7, gravity=1,
                       depth=Inf, density=1025)
    carrier = HOS.stokes_wave(p; mode=2, steepness=0.24)
    base = kinematics(p, carrier.state)
    x = (0:64) .* (4pi/65)
    envelope = 0.8 .- 0.2cos.(x ./ 2)
    state = HOS.WaveState(p, envelope .* base.eta, envelope .* base.psi)
    period = 2pi / carrier.speed
    times = collect(range(0., period; length=frames))
    run = HOS.evolve!(state, p, period; rtol=1e-8, saveat=times)
    @assert run.sample_times == times && length(run.samples) == frames
    (; p, x, times, states=run.samples)
end

# Use the exact normalized horizontal node of the supplied trigonometric
# polynomial. The vertical distance for the interior estimate is rounded
# down. At zero depth only the collar applies.
function crest_height(r, i, n)
    q = 2Arb(π)*(i-1)/n
    a = r.grid.surface.elevation
    a.c[1] + sum(a.c[j+1]*cos(j*q) + a.s[j]*sin(j*q) for j in eachindex(a.s))
end

function propagation_data()
    (; p, x, times, states) = wave_group()
    bottom = -1.5
    levels = range(0., 1.; length=15)
    csv("hos_evolution_anim", "frame,t,x,eta,z,u,w,pressure_Pa,crest_x,crest_z,crest_velocity_bound,graph_bound") do io
        for (frame, state) in enumerate(states)
            f = kinematics(p, state; reference=:crest, cutoff=32, unsteady=true)
            r = certify_hos(p, state; reference=:crest, cutoff=32, n=512, σ=0.08)
            v = kinematic_grid(f, levels; geometry=:terrain, bottom)
            imax = argmax(f.eta)
            crest = crest_height(r, imax, length(x))
            @assert abs(Float64(crest*r.length_scale) - f.reference) < 1e-12
            for (j, fraction) in enumerate(levels)
                height(i) = isone(fraction) ? f.eta[i] : bottom + fraction*(f.eta[i]-bottom)
                zc = height(imax)
                if isone(fraction)
                    # Associate the top-level bound directly with the exact spectral surface s = 0;
                    # the floating-point height zc is used only for plotting coordinates.
                    limit = bounds_at_depth(r.cert, 0).best * r.velocity_scale
                else
                    s = lower_bound(crest - r.depth_scale*zc)
                    @assert s > 0
                    limit = bounds_at_depth(r.cert, s).best * r.velocity_scale
                end
                @assert limit >= 0 && all(a -> a.wet, view(v, :, j))
                for i in eachindex(x)
                    a = v[i,j]
                    row(io, frame, plotnum.((times[frame], x[i], f.eta[i], height(i),
                        a.u, a.w, f.density*a.dynamic_pressure, x[imax], zc))...,
                        upper_bound(limit), upper_bound(r.graph_physical))
                end
            end
        end
    end
end

# The three phases in Tutorial 5 agree at (π, π/2). Interpolate enclosing
# endpoints with nonnegative weights summing to one. Each interpolated
# rectangle still contains every crest. Cell counts refer to integer levels.
function directional_boxes(entries)
    a = Dict((1,0) => -3im//50, (0,1) => -im//25, (1,1) => -1//50)
    modes = merge(a, Dict(.-k => conj(v) for (k,v) in a))
    g = geometry(modes, (2,1), Inf, (18,18))
    boxes = [crest_enclosure(g; levels=j) for j in 0:7]
    last_box = last(boxes)
    @assert last_box.high - last_box.low < (boxes[1].high - boxes[1].low) / 1000
    push!(entries, "dir2d_crest_lo" => scalar(round(lower_bound(last_box.low), RoundDown; digits=9), 9),
          "dir2d_crest_hi" => scalar(round(upper_bound(last_box.high), RoundUp; digits=9), 9))
    csv("directional_2d_boxes", "frame,level,next_level,weight,cells,xlo,xhi,ylo,yhi,low,high") do io
        for frame in 1:frames
            level, j = divrem(frame-1, 5)
            next = min(7, level+1)
            t = j//5
            weight = 3t^2 - 2t^3
            blend(name) = (1-weight)*getproperty(boxes[level+1], name) +
                          weight*getproperty(boxes[next+1], name)
            xlo, ylo, lo = lower_bound.(blend.((:xlo, :ylo, :low)))
            xhi, yhi, hi = upper_bound.(blend.((:xhi, :yhi, :high)))
            @assert xlo <= π <= xhi && ylo <= π/2 <= yhi && lo <= 6//25 <= hi
            row(io, frame, level, next, Float64(weight), boxes[level+1].cells,
                xlo, xhi, ylo, yhi, lo, hi)
        end
    end
end

# Each frame cuts a different y through the same fixed wave reconstructed at
# fourth order (West et al., 1987). Taking one elevation per (x,y) over all
# frames gives the full rectangular surface.
function directional_data()
    nx, ny = 48, frames
    x = (0:nx-1) .* (4pi/nx)
    y = (0:ny-1) .* (2pi/ny)
    eta = [0.12sin(a/2) + 0.08sin(b) - 0.04cos(a/2+b) for a in x, b in y]
    psi = [exp(sqrt(5)/2*eta[i,j])*cos(x[i]/2+y[j]) for i in 1:nx, j in 1:ny]
    f = kinematics((4pi, 2pi), eta, psi; order=4, gravity=9.81, density=1025)
    bottom = -1.5
    levels = range(0., 1.; length=17)
    csv("directional_2d_anim", "frame,x,y,eta,z,speed,u,v,w") do io
        for j in eachindex(y)
            section = kinematic_section(f, levels; axis=1, index=j,
                                        geometry=:terrain, bottom)
            for i in eachindex(x), (l, fraction) in enumerate(levels)
                z = isone(fraction) ? eta[i,j] : bottom + fraction*(eta[i,j]-bottom)
                s = section[i,l]
                @assert s.wet
                row(io, j, plotnum.((x[i], y[j], eta[i,j], z, hypot(s.u,s.v,s.w),
                                    s.u, s.v, s.w))...)
            end
        end
    end
end

function measure()
    mkpath(joinpath(destination, "data"))
    entries = Any[]
    setprecision(Arb, 192) do
        crest_data(entries)
        transfer_data()
        flat_data(entries)
        collar_data()
        stokes_data(entries)
        propagation_data()
        directional_boxes(entries)
        directional_data()
    end
    @assert length(entries) == 19
    numbers(entries)
    println("Measured 15 scalars, four tables and eight datasets.")
end

measure()
