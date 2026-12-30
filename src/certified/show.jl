# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@inline function _fmt_arb(x::Arb)
    if isfinite(x)
        return sprint(show, x; context=:compact => true)
    elseif isinf(x) && x > 0
        return "Inf"
    elseif isinf(x) && x < 0
        return "-Inf"
    else
        return string(x)
    end
end
@inline _fmt_arb(x) = sprint(show, x; context=:compact => true)

function Base.show(io::IO, h::Harmonics)
    nmodes = length(h.s)
    print(io, "Harmonics(modes=", nmodes, ", mean=", _fmt_arb(h.c[1]),
          ", l1_norm⩽", _fmt_arb(norm_bound(h)), ")")
end

function Base.show(io::IO, ::MIME"text/plain", h::Harmonics)
    nmodes = length(h.s)
    println(io, "Harmonics (2π-periodic real trigonometric series, ", nmodes, " positive mode(s))")
    println(io, "  mean term c[1] : ", _fmt_arb(h.c[1]))
    println(io, "  l1 norm bound  : ⩽ ", _fmt_arb(norm_bound(h)))
    print(io,   "  Arb precision  : ", precision(h.c[1]), " bits")
end

function Base.show(io::IO, s::Surface)
    kind = isnothing(s.strip) ? "eulerian" : "conformal(D=$(_fmt_arb(s.strip)))"
    print(io, "Surface(", kind, ", depth=", _fmt_arb(s.depth),
          ", eta_modes=", length(s.elevation.s), ", psi_modes=", length(s.trace.s), ")")
end

function Base.show(io::IO, ::MIME"text/plain", s::Surface)
    kind = isnothing(s.strip) ? "Eulerian graph (no conformal strip)" :
                                "Conformal surface (strip depth D=$(_fmt_arb(s.strip)))"
    println(io, "Surface (", kind, ")")
    println(io, "  water depth    : h=", _fmt_arb(s.depth))
    println(io, "  mode counts    : shift=", length(s.shift.s),
            ", elevation=", length(s.elevation.s), ", trace=", length(s.trace.s))
    print(io,   "  Arb precision  : ", precision(s.depth), " bits")
end

function Base.show(io::IO, g::Geometry)
    print(io, "Geometry(scale=(", _fmt_arb(g.scale[1]), ", ", _fmt_arb(g.scale[2]),
          "), depth=", _fmt_arb(g.depth), ", Q=", g.Q,
          ", |eta|⩽", _fmt_arb(g.zabs), ", minwet⩾", _fmt_arb(g.minwet), ")")
end

function Base.show(io::IO, ::MIME"text/plain", g::Geometry)
    println(io, "Geometry (2D doubly periodic water surface, ", length(g.eta), " elevation modes)")
    println(io, "  box periods    : 2π * (", _fmt_arb(g.scale[1]), ", ", _fmt_arb(g.scale[2]), ")")
    println(io, "  water depth    : h=", _fmt_arb(g.depth),
            ", certified min wet thickness ⩾ ", _fmt_arb(g.minwet))
    println(io, "  surface norms  : |eta| ⩽ ", _fmt_arb(g.zabs),
            ", slope ⩽ ", _fmt_arb(g.norms[2]), ", Laplacian ⩽ ", _fmt_arb(g.norms[3]))
    print(io,   "  product grid Q : ", g.Q, " (Arb precision: ", precision(g.depth), " bits)")
end
