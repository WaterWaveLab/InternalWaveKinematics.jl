// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Symbols and units <symbols>

The fast reconstruction uses consistent physical units. The tables give SI units for dimensional quantities. The trial potential is $tilde(phi)$. The plane $z_r$ is the reference for an expansion, while $z_*$ is the recovery height of the stored modes. These planes can differ in a Taylor query.

#notation(key:"waves")

== Converting a physical period <sec-period-scales>

For one horizontal period $L$, put $k_0=2pi/L$. Using $L/(2pi)$ as the length unit gives a period of $2pi$. The two conventions below differ in their choice of potential unit. The call `certify_field` rescales the geometry internally and leaves the potential unchanged. The trace in `conformal_surface` is speed times scaled displacement, so it already includes the factor $k_0$ relative to the physical potential.

#block(breakable:false)[
  Multiply physical inputs by the factors above the middle rule. Multiply results and their error bounds by the factors below it to recover SI values.
  #set text(size:9.5pt)
  #table(columns:(1fr,auto,auto),align:(left,center,center),inset:(x:5pt,y:3.5pt),stroke:none,
    table.hline(stroke:0.7pt+navy),
    table.header([Quantity],[`certify_field`],[`conformal_surface`]),
    table.hline(stroke:0.35pt+navy),
    [All input lengths, including depths],[$k_0$],[$k_0$],
    [Potential trace and trial],[$1$],[$k_0$],
    [Eulerian rate trace and trial],[$1/k_0^2$],[$1$],
    table.hline(stroke:0.5pt+navy),
    [Velocity],[$k_0$],[$1$],
    [Potential Hessian],[$k_0^2$],[$k_0$],
    [Eulerian potential rate and pressure],[$k_0^2$],[$1$],
    [Eulerian and material accelerations],[$k_0^3$],[$k_0$],
    table.hline(stroke:0.7pt+navy))
]

Each physical derivative brings one factor $k_0$. The rate must scale like squared speed in Bernoulli's equation, and its gradient like acceleration. The rate rows apply when supplying a second trial to `certify_kinematics_1d`. Keep density physical. In strip coordinates the depth $b$ and thickness $D_c$ correspond to $b/k_0$ and $D_c/k_0$ metres. The vertical gap below a curved surface is a separate question answered by @thm-strip and @lem-clearance.

With `r = certify_field(field)` query `bounds_at_depth` at $k_0 s$ for physical depth $s$. Use `scale = r.velocity_scale` in `decision` for this speed bound. The value `r.graph_physical` already includes the conversion. With two horizontal dimensions the periods stay physical. The velocity unit $sqrt(g/k_0)$ in @exp-missing belongs to the additional normalisation of gravity in that example.

== Certification parameters and bounds

The ball arithmetic of @Johansson2017 encloses both data and rounding errors. Set the precision with `setprecision(Arb, bits)` before constructing inputs. For a nonzero ball `upper_bound` rounds the upper endpoint outwards and takes one more binary64 step.

#notation(key:"bounds")
