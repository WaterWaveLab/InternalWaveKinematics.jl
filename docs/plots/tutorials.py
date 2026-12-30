# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Play the same measured sections as a GIF and four vector snapshots."""
from functools import lru_cache

from draw import (axes_style, check_edges, docs, hs, np, output, plt,
                  profile_plot, read, seventh_order)
from anim_helper import fig_to_rgb, save_gif
from style import check_layout
from matplotlib.patches import Rectangle
from PIL import Image


@lru_cache(None)
def frames(name, height, width):
    data = read(name).reshape(36, height, width)
    assert np.all(data.frame == np.arange(1, 37)[:, None, None])
    return data


def arrows(ax, x, z, u, w, scale):
    # Screen angles preserve the velocity direction even on stretched axes.
    # The same physical speed has the same arrow length throughout a movie.
    return ax.quiver(x, z, u, w, angles="uv", units="inches", scale_units="inches",
                     scale=scale, width=.012, headwidth=3.4, headlength=4.3,
                     headaxislength=3.7, color=hs.INK, pivot="middle", zorder=3)


def velocity_key(ax, vectors):
    if not ax.get_subplotspec().is_first_row():
        return
    moving = ax.get_subplotspec().get_gridspec().nrows == 1
    ax.quiverkey(vectors, .795, .798 if moving else .966, .3, "0.3 m/s",
                 coordinates="figure", labelpos="E", labelsep=.045,
                 fontproperties={"size": 9.2})


def crest(axes, i):
    sea, plot = axes
    field, p = seventh_order()
    surface = field[(field.frame == 1) & (abs(field.x) < 1.75)]
    sea.fill_between(surface.x, -1.09, surface.eta, color=hs.TEAL, alpha=.09)
    sea.plot(surface.x, surface.eta, color=hs.NAVY)
    # Each height in the CSV contains only submerged samples.
    inside = (abs(field.x) < 1.6) & (field.z < field.eta - .145)
    levels = ((field.frame <= 19) & ((field.frame - 1) % 4 == 0)) | (field.frame == 26)
    rows = field[inside & levels]
    rows = rows[np.rint(rows.x * 65 / (2*np.pi)).astype(int) % 4 == 2]
    vectors = arrows(sea, rows.x, rows.z, rows.u_crest, rows.w_crest, 1.5)
    sea.plot([0, 0], [p.z.min(), p.z.max()], color=hs.SLATE, ls=":", lw=.8)
    sea.axhline(p.z[i], color=hs.SLATE, ls="--", lw=.7, alpha=.55, zorder=2)
    sea.plot(0, p.z[i], "o", color=hs.WINE, ms=5.6, mec=hs.PAPER, zorder=5)
    sea.set(xlim=(-1.8, 1.8), ylim=(-1.14, .51), xticks=[-1.5, 0, 1.5],
            yticks=[-1, -.5, 0, .35], ylabel=r"$z$ (m)")
    profile_plot(plot, p, current=i)
    plot.axhline(p.z[i], color=hs.SLATE, ls="--", lw=.7, alpha=.55, zorder=2)
    plot.set_ylabel(r"$z$ (m)")
    velocity_key(sea, vectors)
    height = f"{p.z[i]:.3f}".replace("-", "\u2212")
    return (f"Probe height {height} m", "Order seven",
            (r"$x$ (m)", r"$u(0,z)$ (m/s)"), ())


def tracked(ax, x, y, i, colour, label):
    # Show the current thickness or fitting grid with a filled marker.
    line = hs.series(colour)
    ax.plot(x, y, markevery=(colour, 6), label=label, **line, lw=1.15, ms=3)
    ax.plot(x[i], y[i], marker=line["marker"], color=line["color"],
            ms=6.3 - .35*colour, mfc=line["color"], mew=.9)


def collar(axes, i):
    a, b = axes
    data = frames("shallow_collar_sweep", 1, 3)[:, 0, :]
    h = data.H[:, 0]
    for j, q in enumerate((0, 1, 10)):
        assert np.all(data.Q[:, j] == q)
        label = f"$Q={q}$"
        tracked(a, h, data.D2_width[:, j], i, j, label)
        tracked(b, h, data.D2_Bz[:, j], i, j, label)
    label = r"$Q=1$, $D=0.001$"
    tracked(a, h, data.width[:, 1], i, 3, label)
    tracked(b, h, data.Bz[:, 1], i, 3, label)
    for ax in axes:
        ax.plot([h[i], h[i]], [.003, 1.32] if ax is a else [.04, 900],
                color=hs.SLATE, lw=.75, ls=":", zorder=1)
        ax.set(xscale="log", yscale="log", xlim=(2, .0029), xticks=[1, .1, .01])
        ax.set_xticklabels(["1", "0.1", "0.01"])
    a.set(ylim=(.0024, 1.7), ylabel=r"Width $\delta$ (scaled)", yticks=[.01, .1, 1])
    b.set(ylim=(.028, 1200), ylabel=r"Bound $B_z$ (scaled)", yticks=[.1, 1, 10, 100, 1000])
    return (f"Water thickness $H={h[i]:.4g}$", r"Scaled units",
            (r"Water thickness $H$ (scaled)",) * 2, ())


def stokes(axes, i):
    residual, bounds = axes
    data = frames("stokes_adverse_anim", 1, 512)[:, 0, :]
    p = data[i]
    # Show only the positive side of the crest. The residual vanishes
    # identically at the crest by symmetry and cannot appear on a log axis.
    near = (p.x > 0) & (p.x < 1)
    residual.plot(p.x[near], abs(p.residual[near]), color=hs.NAVY, marker=".",
                  ms=2.7, lw=.85, label="Cover samples")
    residual.plot([0, 1], [p.nodal_max[0]]*2, color=hs.WINE,
                  ls=hs.DASHES[1], label="Nodal maximum")
    residual.set(yscale="log", ylim=(4e-17, .05), xlim=(-.04, 1.04),
                 ylabel=r"Residual $|r|$ (scaled)", xticks=[0, .5, 1],
                 yticks=10.**np.arange(-15, -1, 4))
    counts = data.n_fit[:, 0]
    bounds.plot([counts[i]]*2, [2e-15, .02], color=hs.SLATE, lw=.75, ls=":", zorder=1)
    tracked(bounds, counts, data.interior_bound[:, 0], i, 2, "Ball")
    tracked(bounds, counts, data.contour_bound[:, 0], i, 3, "Contour")
    bounds.set(yscale="log", ylim=(1e-15, .05), xlim=(83, 405),
               ylabel=r"Error bound ($\sqrt{g/k}$)",
               yticks=10.**np.arange(-14, -1, 4),
               xticks=[100, 192, 288, 384])
    return (f"Fit on {int(counts[i])} points", r"Depth $s=7/8$",
            (r"Distance from crest $x$ (rad)", "Fitting points"), ())


def periodic(row):
    """Close one sampled period by repeating only the first column."""
    return np.concatenate((row, row[..., :1]), axis=-1)


def section(ax, x, z, value, levels, cmap):
    # The vertical coordinate is different in every column. Use actual
    # terrain-following points, including the last point on the graph.
    xp = periodic(x).copy()
    xp[:, -1] = 4*np.pi
    zp = periodic(z)
    assert np.all(np.diff(zp, axis=0) > 0)
    assert levels[0] <= value.min() <= value.max() <= levels[-1]
    field = ax.contourf(xp, zp, periodic(value), levels=levels, cmap=cmap)
    ax.plot(xp[-1], zp[-1], color=hs.NAVY, lw=1.15)
    ax.set(xlim=(-.32, 4*np.pi + .32), ylim=(-1.61, .43),
           ylabel=r"$z$ (m)", yticks=[-1.5, -.75, 0], xticks=[0, 2*np.pi, 4*np.pi])
    ax.set_xticklabels(["0", r"$2\pi$", r"$4\pi$"])
    return field


def group(axes, i):
    sea, error = axes
    f = frames("hos_evolution_anim", 15, 65)[i]
    field = section(sea, f.x, f.z, f.pressure_Pa, np.arange(-300, 301, 25),
                    hs.SIGNED_COLORMAP)
    subset = np.s_[2:14:3, 2::5]
    vectors = arrows(sea, f.x[subset], f.z[subset], f.u[subset], f.w[subset], 1.5)
    velocity_key(sea, vectors)
    column = f.crest_x[0, 0]
    j = np.argmin(abs(f.x[0] - column))
    assert np.array_equal(f.crest_z[:, 0], f.z[:, j])
    sea.plot(f.crest_x[:, 0], f.crest_z[:, 0], color=hs.OCHRE, lw=1.5, ls="--")
    sea.plot(column, f.crest_z[-1, 0], marker="o", color=hs.OCHRE,
             ms=4.8, mec=hs.PAPER, zorder=4)
    error.plot(1000 * f.crest_velocity_bound[:, 0], f.crest_z[:, 0],
               color=hs.NAVY, marker="o", ms=2.6, mfc=hs.PAPER)
    error.set(xscale="log", xlim=(.004, .75), xticks=[.01, .1, .5],
              ylim=sea.get_ylim(), yticks=sea.get_yticks(), ylabel=r"$z$ (m)")
    error.set_xticklabels(["0.01", "0.1", "0.5"])
    return (f"Time {f.t[0, 0]:.2f} s", f"Column at {column:.2f} m",
            (r"$x$ (m)", "Velocity error bound (mm/s)"),
            ((sea, field, "Dynamic pressure (Pa)", [-300, -150, 0, 150, 300]),))


@lru_cache(None)
def direction_map():
    frames_2d = frames("directional_2d_anim", 48, 17)
    surface = frames_2d[:, :, -1]
    assert np.array_equal(surface.z, surface.eta)
    assert np.all(surface.x == surface.x[0]) and np.all(surface.y == surface.y[:, :1])
    x = np.r_[surface.x[0], 4*np.pi]
    y = np.r_[surface.y[:, 0], 2*np.pi]
    eta = np.vstack((periodic(surface.eta), periodic(surface.eta[0])))
    return x, y, eta, frames_2d


def directional(axes, i):
    sea, zoom, cut = axes
    x, y, eta, sections = direction_map()
    box = read("directional_2d_boxes")[i]
    assert box.frame == i + 1 and box.low <= .24 <= box.high
    assert box.xlo <= np.pi <= box.xhi and box.ylo <= np.pi/2 <= box.yhi
    width, height = box.xhi - box.xlo, box.yhi - box.ylo
    top = sea.contourf(x, y, eta, levels=np.linspace(-.24, .24, 25),
                       cmap=hs.SIGNED_COLORMAP)
    sea.plot([0, 4*np.pi], [y[i]]*2, color=hs.PAPER, lw=2.15)
    sea.plot([0, 4*np.pi], [y[i]]*2, color=hs.INK, lw=1, ls=hs.DASHES[1])
    sea.set(xlim=(-.35, 4*np.pi+.35), ylim=(-.27, 2*np.pi+.27),
            xticks=[0, 2*np.pi, 4*np.pi], yticks=[0, np.pi, 2*np.pi], ylabel=r"$y$ (m)")
    sea.set_xticklabels(["0", r"$2\pi$", r"$4\pi$"])
    sea.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])
    # The centre stays fixed. The magnified window contracts more slowly
    # than the enclosure, so both its physical and apparent widths shrink.
    for ax in (sea, zoom):
        ax.add_patch(Rectangle((box.xlo, box.ylo), width, height,
                               fill=False, lw=1.55, ec=hs.OCHRE, zorder=4))
    radius = .77 * width**.80 * 1.40**.20
    zoom.set(xlim=(np.pi-radius, np.pi+radius),
             ylim=(np.pi/2-radius, np.pi/2+radius), aspect="equal",
             xticks=[], yticks=[])
    zoom.plot(np.pi, np.pi/2, marker="+", color=hs.NAVY, ms=5, mew=1, zorder=5)
    zoom.set_axis_off()
    f = sections[i].T
    speed = section(cut, f.x, f.z, f.speed, np.linspace(0, 1.5, 16),
                    hs.DENSITY_COLORMAP)
    tag = (f"Level {int(box.level)}" if box.weight == 0 else
           f"Levels {int(box.level)} to {int(box.next_level)}")
    return (tag, f"Section at $y={y[i]:.2f}$ m",
            (r"$x$ (m)", "Box width (m)", r"$x$ (m)"),
            ((sea, top, "Elevation (m)", [-.24, 0, .24]),
             (cut, speed, "Speed (m/s)", [0, .5, 1, 1.5])))


def legend(fig, axes, moving):
    handles, labels = [], []
    for ax in axes:
        lines, names = ax.get_legend_handles_labels()
        for line, label in zip(lines, names):
            if label not in labels:
                handles.append(line)
                labels.append(label)
    if handles:
        fig.legend(handles, labels, ncol=len(handles), fontsize=9.2,
                   columnspacing=1.25, handlelength=1.8, loc="upper center",
                   bbox_to_anchor=(.39 if "Conformal" in labels else .5, .845 if moving else 1.0))


def colour_keys(fig, specs, moving):
    # A single exterior scale per field applies to all four snapshots.
    y = .738 if moving else .939
    for ax, field, label, ticks in specs:
        pos = ax.get_position()
        cax = fig.add_axes([pos.x0, y, pos.width, .032 if moving else .016])
        cb = fig.colorbar(field, cax=cax, ticks=ticks, orientation="horizontal")
        cb.outline.set_linewidth(.5)
        cb.ax.tick_params(labelsize=8.6, pad=1.5, length=2)
        cb.ax.set_title(label, fontsize=9.5, pad=4)


def layout(scene, rows):
    moving = len(rows) == 1
    widths = {group: (1.6, 1), directional: (1, .47, 1)}.get(scene, (1, 1))
    colour = scene in (group, directional)
    fig, axes = plt.subplots(len(rows), len(widths), squeeze=False, width_ratios=widths,
                             figsize=(6.8, 3.64) if moving else (hs.WIDTH, 6.06),
                             layout="none", dpi=150 if moving else 110)
    if moving:
        fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.102, right=.97, bottom=.17 if moving else .086,
                        top=(.605 if colour else .675) if moving else (.83 if colour else .9),
                        hspace=.425, wspace=.38 if scene is directional else .445)
    for j, (pair, i) in enumerate(zip(axes, rows)):
        if moving:
            for ax in pair:
                ax.set_facecolor(hs.PAPER)
        name, detail, labels, fields = scene(pair, i)
        if moving:
            # Leave the top right free for the reader's playback controls.
            fig.text(.086, .924, name, color=hs.NAVY, weight="bold", fontsize=12)
            fig.text(.51, .924, detail, fontsize=11)
        else:
            pair[0].set_title(name, color=hs.NAVY, loc="left", pad=6, fontsize=9.5)
            pair[-1].set_title(detail, loc="left", pad=6, fontsize=9.5)
        if scene is directional:
            box = read("directional_2d_boxes")[i]
            pair[1].set_title(f"Width {box.xhi-box.xlo:.4f} m", loc="center", fontsize=8.9, pad=5)
        for ax, label in zip(pair, labels):
            axes_style(ax)
            ax.tick_params(labelsize=9.1, labelbottom=j == len(rows)-1)
            if j == len(rows)-1 and ax.axison:
                ax.set_xlabel(label)
        if j == 0:
            legend(fig, pair, moving)
            colour_keys(fig, fields, moving)
    return fig


def paper_colour(path):
    """Restore paper exactly after median-cut rounding the shared GIF palette."""
    with Image.open(path) as gif:
        paper_index = gif.getpixel((0, 0))
    data = bytearray(path.read_bytes())
    # The global colour table starts after the 13-byte GIF header and screen
    # descriptor. No frame pixels or timing data need to be recompressed.
    assert data[:6] == b"GIF89a" and data[10] & 0x80
    palette_end = 13 + 3 * (2 << (data[10] & 7))
    start = 13 + 3 * paper_index
    assert start + 3 <= palette_end
    data[start:start + 3] = bytes.fromhex(hs.PAPER[1:])
    author = b"Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
    data[palette_end:palette_end] = b"!\xfe" + bytes([len(author)]) + author + b"\0"
    path.write_bytes(data)


def movie(name, scene, indices, title, description):
    """Use exactly the same data, frame indices and plotting code in both formats."""
    key = "anim-" + name
    output(layout(scene, indices), key, title, description)
    images = []
    for i in range(36):
        fig = layout(scene, [i])
        frame_key = f"{key} frame {i+1}"
        check_edges(fig, frame_key, fixed=True)
        check_layout(fig, frame_key)
        images.append(fig_to_rgb(fig))
        plt.close(fig)
    target = docs / "figures" / (key + ".gif")
    save_gif(images, target, fps=8, end_hold_ms=800, max_colors=128)
    paper_colour(target)
    with Image.open(target) as gif:
        assert gif.n_frames == 36 and gif.info["loop"] == 0
        paper = tuple(bytes.fromhex(hs.PAPER[1:]))
        for i in range(gif.n_frames):
            gif.seek(i)
            corner = gif.crop((int(.825*gif.width), 0, gif.width, int(.125*gif.height)))
            assert corner.convert("RGB").getcolors() == [(corner.width * corner.height, paper)]
    print(target.name, len(images), "frames,", target.stat().st_size, "bytes", flush=True)


if __name__ == "__main__":
    movie("crest-plane", crest, [0, 18, 30, 35],
          "Move a probe up the crest line",
          "The arrows show water velocity from the crest plane. The order-seven "
          "profile uses a linear scale to 0.5 m/s and a logarithmic scale beyond. "
          "The still-water reconstruction grows rapidly above zero.")
    movie("shallow-collar", collar, [0, 7, 15, 35],
          "What changes when the bed limits the collar?",
          "The water thickness decreases from left to right in normalized units. "
          "The three second-derivative bounds Q use oscillation 2. A fourth curve "
          "uses oscillation 0.001 and Q = 1. A narrower collar raises the vertical bound.")
    movie("stokes-adverse", stokes, [0, 7, 13, 35],
          "Can a good fit miss a crest?",
          "The largest errors lie between fitting points near the crest. "
          "Extra samples reduce the mismatch. The contour gives a tighter "
          "velocity bound than the ball at depth seven eighths.")
    movie("hos-evolution", group, [0, 12, 23, 35],
          "Pressure and velocity beneath a travelling group",
          "Arrows follow the velocity. Colour gives dynamic pressure. "
          "The error profile on the right follows the marked vertical column "
          "below the highest sampled point in each snapshot.")
    movie("directional-2d", directional, [0, 10, 20, 35],
          "Locate the crest of a directional sea",
          "The middle view magnifies the box containing the crest. "
          "The dashed line on the elevation map marks the transverse position "
          "of each vertical speed section. All sections use the same wave.")
