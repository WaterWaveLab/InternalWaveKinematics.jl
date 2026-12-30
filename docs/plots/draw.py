# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Reference-plane and transfer tests. Run after docs/measure.jl."""
from decimal import Decimal, localcontext
from functools import lru_cache

import matplotlib
matplotlib.use("Agg")
from matplotlib.text import Text
from matplotlib.ticker import NullLocator

from style import curve, docs, hs, np, plt, save


@lru_cache(None)
def read(key):
    """The first line identifies the author and the next names the columns."""
    rows = np.genfromtxt(docs / "data" / (key + ".csv"), delimiter=",",
                         names=True, skip_header=1).view(np.recarray)
    for name in rows.dtype.names:
        if not np.isfinite(rows[name]).all():
            raise ValueError(f"Nonfinite {name} in {key}")
    return rows


def check_edges(fig, key, *, fixed=False):
    """Supplement the house overlap test with spine and canvas checks."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    edges = [s.get_path().get_extents(s.get_transform()).padded(.4)
             for ax in fig.axes if ax.axison
             for s in ax.spines.values() if s.get_visible()]
    for label in fig.findobj(Text):
        if not label.get_visible() or not label.get_text().strip():
            continue
        box = label.get_window_extent(renderer)
        if any(box.overlaps(edge) for edge in edges):
            raise ValueError(f"{key} spine crossing at {label.get_text()!r}")
        if fixed and not all(fig.bbox.contains(*p) for p in box.get_points()):
            raise ValueError(f"{key} clips {label.get_text()!r}")


def output(fig, key, title, description):
    check_edges(fig, key)
    save(fig, key, title, description)
    print(key + ".svg", flush=True)


def axes_style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color(hs.SLATE)
    ax.tick_params(color=hs.SLATE)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    hs.grid(ax)


def seventh_order():
    data = read("crest_plane_profiles")
    field = data[data.order == 7]
    profile = field[field.x == 0]
    assert np.array_equal(profile.frame, np.arange(1, 37))
    return field, profile


def profile_plot(ax, p, *, current=None):
    # Linear around the physical velocity and logarithmic in the unstable tail.
    # Allow for a sign change of the amplified roundoff on another runtime.
    ax.set_xscale("symlog", linthresh=.5, linscale=10)
    ticks = [.1, .4, 1e6, 1e12, 1e18]
    labels = ["0.1", "0.4", r"$10^6$", r"$10^{12}$", r"$10^{18}$"]
    if p.u_zero.min() < 0:
        ticks = [-1e16, -1e7, 0, .4, 1e7, 1e16]
        labels = [r"$-10^{16}$", r"$-10^7$", "0", "0.4", r"$10^7$", r"$10^{16}$"]
    ax.set_xticks(ticks, labels)
    ax.set_xlim(-1e20 if p.u_zero.min() < 0 else 0, 1e20)
    ax.set(ylim=(-1.09, .43), yticks=[-1, -.5, 0, .35])
    ax.plot(p.u_exact, p.z, color=hs.NAVY, lw=1.9, label="Conformal")
    ax.plot(p.u_crest, p.z, ls="none", marker="o", ms=4, mfc="none",
            color=hs.TEAL, markevery=(1, 3), label="Crest plane", zorder=4)
    ax.plot(p.u_zero, p.z, color=hs.WINE, ls=hs.DASHES[1], lw=1.3,
            marker="s", ms=3.1, mfc="none", markevery=4, label="Still water")
    if current is not None:
        for name, c, marker, size in (("u_zero", hs.WINE, "s", 6),
                                      ("u_crest", hs.TEAL, "o", 4.5)):
            ax.plot(p[name][current], p.z[current], marker=marker, color=c, ms=size)
    axes_style(ax)


def crest():
    _, p = seventh_order()
    a = read("crest_plane_orders")
    assert np.array_equal(a.order, [3, 5, 7])
    probe = np.argmin(abs(p.depth - .1))
    for name in ("z", "err_crest", "err_zero"):
        np.testing.assert_allclose(p[name][probe], a[name][-1], rtol=1e-8)
    fig, (left, right) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.0), layout="none")
    fig.subplots_adjust(left=.105, bottom=.19, right=.973, top=.75, wspace=.48)
    profile_plot(left, p)
    left.set(xlabel=r"Horizontal velocity $u(0,z)$ (m/s)", ylabel=r"Height $z$ (m)")
    hs.panel(left, r"Profile at $M=7$")
    right.set(yscale="log", xlim=(2.55, 7.45), xticks=[3, 5, 7],
              ylim=(2e-7, 4e9), yticks=10.**np.arange(-6, 10, 3),
              xlabel=r"Order $M$", ylabel="Velocity error (m/s)")
    curve(right, 2, a.order, a.err_crest, "Crest plane")
    right.lines[-1].set_marker("o")
    curve(right, 1, a.order, a.err_zero, "Still water")
    axes_style(right)
    hs.panel(right, "Probe below the crest")
    fig.legend(*left.get_legend_handles_labels(), loc="upper center", ncol=3)
    output(fig, "crest-plane-overview", "Which reference plane recovers the crest velocity?",
           "The horizontal velocity scale is linear up to 0.5 and logarithmic beyond. "
           "The crest-plane profile follows the conformal solution. A tenth of a unit "
           "below the crest the velocity error decreases with order only from the crest plane.")


def deep_errors(orders):
    """Remainders of exp(2(b-a)) for a = 1.5, b = 0.1, in deep water."""
    # Form the exact exponential and the partial sums at higher precision
    # so the displayed remainders below double precision retain their scale.
    with localcontext() as ctx:
        ctx.prec = 70
        argument = Decimal("-2.8")
        exact = argument.exp()
        total = term = Decimal(1)
        errors = []
        for degree in orders:
            if degree:
                term *= argument / int(degree)
                total += term
            errors.append(float(abs(exact - total)))
        return errors


def transfer():
    data = read("h2_transfer_comparison")
    heights, sums = data[data.order == 0], data[data.b == .1]
    assert np.array_equal(sums.order, np.arange(33))
    assert sums.a06_radius[0] > 1 > sums.a15_radius[0]
    fig, (left, right) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.17), layout="none")
    fig.subplots_adjust(left=.092, bottom=.18, top=.72, right=.982, wspace=.50)
    left.plot(heights.b, heights.exact, color=hs.NAVY, lw=1.8, label="Exact")
    curve(left, 2, heights.b, heights.corrected, "Corrected", 5)
    curve(left, 1, heights.b, heights.printed, "Printed (23)", 5)
    left.set(xlim=(-.226, .226), xticks=[-.2, 0, .2], ylim=(.48, 1.54),
             xlabel=r"Target height $b / d$", ylabel="Multiplier")
    right.set(yscale="log", xlim=(-1.8, 33.8), ylim=(1e-24, 2e3),
              xticks=[0, 8, 16, 24, 32], yticks=10.**np.arange(-20, 1, 5),
              xlabel=r"Order $M$", ylabel="Absolute error")
    curve(right, 0, sums.order, abs(sums.a06_partial - sums.a06_exact),
          r"Bed, $a=0.6$", 4)
    curve(right, 1, sums.order, abs(sums.a15_partial - sums.a15_exact),
          r"Bed, $a=1.5$", 4)
    curve(right, 2, sums.order, deep_errors(sums.order), r"Deep, $a=1.5$", 4)
    for ax in (left, right):
        axes_style(ax)
        ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.025), ncol=2,
                  columnspacing=.85, handlelength=1.9, fontsize=9.3)
    output(fig, "h2-transfer-comparison", "Transfer of a cosine of wavenumber two",
           "At unit depth the corrected quadratic follows the exact multiplier from "
           "a source at zero. For a target at 0.1, the series converges from 0.6 "
           "but fails from 1.5. The deep-water series from 1.5 converges.")


if __name__ == "__main__":
    crest()
    transfer()
