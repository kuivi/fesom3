"""Shared matplotlib style for the channel analysis figures (static PNG).
Colours: the dataviz reference palette (categorical slots in fixed order; blue/red diverging with a
gray midpoint; one-hue blue sequential ramp)."""
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

SERIES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
DASHES = ['-', '--', '-.', ':', (0, (5, 1)), (0, (3, 1, 1, 1)), (0, (1, 1)), (0, (8, 2))]
TEXT = '#191919'
TEXT2 = '#666666'
GRID = '#dddddd'
STRIP = '#e4e4e4'
DIVERGING = LinearSegmentedColormap.from_list(
    'blue_gray_red', ['#0e3d7e', '#2370cd', '#84b9f3', '#efefef', '#f4a3a3', '#ec4647', '#9c1c1d'])
SEQUENTIAL = LinearSegmentedColormap.from_list(
    'blue_seq', ['#f4f8fd', '#cce3fd', '#84b9f3', '#338ced', '#1b64be', '#0e3d7e'])


def setup():
    plt.rcParams.update({
        'figure.dpi': 110, 'savefig.dpi': 130, 'font.size': 9, 'axes.titlesize': 10,
        'axes.edgecolor': TEXT2, 'axes.labelcolor': TEXT, 'xtick.color': TEXT2, 'ytick.color': TEXT2,
        'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.spines.top': False,
        'axes.spines.right': False, 'lines.linewidth': 1.6, 'legend.frameon': False,
    })


def shade_strips(ax, strips, label=None, axis='x'):
    """grey bands for the transition strips [(a, b), ...]"""
    for i, (a, b) in enumerate(strips):
        if axis == 'x':
            ax.axvspan(a, b, color=STRIP, zorder=0, lw=0, label=label if i == 0 else None)
        else:
            ax.axhspan(a, b, color=STRIP, zorder=0, lw=0, label=label if i == 0 else None)


def colorbar(fig, im, ax, **kw):
    """a colorbar without the rc grid (matplotlib 3.5 warns when a grid is removed implicitly)"""
    with plt.rc_context({'axes.grid': False}):
        return fig.colorbar(im, ax=ax, **kw)


def flat_ylim(ax, values, rel=1e-6):
    """a linear y axis without offset notation; values constant to roundoff (h on a uniform mesh)
    are shown as a flat line in a band of +-10 % around them instead of a zoom into the roundoff"""
    import numpy as np
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if ax.get_yscale() != 'linear' or v.size == 0:
        return
    ax.ticklabel_format(axis='y', useOffset=False)
    mag = np.abs(v).max()
    if mag > 0 and v.max() - v.min() <= rel * mag:
        c = 0.5 * (v.max() + v.min())
        ax.set_ylim(c - 0.1 * mag, c + 0.1 * mag)


def log_or_linear(ax, values):
    """log y axis when the positive values span more than a factor 20, else linear; minor tick
    labels on a log axis that spans less than two decades"""
    import numpy as np
    from matplotlib import ticker
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    if v.size == 0 or v.max() / v.min() <= 20:
        return
    ax.set_yscale('log')
    if v.max() / v.min() < 100:
        ax.yaxis.set_minor_formatter(ticker.LogFormatterSciNotation(labelOnlyBase=False, minor_thresholds=(2, 0.4)))
