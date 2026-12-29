# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the printed snapshots and the online sequences from the same solver output."""
from pathlib import Path

import house_style as hs
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.text import Text

from anim_helper import fig_to_rgb, save_gif
from style import save

hs.configure(10, usetex=False, family="libertine")
docs = Path(__file__).resolve().parents[1]


def data(key):
    return np.loadtxt(docs / "data" / "frames" / (key + ".csv"), skiprows=2, delimiter=",")


def curve(ax, i, x, y, name, every=None, **kwargs):
    style = hs.series(i)
    if every is None:
        style["marker"] = None
    ax.plot(x, y, label=name, **style, markevery=every, ms=3.6, **kwargs)


def check(fig, key, canvas=False):
    problems = hs.check_overlaps(fig)
    if problems:
        raise ValueError(f"{key}: {problems}")
    if canvas:
        renderer = fig.canvas.get_renderer()
        for txt in fig.findobj(Text):
            if not txt.get_visible() or not txt.get_text():
                continue
            box = txt.get_bbox_patch() or txt
            bb = box.get_window_extent(renderer)
            if bb.overlaps(fig.bbox) and not all(fig.bbox.contains(*xy) for xy in bb.get_points()):
                raise ValueError(f"{key}: clipped {txt.get_text()!r}")


def drawing(fig, key, description):
    check(fig, key)
    save(fig, key, description)


def heading(fig, ax, title):
    if title:
        fig.text(.115, .925, title, va="center", color=hs.NAVY, fontsize=11)
    else:
        handles, labels = ax.get_legend_handles_labels()
        fig.legend(handles, labels, loc="center left", bbox_to_anchor=(.08, .925),
                   ncol=len(labels), borderaxespad=0)


def stamp(fig, text):
    fig.text(.955, .925, text, ha="right", va="center",
             bbox=dict(boxstyle="round,pad=0.32", fc=hs.PAPER, ec=hs.MIST, lw=.8))


def movie(key, description, indices, snapshots, panel, label, xlabel, ylabel,
          title=None, periodic=False, detail=None):
    """The panel function uses identical limits, samples and styles in both editions."""
    assert len(indices) in range(36, 57) and set(snapshots) <= set(indices)
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(hs.WIDTH, 2.35), layout="none")
    fig.subplots_adjust(left=.115, right=.975, bottom=.225, top=.79 if title else .715, wspace=.18)
    for ax, j in zip(axes, snapshots, strict=True):
        panel(ax, j)
        ax.set_title(label(j), loc="center", pad=5)
    axes[0].set_ylabel(ylabel)
    fig.supxlabel(xlabel, fontsize=10, y=.005)
    if title is None:
        handles, labels = axes[-1].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=len(labels), borderaxespad=0)
    drawing(fig, key, description)

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.05), dpi=150, layout="none")
    fig.subplots_adjust(left=.145, right=.955, bottom=.185, top=.81)
    fig.patch.set_facecolor(hs.PAPER)
    frames = []
    for j in indices:
        ax.clear()
        ax.set_facecolor(hs.PAPER)
        panel(ax, j)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        if not frames:
            heading(fig, ax, title)
            stamp(fig, label(j))
            limits = ax.get_xlim(), ax.get_ylim()
        caption = label(j) if detail is None else f"{label(j)}     {detail(j)}"
        fig.texts[-1].set_text(caption)
        assert limits == (ax.get_xlim(), ax.get_ylim())
        check(fig, key, canvas=True)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    encode(key, frames, periodic=periodic)


def encode(key, frames, periodic=False, field=False):
    path = save_gif(frames, docs / "figures" / (key + ".gif"), fps=16,
                    end_hold_ms=0 if periodic else 500, max_colors=112 if field else 64,
                    dither=field)
    print(f"{key}: {len(frames)} frames, {path.stat().st_size} bytes, no overlaps", flush=True)
    if path.stat().st_size >= 650_000:
        raise ValueError(f"{key}: animation exceeds 650 kB")
