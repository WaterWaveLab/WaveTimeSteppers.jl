# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Physical states and error diagnostics for the seven time-stepping tutorials."""
import numpy as np
from frames import curve, data, docs, drawing, hs, movie, plt


def legend(ax, cols=2):
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.015), ncol=cols, borderaxespad=0)


def phase():
    t, a, b, c = data("triad").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55))
    for k, v in enumerate((a, b, c)):
        curve(ax, k, t, v, f"Mode {k+1}", 10)
    ax.set(xlabel="Time", ylabel="Squared amplitude", xlim=(-.24, 20.24),
           ylim=(-.006, .168), yticks=[0, .04, .08, .12, .16], xticks=range(0, 21, 5))
    legend(ax, 3)
    drawing(fig, "triad_actions", "Each rise in the third squared amplitude matches the loss in each of the other two.")

    # The same dealiased breather run as the opening example, every fourth output.
    raw = np.loadtxt(docs / "data" / "breather.csv", delimiter=",", skiprows=2)
    x, times, modulus = raw.reshape(-1, 128, 3).transpose(2, 0, 1)
    assert np.isclose(modulus.max(), 1 + np.sqrt(2), atol=1e-7, rtol=0)
    def profile(ax, j):
        xx = np.r_[x[j], -x[j, 0]]
        m = np.r_[modulus[j], modulus[j, 0]]
        ax.axhline(1, lw=.8, ls="--", color=hs.SLATE)
        ax.fill_between(xx, 1, m, color=hs.TEAL, alpha=.16)
        curve(ax, 0, xx, m, None, lw=1.6)
        ax.set(xlim=(xx[0], xx[-1]), xticks=[-2, 0, 2], ylim=(0, 2.55), yticks=[0, 1, 2])
    movie("breather_focus", "The envelope rises above twice the uniform background and then relaxes.",
          range(0, 201, 4), (40, 100, 120), profile, lambda j: f"t = {times[j,0]:.1f}",
          "Position  $x$", "Envelope modulus", title="Focusing on a unit background")


def hidden():
    t, real, imag = data("turn").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.35))
    curve(ax, 0, t, real, "Real part")
    curve(ax, 2, t, imag, "Imaginary part")
    ax.set(xlabel="Time", ylabel="Mode components", xlim=(0, t[-1]),
           xticks=[0, .01, .02, .03], yticks=[-1, 0, 1], ylim=(-1.1, 1.1))
    legend(ax)
    drawing(fig, "fast_turn", "The mode completes a turn in about 0.0314 time units, with very little decay.")

    t, linear, hidden = data("damping").T
    def endpoints(ax, j):
        ax.fill_between(t[:j+1], linear[:j+1], hidden[:j+1], color=hs.WINE, alpha=.09)
        ax.vlines(t[j], .8, hidden[j], color=hs.SLATE, ls=":", lw=.9)
        for k, v, name in ((0, linear, "Damping in L"), (1, hidden, "Damping in N")):
            curve(ax, k, t[:j+1], v[:j+1], name, [j], lw=1.6)
        ax.set(xlim=(-.5, 20.5), ylim=(.8, 1.015), xticks=[0, 10, 20], yticks=[.8, .9, 1])
    movie("missed_decay", "Damping in the linear part gives the exact decay. The endpoint pair misses nearly all the loss when damping is in the force.",
          range(41), (10, 20, 40), endpoints, lambda j: f"T = {t[j]:.1f}",
          "Final time of each run", "Amplitude at final time",
          detail=lambda j: f"Missed loss {hidden[j]-linear[j]:.2%}")


def longrun():
    t, _, v = data("pulse").reshape(-1, 129, 3).transpose(2, 0, 1)
    # The native length is odd. Zero padding the half spectrum therefore
    # requires no Nyquist split. Keep the original nodes visible in the setup.
    fine = 4 * v.shape[1]
    grid = np.arange(fine + 1) * (40 / fine)
    waves = np.fft.irfft(np.fft.rfft(v, axis=1), n=fine, axis=1) * 4
    assert np.allclose(waves[:, ::4], v, rtol=0, atol=1e-14)
    fig, (ax, spec) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.45))
    curve(ax, 0, grid, np.r_[waves[0], waves[0, 0]], None, (16, 32))
    ax.set(xlabel="Position", ylabel="Field", xticks=[0, 20, 40], xlim=(0, 40))
    spectrum = np.abs(np.fft.rfft(v[0])/129)
    curve(spec, 0, np.arange(65), spectrum, None, 8)
    spec.set(xlabel="Mode index", ylabel="Fourier modulus", yscale="log",
             xticks=[0, 16, 32, 48, 64], yticks=[1e-9, 1e-7, 1e-5, 1e-3, .1])
    drawing(fig, "soliton_modes", "The solitary wave begins at the midpoint. Its spectrum decays towards the last mode at index 64.")

    def pulse(ax, j):
        xx, a = grid, np.r_[waves[j], waves[j, 0]]
        ax.fill_between(xx, a, color=hs.TEAL, alpha=.18)
        curve(ax, 0, xx, a, None, lw=1.55)
        ax.set(xlim=(0, 40), ylim=(-.04, 1.08), xticks=[0, 20, 40], yticks=[0, .5, 1])
    movie("soliton_travel", "The crest travels from position 20 to the periodic seam at 40, where it appears on both edges.",
          range(51), (0, 25, 50), pulse, lambda j: f"t = {t[j,0]:.1f}",
          "Position in the periodic interval", "Field", title="A solitary wave on 129 nodes")


def stochastic():
    t, *samples = data("paths").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.45))
    for i, v in enumerate(samples):
        curve(ax, i, t, v, f"Path {i+1}", 1)
    ax.set(xlim=(-.05, 4.05), xlabel="Time", ylabel="Squared amplitude", xticks=range(5))
    legend(ax, 3)
    drawing(fig, "noisy_paths", "Three of the 4096 paths fluctuate even as the ensemble approaches its limiting mean square.")

    # Keep each full bin and put the complete right tail into the final bin.
    action = data("ensemble")
    edges = np.arange(0, 4.01, .25)
    centres = edges + .125
    mean = -np.expm1(-4)
    model = -np.diff(np.r_[np.exp(-edges/mean), 0])
    counts = np.unique(np.round(np.geomspace(32, len(action), 55)).astype(int))
    def distribution(ax, n):
        mass = np.histogram(action[:n], bins=np.r_[edges, np.inf])[0]/n
        ax.bar(centres, mass, width=.215, color=hs.TEAL, alpha=.55, label="Ensemble")
        curve(ax, 0, centres, model, "Exact bin mass", 1)
        ax.set(xlim=(-.05, 4.32), ylim=(0, .335), xticks=[.125, 2.125, 4.125],
               xticklabels=["0", "2", "4+"], yticks=[0, .1, .2, .3])
    movie("ensemble_law", "More realisations bring the observed frequencies closer to the exponential law at time four.",
          counts, counts[[0, 27, -1]], distribution, lambda n: f"n = {n:,}",
          "Squared amplitude at time four  (lower bin edge)", "Probability")


def transport():
    h, cell, initial, ssp, rk = data("transport").reshape(-1, 8, 5).transpose(2, 0, 1)
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(hs.WIDTH, 2.3))
    k = np.flatnonzero(h[:, 0] == 1).item()
    for ax, a, title in zip(axes, (initial[k], ssp[k]), ("Initial pulse", "One SSP step of length 1")):
        ax.bar(cell[k], a, width=.85, color=hs.NAVY, alpha=.85)
        ax.set(xticks=cell[k], xlabel="Cell", ylim=(0, 1.05))
        ax.set_title(title)
    axes[0].set_ylabel("Cell mass")
    drawing(fig, "pulse_cells", "One positive upwind step redistributes the first cell’s mass among eight periodic cells.")

    def one_step(ax, j):
        ax.axhline(0, lw=.75, color=hs.SLATE)
        curve(ax, 0, cell[j], ssp[j], "SSPRK104", 1)
        curve(ax, 1, cell[j], rk[j], "Classical RK4", 1)
        ax.set(xlim=(.5, 8.5), ylim=(-.33, .84), xticks=[1, 4, 8], yticks=[-.3, 0, .4, .8])
    movie("pulse_sign", "A single RK4 step produces negative fourth-cell mass above step size one. SSPRK104 remains positive.",
          range(41), (24, 32, 40), one_step, lambda j: f"h = {h[j,0]:.3f}",
          "Cell index", "Mass after one step")


def geometric():
    step, x, y, vx, vy, drift = data("kepler").T
    fig, (ax, speed) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.6))
    first = slice(65)
    curve(ax, 0, x[first], y[first], None, list(range(0, 64, 4)))
    ax.plot(0, 0, "+", color=hs.OCHRE, ms=9, mew=1.5)
    ax.set(aspect="equal", xlabel="Position  $q_1$", ylabel="$q_2$", xlim=(-1.72, .53),
           ylim=(-.95, .95), xticks=[-1.5, -1, -.5, 0, .5], yticks=[-.8, 0, .8])
    curve(speed, 0, step[first]/64, np.hypot(vx, vy)[first], None, 4)
    speed.set(xlabel="Time / period", ylabel="Speed", xticks=[0, .5, 1], ylim=(.4, 2.1))
    drawing(fig, "orbit_speed", "The body moves fastest near the force centre marked by a cross. Circles mark equal intervals of time.")

    def orbit(ax, n):
        block = slice(64*(n-1), 64*n+1)
        curve(ax, 0, x[first], y[first], "First period")
        curve(ax, 1, x[block], y[block], "Latest period", [-1], lw=1.5)
        ax.plot(0, 0, "+", color=hs.OCHRE, ms=8, mew=1.5)
        ax.set(aspect="equal", xlim=(-1.75, .56), ylim=(-.95, .95), xticks=[-1.5, 0], yticks=[-.8, 0, .8])
    movie("orbit_drift", "The RK4 orbit contracts over a hundred periods. The square marks the end of the latest period.",
          [1, *range(2, 101, 2)], (2, 50, 100), orbit, lambda n: f"Period {n}",
          "Position  $q_1$", "$q_2$",
          detail=lambda n: f"Energy loss {abs(drift[n*64]):.1%}")


def rotations():
    t, *body = data("body").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55))
    for i, component in enumerate(body):
        curve(ax, i, t, component, f"$L_{i+1}$", 2)
    ax.set(xlabel="Time", ylabel="Body angular momentum", xticks=[0, .25, .5, .75, 1],
           ylim=(-1.55, 2.2), xlim=(-.02, 1.02))
    legend(ax, 3)
    drawing(fig, "body_axes", "All three body components change during free rotation while their squared sum stays at six.")

    t, first, second, num1, num2 = data("exchange").T
    def exchange(ax, j):
        ax.vlines(t[j], 0, 1, color=hs.SLATE, ls=":", lw=.9)
        for k, line, points in ((0, first, num1), (1, second, num2)):
            ax.hlines(line[j], t[j], 1, ls=":", color=hs.SERIES[k], lw=.9)
            curve(ax, k, t[:j+1], line[:j+1], f"Mode {k+1}")
            ax.plot(t[:j+1], points[:j+1], **(hs.series(k) | {"linestyle": "none"}), ms=3.4)
        ax.set(xlim=(-.03, 1.03), ylim=(-.055, 1.055), xticks=[0, .5, 1], yticks=[0, .5, 1])
    movie("mode_transfer", "The second mode gains the squared amplitude lost by the first. The exact curves cross near time 0.79.",
          range(49), (12, 36, 48), exchange, lambda j: f"t = {t[j]:.3f}",
          "Time", "Squared amplitude",
          detail=lambda j: f"Mode 2 share {second[j]:.1%}")


if __name__ == "__main__":
    phase()
    hidden()
    longrun()
    stochastic()
    transport()
    geometric()
    rotations()
