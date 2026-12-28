# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import csv
from style import docs, hs, np, plt, save, curve, legend


def _break_at_poles(x, y, poles):
    xs, ys = [], []
    for i in range(len(x)):
        if i > 0 and any(x[i - 1] < p < x[i] for p in poles):
            xs.append(np.nan)
            ys.append(np.nan)
        xs.append(x[i])
        ys.append(y[i])
    return np.array(xs), np.array(ys)


def _nearest_indices(x, targets):
    out = []
    valid = np.where(np.isfinite(x))[0]
    for target in targets:
        j = valid[np.argmin(np.abs(x[valid] - target))]
        out.append(int(j))
    return out


def build_figure():
    rot, drv = [], []
    with (docs / 'data' / 'tut_hidden.csv').open() as fh:
        next(fh)
        next(fh)
        for panel, x, c1, c2, c3 in csv.reader(fh):
            vals = (float(x), float(c1), float(c2), float(c3))
            if panel == 'rotating':
                rot.append(vals)
            elif panel == 'driven':
                drv.append(vals)

    theta, r_fsal, r_54, _ = np.array(rot).T
    rtol, e_dk, e_43, e_54 = np.array(drv).T
    poles = (8.986818915818127, 15.450503673875414, 21.808243318857798, 8 * np.pi)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained')

    # Left panel: error-to-estimate ratio vs linear angle on u' = i theta u + exp(i theta t).
    ax1.axhspan(1e-4, 1.0, facecolor=hs.SAND, alpha=0.65, lw=0, zorder=0)
    ax1.axhline(1.0, color=hs.SLATE, ls=':', lw=0.95, label='ratio = 1', zorder=1)
    for k, p in enumerate(poles):
        ax1.axvline(
            p,
            color=hs.MIST,
            ls='--',
            lw=0.9,
            label='blind spots' if k == 0 else None,
            zorder=0,
        )
    xf, yf = _break_at_poles(theta, r_fsal, poles)
    m54 = _nearest_indices(theta, (2.5, 8.0, 14.0, 20.5, 25.5))
    mf = _nearest_indices(xf, (2.5, 6.2, 12.0, 17.8, 23.0))
    curve(ax1, 0, theta, r_54, 'ETDRK54', every=m54)
    curve(ax1, 1, xf, yf, 'ETDRK54FSAL', every=mf)
    pole_labels = [
        (poles[0] + 0.45, 7.5, r'$\theta_1$'),
        (poles[1] + 0.45, 7.5, r'$\theta_2$'),
        (poles[2] + 0.45, 7.5, r'$\theta_3$'),
        (poles[3] + 0.35, 7.5, r'$8\pi$'),
    ]
    for px, py, lbl in pole_labels:
        ax1.text(px, py, lbl, color=hs.SLATE, fontsize=8.2, ha='left', va='center')
    ax1.set(
        yscale='log',
        xlim=(0.0, 27.0),
        ylim=(1e-4, 1e8),
        xticks=[0, 5, 10, 15, 20, 25],
        yticks=[1e-4, 1e-2, 1e0, 1e2, 1e4, 1e6, 1e8],
        xlabel=r'Linear angle  $\theta = |\omega h|$',
        ylabel=r'$|u_1 - u_{\mathrm{ex}}| / |\mathrm{est}|$',
    )
    ax1.minorticks_off()
    legend(ax1, 2)

    # Right panel: final relative error vs rtol on the autonomous driven harmonic.
    ax2.plot(rtol, rtol, color=hs.SLATE, ls=':', lw=0.95, label='error = rtol', zorder=1)
    curve(ax2, 1, rtol, e_dk, 'DingKang43', every=2)
    curve(ax2, 2, rtol, e_43, 'ETDRK43', every=2)
    curve(ax2, 0, rtol, e_54, 'ETDRK54', every=2)
    ax2.set(
        xscale='log',
        yscale='log',
        xlim=(5e-10, 2e-3),
        ylim=(4e-14, 2.0),
        xticks=[1e-9, 1e-7, 1e-5, 1e-3],
        yticks=[1e-12, 1e-9, 1e-6, 1e-3, 1e0],
        xlabel=r'Relative tolerance  $\mathrm{rtol}$',
        ylabel='Final relative error',
    )
    ax2.minorticks_off()
    legend(ax2, 2)

    problems = hs.check_overlaps(fig)
    assert not problems, 'Overlaps detected:\n' + '\n'.join(problems)
    return fig


def draw():
    fig = build_figure()
    save(
        fig,
        'tut_hidden',
        'Left panel, error-to-estimate ratio for one step of length one on a '
        'rotating force against linear angle theta from 0.5 to 27: ETDRK54FSAL '
        'spikes at the blind spots theta_1, theta_2, theta_3 and 8 pi, whereas '
        'ETDRK54 stays below one everywhere. Right panel, final relative error '
        'against relative tolerance on the autonomous driven harmonic: '
        'DingKang43 stays near a blind plateau while ETDRK43 and ETDRK54 drop '
        'linearly with tolerance.',
    )


draw()
