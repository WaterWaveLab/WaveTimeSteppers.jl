# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import csv
from style import docs, hs, np, plt, save, curve, legend


def build_figure():
    prec, noise = [], []
    with (docs / 'data' / 'tut_stochastic_precision.csv').open() as fh:
        reader = csv.reader(fh)
        next(reader)
        next(reader)
        for sec, x, y1, y2, y3 in reader:
            row = (float(x), float(y1), float(y2), float(y3))
            if sec == 'prec':
                prec.append(row)
            else:
                noise.append(row)
    prec = np.array(prec)
    noise = np.array(noise)

    h, e32, e64, ed64 = prec.T
    t, ms, ex, se = noise.T

    fig, (ax_l, ax_r) = plt.subplots(
        1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained'
    )

    curve(ax_l, 1, h, e32, 'Float32', every=2)
    curve(ax_l, 2, h, e64, 'Float64', every=2)
    curve(ax_l, 0, h, ed64, 'Double64', every=2)

    h_ref = np.array([1.0 / 2048, 1.0 / 16])
    y_ref = 5.0e-4 * h_ref ** 5
    ax_l.plot(h_ref, y_ref, color=hs.SLATE, ls='--', lw=0.9)
    ax_l.text(
        1.0 / 110,
        2.5e-16,
        r'$O(h^5)$',
        color=hs.SLATE,
        fontsize=8.5,
        ha='left',
        va='top',
    )
    ax_l.set(
        xscale='log',
        yscale='log',
        xlim=(1.8e-5, 0.45),
        ylim=(1e-26, 2e-2),
        xticks=[1e-4, 1e-3, 1e-2, 1e-1],
        yticks=[1e-24, 1e-20, 1e-16, 1e-12, 1e-8, 1e-4],
        xlabel='Step  $h$',
        ylabel='Absolute error at $t = 2$',
    )
    ax_l.minorticks_off()
    legend(ax_l, cols=2)

    s = np.linspace(0.0, 4.0, 401)
    ex_s = -np.expm1(-s)
    se_s = ex_s / np.sqrt(4096.0)
    ax_r.fill_between(
        s,
        ex_s - 2.0 * se_s,
        ex_s + 2.0 * se_s,
        facecolor=hs.SAND,
        edgecolor=hs.MIST,
        lw=0.6,
        alpha=0.95,
        label=r'$\pm 2\,\mathrm{SE}$',
    )
    ax_r.plot(s, ex_s, color=hs.NAVY, lw=1.35, label=r'Exact $1 - e^{-t}$')
    ax_r.plot(
        t,
        ms,
        'o',
        mec=hs.WINE,
        mfc='white',
        ms=3.8,
        mew=1.0,
        label=r'Ensemble ($h = 0.25$)',
    )
    ax_r.set(
        xlim=(-0.12, 4.15),
        ylim=(-0.03, 1.09),
        xticks=[0, 1, 2, 3, 4],
        yticks=[0.0, 0.25, 0.5, 0.75, 1.0],
        xlabel='Time  $t$',
        ylabel=r'Mean square  $\langle |u(t)|^2 \rangle$',
    )
    ax_r.minorticks_off()
    legend(ax_r, cols=2)

    issues = hs.check_overlaps(fig)
    assert not issues, f'Overlap check failed: {issues}'
    save(
        fig,
        'tut_stochastic_precision',
        'Left panel, ETDRK54 absolute error at time two versus step size on the forced cubic mode in Float32, Float64 and Double64, showing rounding plateaus near 1e-6 and 1e-15 while Double64 falls at fifth order past 1e-24. Right panel, ensemble mean square of 4,096 linear realizations under WhiteNoise at step 0.25 against the exact curve 1 - exp(-t) with two-standard-error shading.',
    )


build_figure()
