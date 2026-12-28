# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import csv
from style import docs, hs, np, plt, save, curve, legend


def draw():
    bound_data = {}
    stiff_data = {}
    with (docs / 'data' / 'tut_phase.csv').open() as fh:
        next(fh)
        next(fh)
        for panel, method, param, evals, err in csv.reader(fh):
            if panel == 'bound':
                bound_data.setdefault(method, []).append((float(evals), float(err)))
            elif panel == 'stiff':
                stiff_data.setdefault(method, []).append((float(param), float(err)))

    fig, (ax_l, ax_r) = plt.subplots(
        1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained'
    )

    left_order = [
        ('ETDRK54', 'ETDRK54'),
        ('ETDRK43', 'ETDRK43'),
        ('GeneralizedLawson1', 'Gen. Lawson (1)'),
        ('LawsonDP54', 'LawsonDP54'),
    ]
    for i, (key, label) in enumerate(left_order):
        arr = np.array(bound_data[key])
        curve(ax_l, i, arr[:, 0], arr[:, 1], label)
    ax_l.set(
        xscale='log',
        yscale='log',
        xlim=(60, 1e5),
        ylim=(5e-15, 8e-2),
        xticks=[1e2, 1e3, 1e4, 1e5],
        yticks=[1e-14, 1e-11, 1e-8, 1e-5, 1e-2],
        xlabel='Evaluations of $N$',
        ylabel='Final relative error',
    )
    ax_l.minorticks_off()
    legend(ax_l, 2)

    right_order = [
        ('ETDRK54', 'ETDRK54'),
        ('ETDRK4', 'ETDRK4'),
        ('GeneralizedLawson1', 'Gen. Lawson (1)'),
        ('LawsonRK4', 'LawsonRK4'),
    ]
    for i, (key, label) in enumerate(right_order):
        arr = np.array(stiff_data[key])
        err = np.where(arr[:, 1] > 0, arr[:, 1], np.nan)
        curve(ax_r, i, arr[:, 0], err, label)
    ax_r.axvline(0.05, color=hs.SLATE, ls=':', lw=0.9, zorder=0)
    ax_r.set(
        xscale='log',
        yscale='log',
        xlim=(1.5e-3, 0.35),
        ylim=(5e-17, 60.0),
        xticks=[2e-3, 1e-2, 5e-2, 2e-1],
        xticklabels=['0.002', '0.01', '0.05', '0.2'],
        yticks=[1e-16, 1e-12, 1e-8, 1e-4, 1e0],
        xlabel='Step  $h$',
        ylabel='Error at $t = 1$',
    )
    ax_r.minorticks_off()
    legend(ax_r, 2)

    overlaps = hs.check_overlaps(fig)
    assert not overlaps, '; '.join(overlaps)
    save(
        fig,
        'tut_phase',
        'Left panel, final relative error against evaluations of N on a bound '
        'stiff-frequency mode with phase ratio 140.7, showing ETDRK54 ahead of '
        'ETDRK43, GeneralizedLawson(LawsonDP54(), 1), and LawsonDP54. Right '
        'panel, error at time one against equal step h on the stiff balance '
        'equation, contrasting LawsonRK4 breakdown against ETDRK4, ETDRK54, '
        'and GeneralizedLawson(LawsonDP54(), 1).',
    )


draw()
