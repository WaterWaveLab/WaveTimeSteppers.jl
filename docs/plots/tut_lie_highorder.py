# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import hs, np, plt, rows, save, curve, legend


def draw():
    series = {}
    for panel, key, x, y in rows('tut_lie_highorder'):
        series.setdefault((panel, key), []).append((float(x), float(y)))

    fig, (left, right) = plt.subplots(
        1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained'
    )
    methods = (
        ('ClassicalRK4', 'RK4'),
        ('RKMK4_exp', 'RKMK exp'),
        ('RKMK4_cayley', 'RKMK Cay'),
        ('StiefelRKMK4', 'Frame exp'),
        ('StiefelCayley', 'Frame Cay'),
    )
    for i, (key, label) in enumerate(methods):
        t, d = np.array(series['geometry', key]).T
        # Stagger the markers where four curves meet at roundoff.
        # All samples keep their measured abscissa and ordinate.
        assert np.all(d > 0)
        left.plot(t, d, label=label, **hs.series(i), linewidth=1.1,
                  markersize=3.7, markeredgewidth=0.9,
                  markevery=3 if i == 0 else (i-1, 4))
    left.set(xlim=(0, 1.04), ylim=(1e-17, 6e-8), yscale='log',
             xticks=[0, 0.25, 0.5, 0.75, 1],
             xticklabels=['0', '0.25', '0.5', '0.75', '1'],
             yticks=[1e-16, 1e-14, 1e-12, 1e-10, 1e-8],
             xlabel='Time  $t$', ylabel='Constraint defect')
    left.minorticks_off()
    legend(left, 2)

    for i, omega in enumerate(('1', '3')):
        k, change = np.array(series['parareal', omega]).T
        assert np.all(change > 0)
        curve(right, i, k, change, rf'$\omega = {omega}$')
    right.axhline(1e-14, color=hs.SLATE, linestyle=':', linewidth=1,
                  label='Tolerance', zorder=0)
    right.set(xlim=(0.8, 5.2), ylim=(4e-16, 2e-3), yscale='log',
              xticks=[1, 2, 3, 4, 5], yticks=[1e-15, 1e-12, 1e-9, 1e-6, 1e-3],
              xlabel='Parareal iteration  $k$', ylabel='Largest boundary change')
    right.minorticks_off()
    legend(right, 2)

    overlaps = hs.check_overlaps(fig)
    assert not overlaps, '; '.join(overlaps)
    save(fig, 'tut_lie_highorder',
         'At left, the orthogonality defect of classical RK4 grows to '
         '1.76 times ten to the minus eight. Both RKMK4 rotations and both '
         'Lagrangian frames stay below ten to the minus fourteen. At right, '
         'the maximum change at the boundaries of twelve pendulum intervals '
         'falls below that tolerance after three iterations for frequency one '
         'and five for frequency three.')


draw()
