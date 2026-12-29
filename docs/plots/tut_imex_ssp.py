# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import hs, np, plt, rows, curve, save


def draw():
    data = {}
    for panel, method, arg, value in rows('tut_imex_ssp'):
        data.setdefault((panel, method), []).append((float(arg), float(value)))

    fig, (left, right) = plt.subplots(
        1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained'
    )
    for key, label, colour, offset in (
        ('ARS222', 'ARS222', 3, 0), ('ARS443', 'ARS443', 1, 1),
        ('SBDF4', 'SBDF4', 2, 0), ('Laguerre4', 'Laguerre 4', 0, 0),
    ):
        h, err = np.array(data['error', key]).T
        curve(left, colour, h, err, label, every=(offset, 2))
    left.set(xscale='log', yscale='log', xlim=(1/310, 0.31), ylim=(5e-15, 0.35),
             xlabel='Step  $h$', ylabel='Error at $t=1$')
    left.set_xticks([1/256, 1/64, 1/16, 1/4], ['1/256', '1/64', '1/16', '1/4'])
    left.set_yticks([1e-14, 1e-11, 1e-8, 1e-5, 1e-2])
    left.minorticks_off()
    hs.panel(left, '(a) Stiff cosine balance')
    hs.legend_outside(left, ncol=2, columnspacing=1)

    # Expand the vertical scale near one to resolve the small damping of the defaults.
    right.set_yscale('function', functions=(
        lambda g: np.arcsinh((g - 1) / 1e-5),
        lambda s: 1 + 1e-5 * np.sinh(s),
    ))
    right.axhline(1, color=hs.SLATE, lw=0.95, ls=':', label='Unit gain')
    for key, label, colour, marks in (
        ('First3', r'First zero of $L_3$', 1, (50, 50)),
        ('Default3', 'Default 3', 2, (80, 40)),
        ('Default4', 'Default 4', 0, (50, 50)),
    ):
        y, gain = np.array(data['gain', key]).T
        curve(right, colour, y, gain, label, every=marks)
    right.set(xlim=(0, 0.265), ylim=(0.99967, 1.0038),
              xlabel=r'Angle  $y = \omega h$', ylabel=r'Gain  $|R_n(i y)|$')
    right.set_xticks([0, 0.1, 0.2, 0.25], ['0', '0.1', '0.2', '0.25'])
    right.set_yticks([0.9998, 0.99998, 1, 1.00002, 1.0002, 1.002],
                     ['0.9998', '0.99998', '1', '1.00002', '1.0002', '1.002'])
    right.minorticks_off()
    hs.panel(right, '(b) Free oscillation')
    hs.legend_outside(right, ncol=2, columnspacing=1)

    overlaps = hs.check_overlaps(fig)
    assert not overlaps, '\n'.join(overlaps)
    save(fig, 'tut_imex_ssp',
         'The left panel shows the error at time one for the stiff cosine balance. '
         'Laguerre 4 and SBDF4 converge faster here than ARS222 and ARS443. '
         'The right panel magnifies departures from unit gain with an inverse '
         'hyperbolic sine scale. The smallest zero of the degree-three Laguerre '
         'polynomial gives gain above one at angle 0.2. Both defaults stay at or below one.')


draw()
