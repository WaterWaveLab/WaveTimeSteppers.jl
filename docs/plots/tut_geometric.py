# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import curve, hs, legend, np, plt, rows, save


def draw():
    data = {'kepler': {}, 'allen_cahn': {}}
    for panel, method, time, value, _ in rows('tut_geometric'):
        data[panel].setdefault(method, []).append((float(time), float(value)))

    fig, (orbit, flow) = plt.subplots(
        1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained'
    )
    orbits = [
        ('ClassicalRK4', 'RK4'),
        ('StormerVerlet', 'Verlet'),
        ('Yoshida4', 'Yoshida 4'),
        ('BlanesMoan6', 'BM 6'),
        ('GaussLegendreRK(2)', 'Gauss (2)'),
    ]
    for i, (method, label) in enumerate(orbits):
        period, peak = np.array(data['kepler'][method]).T
        curve(orbit, i, period, peak, label, every=((0, 11, 7, 15, 4)[i], 20))
    orbit.set(
        yscale='log', xlim=(-2, 103), ylim=(5e-7, 0.5),
        xticks=[0, 25, 50, 75, 100], yticks=[1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1],
        xlabel='Kepler periods', ylabel='Peak relative error in $H$',
    )
    orbit.minorticks_off()
    legend(orbit, 2)

    flows = [
        ('SAVCN', 'SAV'),
        ('RelaxedSAV', 'Relaxed SAV'),
        ('IEQCN', 'IEQ'),
        ('AverageVectorField', 'AVF'),
    ]
    for i, (method, label) in enumerate(flows):
        time, energy = np.array(data['allen_cahn'][method]).T
        curve(flow, i, time, energy, label, every=(i, 4))
    flow.set(
        yscale='log', xlim=(-0.2, 8.2), ylim=(1e-10, 20),
        xticks=[0, 2, 4, 6, 8], yticks=[1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1],
        xlabel='Allen-Cahn time $t$', ylabel='Original energy $E(u)$',
    )
    flow.minorticks_off()
    legend(flow, 2)

    overlaps = hs.check_overlaps(fig)
    assert not overlaps, '; '.join(overlaps)
    save(
        fig, 'tut_geometric',
        'The peak relative energy error in each Kepler period grows for RK4 '
        'and stays bounded for Verlet, Yoshida 4, Blanes-Moan 6 and two-stage '
        'Gauss. The original Allen-Cahn energy falls at every step of length '
        '0.4 for SAV, relaxed SAV, IEQ and the average vector field method.',
    )


draw()
