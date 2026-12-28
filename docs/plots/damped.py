# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

runs = {'walls': {}, 'periodic': {}}
for case, method, step, error in rows('damped'):
    runs[case].setdefault(method, []).append((float(step), float(error)))

fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.15), sharey=True, gridspec_kw={'wspace': .13})
for ax, (case, series), title in zip(axes, runs.items(), ['(a) Fixed ends', '(b) Periodic wave']):
    for i, (method, points) in enumerate(series.items()):
        h, error = np.array(points).T
        assert np.array_equal(h, 2.**-np.arange(3, 11)) and np.all(error > 0)
        slope = np.log2(error[-2] / error[-1])
        name = {'GeneralizedLawson(LawsonDP54(), 1)': 'Generalized (1)'}.get(method, method.removesuffix('()'))
        curve(ax, i, h, error, f'{name}   {slope:.2f}', every=(i % 2, 2))
    ax.set(xscale='log', yscale='log', xlabel='Step  $h$', title=title)
    ax.set_xticks([1/1024, 1/128, 1/16], ['1/1024', '1/128', '1/16'])
    ax.set_yticks(10.**np.arange(-14, 1, 2))
    ax.minorticks_off()
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.15), borderaxespad=0)
axes[0].set_ylabel('Maximum error at $t=1$')
save(fig, 'damped', 'Maximum errors at time one for the heat equation with fixed ends and a periodic wave. '
     'The keys give slopes on the last halving from 1/512 to 1/1024. With fixed ends ETDRK4 gives '
     'a slope near three and the two plain Lawson methods give slopes just above one.')
