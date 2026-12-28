# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
from quantities import measured

# How does the error of a disturbed train grow, and what does an error at a late time cost?
runs = {}
for points, method, rtol, time, calls, error in rows('disturbed'):
    runs.setdefault((int(points), method.removesuffix('()'), float(rtol)), {})[int(float(time))] = (int(calls), float(error))
late = max(t for (n, _, _), r in runs.items() if n == 129 for t in r)

fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.0), sharey=True)
a.set(xscale='log', yscale='log', xlabel='Time  $t$', ylabel='Relative error', xlim=(.8, 2200), ylim=(1e-10, .1))
for method, rtol, i in [('ETDRK43', 1e-6, 0), ('ETDRK43', 1e-8, 0), ('LawsonDP54', 1e-6, 1), ('LawsonDP54', 1e-8, 1)]:
    run = runs[65, method, rtol]
    curve(a, i, list(run), [e for _, e in run.values()], method if rtol == 1e-6 else None)
    t, (_, e) = max(run.items())
    a.annotate(f'$10^{{{round(np.log10(rtol))}}}$', (t, e), xytext=(7, 0), textcoords='offset points', va='center',
               color=hs.series(i)['color'])
b.set(xscale='log', xlabel=f'Calls to $N\\,$ up to $t = {late}$', xlim=(3e5, 1.7e7))
even = {}
for n in (65, 129):
    for i, method in enumerate(('ETDRK43', 'LawsonDP54')):
        x, y = np.array(sorted(r[late] for (m, name, _), r in runs.items() if (m, name) == (n, method))).T
        order = np.argsort(y)
        style = hs.series(i)
        b.plot(x[order], y[order], color=style['color'], ls=style['linestyle'], lw=1.35, marker=style['marker'] if n == 65 else 'x',
               ms=4.3, mfc='white', mew=1, label=None)
    # The error of the default for as many calls as the Lawson method makes.
    price = np.median([r[late][0] for (m, name, _), r in runs.items() if (m, name) == (n, 'LawsonDP54')])
    x, y = np.array(sorted(r[late] for (m, name, _), r in runs.items() if (m, name) == (n, 'ETDRK43'))).T
    even[n] = float(np.exp(np.interp(np.log(price), np.log(x), np.log(y))))
a.minorticks_off()
b.minorticks_off()
a.set_xticks([1, 10, 100], ['1', '10', '100'])
for text, xy, side in [('65 points', (1e6, 2e-6), 'right'), ('129 points', (5.2e6, 8e-9), 'left')]:
    b.annotate(text, xy, ha=side, va='center', color=hs.series(1)['color'])
b.set_xticks([1e6, 1e7], ['1 million', '10 million'])
handles, labels = a.get_legend_handles_labels()
fig.legend(handles, labels, loc='outside upper center', ncol=2)
save(fig, 'disturbed', 'On a disturbed train the error of ETDRK43 grows in proportion to time, while that of LawsonDP54 stays near its tolerance for about a hundred time units. Its cost depends on the grid and hardly on the tolerance.')
