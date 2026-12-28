# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

# Which harmonic of the travelling train sets the step, and how long is this step?
runs = {}
for method, rtol, time, steps, shortest, longest, harmonic, *_ in rows('control'):
    runs.setdefault((method.removesuffix('()'), float(rtol)), []).append(
        (float(time), int(steps), float(shortest), float(longest), int(harmonic)))
# The longest mean step of a run divided by its shortest one. All windows have the same length.
fall = {key: max(r[1] for r in run) / min(r[1] for r in run) for key, run in runs.items()}

fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.9))
a.set(yscale='log', xlabel='Time  $t$', ylabel='Mean step  $h$', xlim=(0, 2100), ylim=(3e-4, .012))
b.set(xlabel='Time  $t$', ylabel='Harmonic that sets the step', xlim=(0, 2100), ylim=(0, 18.5))
for i, (method, rtol) in enumerate([('ETDRK43', 1e-4), ('ETDRK43', 1e-6), ('Krogstad43', 1e-4), ('Krogstad43', 1e-6)]):
    time, steps, _, _, harmonic = np.array(runs[method, rtol]).T
    width = time[0]
    style = dict(hs.series(i), marker='none')
    label = f'{method}, $10^{{{round(np.log10(rtol))}}}$'
    a.plot(time - width/2, width/steps, lw=1.35, label=label, **style)
    b.stairs(harmonic, np.append(0, time), baseline=None, lw=1.35, color=style['color'], ls=style['linestyle'])
a.minorticks_off()
a.set_yticks([.0003, .001, .003, .01], ['0.0003', '0.001', '0.003', '0.01'])
b.set_yticks([0, 4, 8, 12, 16])
handles, labels = a.get_legend_handles_labels()
fig.legend(handles, labels, loc='outside upper center', ncol=2)
save(fig, 'control', f'With ETDRK43 the fourth harmonic of the travelling train sets a constant step. With Krogstad43 harmonics of higher and higher number set it, and the step becomes up to {max(fall.values()):.0f} times shorter.')
