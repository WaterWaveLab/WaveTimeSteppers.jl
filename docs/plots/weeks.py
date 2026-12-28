# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

# How long does a disturbance of the travelling train grow when the default chooses the steps?
rtol, time, _, _, _, upper, calls = values('weeks')
rate = {float(r[1]): float(r[4]) for r in rows('usual') if r[0] == 'ETDRK43()'}
fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.9))
a.set(yscale='log', xlabel='Time  $t$', ylabel='Change of harmonics 6 to 32', ylim=(1e-10, 1e-4))
b.set(xlabel='Time  $t$', ylabel='Calls / calls at the start', ylim=(.95, 1.35))
kept, growth, more, after, would = {}, {}, {}, {}, {}
for i, tol in enumerate((1e-4, 1e-6)):
    t, u, spent = time[rtol == tol], upper[rtol == tol], np.diff(calls[rtol == tol], prepend=0)
    width = t[0]
    assert np.allclose(np.diff(t), width)
    # The step is constant as long as every window costs the same. The disturbance has grown freely at the end of this time.
    last = np.flatnonzero(abs(spent / spent[0] - 1) > .001)[0] - 1
    free = slice(last - round(2048 / width), last + 1)
    kept[tol], growth[tol] = t[last], np.polyfit(t[free], np.log(u[free]), 1)[0]
    style = dict(hs.series(i), marker='none')
    a.plot(t, u, lw=1.35, label=f'Tolerance $10^{{{round(np.log10(tol))}}}$', **style)
    line = np.array([t[last] - 4096, t[last] + 1024])
    a.plot(line, np.exp(np.mean(np.log(u[free]) - rate[tol] * t[free]) + rate[tol] * line), color=hs.SLATE, lw=.8)
    b.stairs(spent / spent[0], np.append(0, t), baseline=None, lw=1.35, color=style['color'], ls=style['linestyle'])
    more[tol] = 100 * (max(spent) / spent[0] - 1)
    # Afterwards the largest change rises a little more, far less than the earlier rate would have made it.
    after[tol], would[tol] = 100 * (u[-1] / u[last] - 1), np.exp(growth[tol] * (t[-1] - t[last]))
    assert after[tol] < 50 and would[tol] > 5000
for ax in (a, b):
    ax.set(xlim=(0, 16800), xticks=[0, 4000, 8000, 12000, 16000])
    ax.set_xticklabels(['0', '4000', '8000', '12,000', '16,000'])
a.minorticks_off()
handles, labels = a.get_legend_handles_labels()
fig.legend(handles, labels, loc='outside upper center', ncol=2)
save(fig, 'weeks', 'The high harmonics of the travelling train grow at the predicted rate as long as the step is constant. When the step begins to vary they almost stop growing.')
