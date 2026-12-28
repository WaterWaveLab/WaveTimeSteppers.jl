# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
import comparison as bench
import work
from quantities import measured
from statistics import geometric_mean, median

# Does the phase ratio tell which family of methods costs less? The sixteen waves of the comparison, twelve other runs and
# twelve trains, the last two groups on two grids. The bound for a wave of the KdV type: a derivative in the force, a
# frequency that grows at least like k², and no damping.
goals = (1e-3, 1e-6, 1e-9)
kdv_type = {'cnoidal', 'steady_train', 'disturbed_train', 'overtaking', 'mkdv', 'bo', 'kawahara', 'derivative'}
is_kdv = lambda name: name in kdv_type or name.startswith('train_')
codes = ('DP', 'G1', 'ETD')

phase = {}
for wave, _, ratio in rows('ratio'):
    phase.setdefault(wave, []).append(float(ratio))
phase = {wave: median(r) for wave, r in phase.items()}

costs = {}                                   # (wave, points, times finer) -> phase ratio, {code: calls at the three goals}
for wave, records in work.data.items():
    costs[wave, int(records[0]['points']), 1] = (phase[wave], {c: [bench.estimate(bench.series(records, c), e) for e in goals] for c in codes})
finer = {('disturbed_train', 129): 65}
for (wave, n), coarse in finer.items():
    records = bench.runs(wave, n)
    costs[wave, coarse, 2] = (phase[wave], {c: [bench.estimate(bench.series(records, c), e) for e in goals] for c in codes})
for wave, points, scale, ratio, _, method, *calls in rows('others'):
    # A grid twice as fine for K harmonics has 4K + 1 points.
    n = int(points) if scale == '1' else (int(points)+1)//2
    code = next(c for c in codes if bench.codes[c] == method)
    costs.setdefault((wave, n, int(scale)), (float(ratio), {}))[1][code] = [float(c) if c else None for c in calls]

def quotient(case, code, j):
    calls = costs[case][1]
    return calls[code][j]/calls['ETD'][j]

fig, axes = plt.subplots(1, 3, figsize=(hs.WIDTH, 3.0), sharey=True, sharex=True, gridspec_kw={'wspace': .06})
groups = [(False, 'Other waves', 0), (True, 'Waves of the KdV type', 1)]
for j, (ax, goal) in enumerate(zip(axes, goals)):
    ax.set(xscale='log', yscale='log', xlim=(.014, 700), ylim=(.013, 90), title=f'Error $10^{{{round(np.log10(goal))}}}$')
    ax.axhline(1, color=hs.SLATE, lw=.85, ls=':')
    ax.axvline(1, color=hs.MIST, lw=.85)
    for typed, label, i in groups:
        style = hs.series(i)
        cases = [c for c in costs if is_kdv(c[0]) == typed and c[2] == 1 and costs[c][0] < 1e3]
        x = [costs[c][0] for c in cases]
        y = [quotient(c, 'G1', j) for c in cases]
        ax.plot(x, y, ls='none', marker=style['marker'], ms=4.3, mfc='white', mec=style['color'], mew=1, label=label, zorder=3)
        for c, a, b in zip(cases, x, y):
            other = (c[0], c[1], 2)
            if other in costs and abs(np.log(quotient(other, 'G1', j)/b)) > .05:
                b2 = quotient(other, 'G1', j)
                ax.plot([a, a], [b, b2], color=style['color'], lw=.7, zorder=2)
                ax.plot([a], [b2], ls='none', marker='_', ms=5, color=style['color'], mew=1.1, zorder=2)
    ax.minorticks_off()
    ax.set_xticks([.1, 1, 10, 100], ['0.1', '1', '10', '100'])
    ax.set_yticks([.1, 1, 10], ['0.1', '1', '10'])
axes[1].set_xlabel('Phase ratio  $R$')
axes[0].set_ylabel('Calls of the Lawson method / default')
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='outside upper center', ncol=2)
save(fig, 'ratio', 'Calls of the generalized Lawson method divided by those of ETDRK43 against the phase ratio, for errors of 1e-3, 1e-6 and 1e-9. Below a ratio of one the Lawson method is always cheaper.')

# One row for each wave of the comparison, in the order of the phase ratio.
waves = dict(header=['Wave', 'R', 'LawsonDP54()', 'GeneralizedLawson(LawsonDP54(), 1)', 'ETDRK43()', 'ClassicalRK4()'], digits=[0]*6, rows=[])
bill = {r[0]: r for r in work.bill['rows']}
for wave in sorted(work.data, key=phase.get):
    _, _, etd, dp, g1, classical = bill[work.titles[wave]]
    waves['rows'].append([work.titles[wave], measured(phase[wave]) if phase[wave] < 1e6 else '∞', dp, g1, etd, classical])

web_waves = dict(waves, header=['Wave', 'R', 'LawsonDP54', 'Generalized (1)', 'ETDRK43', 'ClassicalRK4'])

def share(select, scale, j, code='G1'):
    q = [quotient(c, code, j) for c in costs if c[2] == scale and select(c[0], costs[c][0])]
    return sum(v < 1 for v in q), len(q), min(q), max(q), geometric_mean(q)

low = lambda name, r: r < 1
kdv = lambda name, r: r >= 1 and is_kdv(name)
other = lambda name, r: r >= 1 and not is_kdv(name)

# The statements of the text about the rule.
every_low = [share(low, scale, j) for scale in (1, 2) for j in range(3)]
assert all(won == all_cases for won, all_cases, *_ in every_low)
assert all(share(other, 1, j)[:2] == (n, n) for j in (1, 2) for n in [share(other, 1, j)[1]])
assert all(share(kdv, scale, 0)[0] == 0 for scale in (1, 2))
assert share(kdv, 1, 2)[0] >= share(kdv, 1, 2)[1] - 3 and share(kdv, 2, 2)[0] >= share(kdv, 2, 2)[1] - 1
def of(select, scale, j):
    won, cases, *_ = share(select, scale, j)
    return f'{won} of {cases}'
low_gain = (1/max(row[3] for row in every_low), 1/min(row[2] for row in every_low))
rest = next(quotient(c, 'G1', 1) for c in costs if c[0] == 'steady_train')
wave_count = len({c[0] for c in costs})

# The waves beyond the sixteen. The last three columns hold the grid twice as fine.
names = dict(mkdv='Modified KdV', bo='Benjamin–Ono', kawahara='Kawahara', rlw='Regularised long waves', derivative='Derivative NLS',
             quintic='Quintic NLS', tail='Quintic NLS with a short wave', cgl='Ginzburg–Landau', allen='Allen–Cahn to time 8',
             allen12='Allen–Cahn to time 12', kg='Klein–Gordon, moving', kg_rest='Klein–Gordon, from rest')
others = dict(header=['Wave', 'R', *('10⁻³', '10⁻⁶', '10⁻⁹')*2], digits=[0]*8, rows=[])
listed = {c[0]: costs[c][0] for c in costs if c[0] not in work.data}
for wave in sorted(listed, key=listed.get):
    title = names.get(wave) or 'KdV train, speed {1}, q = {2}'.format(*wave.split('_'))
    cases = sorted((c for c in costs if c[0] == wave), key=lambda c: c[2])
    assert [c[2] for c in cases] == [1, 2]
    others['rows'].append([title, measured(listed[wave]), *(measured(quotient(c, 'G1', j)) for c in cases for j in range(3))])
# Below the ratio one the plain Lawson method costs nearly the same on these waves, in per cent.
plain_within = 100*max(abs(quotient(c, 'DP', j)/quotient(c, 'G1', j) - 1) for c in costs if c[0] in listed and listed[c[0]] < 1 for j in range(3))

if __name__ == '__main__':
    print(wave_count, 'waves', low_gain, rest, of(kdv, 1, 1), of(kdv, 2, 1), of(kdv, 1, 2), of(kdv, 2, 2))
    print(len(costs), 'cases')
    for title, select in (('low', low), ('kdv', kdv), ('other', other)):
        for scale in (1, 2):
            for j, goal in enumerate(goals):
                print(title, 'grid', scale, goal, ['%.3g' % v for v in share(select, scale, j)], 'DP', ['%.3g' % v for v in share(select, scale, j, 'DP')])
    for r in waves['rows']: print(r)
