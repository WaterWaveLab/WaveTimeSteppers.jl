# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
import comparison as bench

targets = (1e-3,1e-6,1e-9)
pays = dict(header=['Points','Method','10⁻³','10⁻⁶','10⁻⁹'],digits=[0]*5,rows=[])
fig, ax = plt.subplots(figsize=(hs.WIDTH,3.45))
ax.set(xscale='log',yscale='log',xlabel='Nonlinear evaluations',ylabel='Final relative error',
       xlim=(3000,1e6),ylim=(1e-11,.12))
ax.set_yticks([1e-2,1e-4,1e-6,1e-8,1e-10])
ax.minorticks_off()
for i,n in enumerate(bench.grids):
    # The main comparison can also supply the 65-point sweep.
    key = 'disturbed_train'
    separate = (bench.results/f'time_steppers_{key}_{n}.csv').exists()
    trials = bench.runs(key,None if n==65 and not separate else n)
    assert int(trials[0]['points']) == n
    for j,code in enumerate(('ETD','DP')):
        points = bench.series(trials,code)
        costs = [bench.estimate(points,e) for e in targets]
        if None in costs:
            raise ValueError(f'Complete the {bench.codes[code]} sweep on {n} points.')
        if j==0:                                # the texts say that the grid does not matter to it
            assert i==0 or all(abs(c/d-1)<1e-4 for c,d in zip(costs,first))
            first = costs if i==0 else first
        pays['rows'].append([n,bench.codes[code],*map(round,costs)])
        x,y = np.array(points).T
        style = hs.series(j)
        color = style['color']
        ax.plot(x,y,color=color,ls=style['linestyle'],lw=1.25,
                label=bench.labels[code] if i==0 else None)
        # Stagger the grid symbols on the coincident exponential curves.
        ax.plot(x,y,ls='none',marker=hs.series(i)['marker'],markevery=(i,3) if j==0 else 1,
                ms=4.3,mfc='white',mec=color,mew=1,zorder=3)
        if j==1:
            ax.annotate(f'{n} points',(x[len(x)//2],3e-11),xytext=(-9,0),textcoords='offset points',
                        ha='right',va='center',color=color)
legend(ax)
save(fig,'pays','On a disturbed KdV train the three ETDRK43 curves coincide. LawsonDP54 costs rise with the grid size and vary little with the error target. Circles, squares and diamonds indicate 65, 129 and 257 points.')
