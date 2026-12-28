# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import math
from style import *
import comparison as bench

from quantities import measured

titles = dict(soliton='NLS soliton', bound_state='NLS bound state', breather='NLS breather',
              turbulence='Undamped sea', damped_turbulence='Damped sea', cnoidal='KdV train',
              steady_train='Steady KdV train', overtaking='Overtaking KdV waves', serre_solitary='Serre solitary wave',
              serre_cnoidal='Serre train', viscous_bore='Viscous front', carried_bore='Carried front',
              falling_film='Falling film', disturbed_train='Disturbed KdV train',
              focusing_sea='Focusing sea', defocusing_sea='Defocusing sea')
data = {w:bench.runs(w) for w in bench.calls}
fixed = 'ClassicalRK4()'
reference = bench.specialist[fixed]
bill = dict(header=['Wave','Points',bench.codes['ETD'],bench.codes['DP'],bench.codes['G1'],fixed],
            digits=[0]*6,rows=[])
points = {}
for wave, records in data.items():
    points[wave] = bench.method_series(records,fixed)
    bench.verify(points[wave],reference[wave])
    row = [titles[wave],int(records[0]['points'])]
    for code in ('ETD','DP','G1'):
        trials = bench.series(records,code)
        bench.verify(trials,bench.calls[wave][code])
        cost = bench.estimate(trials)
        row.append(round(cost) if cost else '–')
    cost = bench.estimate(points[wave])
    row.append(round(cost) if cost else '–')
    bill['rows'].append(row)

methods = [bench.codes['ETD'],bench.codes['K'],'HochbruckOstermann4()',bench.codes['DP'],bench.codes['G1']]
stiff = dict(header=['Wave',*methods],digits=[0]+[1]*len(methods),rows=[])
for w in ('damped_turbulence','viscous_bore','carried_bore','falling_film'):
    row = [titles[w]]
    for method in methods:
        trials = bench.method_series(data[w],method)
        first, last = (bench.estimate(trials,goal) for goal in (1e-6,1e-9))
        row.append(round(last/first,1) if first and last else '–')
    stiff['rows'].append(row)
web_stiff = dict(stiff,header=['Wave','ETDRK43','Krogstad43','HochbruckOstermann4','LawsonDP54','Generalized (1)'])

durations = {w:(int(n),float(t)) for w,n,t in rows('durations')}
assert all(durations[w][0] == int(d[0]['points']) for w,d in data.items())

faith_limits = (1e-8,1e-3)
def ratios(trials,code):
    subset = [r for r in trials if r['method']==bench.codes[code] and faith_limits[0]<=float(r['setting'])<=faith_limits[1]]
    assert all(not r['failure'] for r in subset)
    return [float(r['error'])/float(r['setting']) for r in subset]

def span(values):
    return measured(min(values))+' to '+measured(max(values)) if values else '–'

def faith_table(sweeps):
    table = dict(header=['Wave','ETDRK43()','LawsonDP54()'],digits=[0]*3,rows=[])
    for name, trials in sweeps:
        table['rows'].append([name,span(ratios(trials,'ETD')),span(ratios(trials,'DP'))])
    return table

faith = faith_table((titles[w],d) for w,d in data.items())
faith_most = measured(max(v for w,d in data.items() if w!='disturbed_train' for v in ratios(d,'ETD')))
faith_train = span(ratios(data['disturbed_train'],'ETD'))
# By how much the quotient varies on one wave, at most.
def spread(code):
    return max(max(v)/min(v) for v in (ratios(d,code) for d in data.values()) if v)
# By how much a tolerance ten times smaller divides the error of the default.
def tightening(trials):
    error = {round(4*math.log10(float(r['setting']))):float(r['error']) for r in trials
             if r['method']==bench.codes['ETD'] and faith_limits[0]*.99<=float(r['setting'])<=faith_limits[1]*1.01}
    return [e/error[j-4] for j,e in error.items() if j-4 in error]
tight = [q for d in data.values() for q in tightening(d)]
faith_grids = faith_table((f'{titles[w]} ({n})',bench.runs(w,n))
                          for w,n in [('cnoidal',n) for n in bench.grids]+[('carried_bore',1153),
                                    ('disturbed_train',129),('disturbed_train',257)])

panels = ['breather','turbulence','serre_solitary','cnoidal','falling_film']
fig, axes = plt.subplots(3,2,figsize=(hs.WIDTH,6.35),sharey=True,
                         gridspec_kw={'hspace':.028,'wspace':.02})
for ax,w in zip(axes.flat,panels):
    ax.set(xscale='log',yscale='log',title=titles[w])
    ax.axhline(bench.target,color=hs.SLATE,lw=.85,ls=':')
    for i,(code,label) in enumerate(bench.labels.items()):
        trials = bench.series(data[w],code)
        bench.verify(trials,bench.calls[w][code])
        x,y = zip(*trials)
        # Stagger symbols where several methods have nearly equal costs.
        spacing = 2 if i<2 else 4
        first = next(j for j,e in enumerate(y) if 0<e<=1)
        curve(ax,i,x,[e if 0<e<=1 else np.nan for e in y],label,
              every=(first+i%spacing,spacing))
    if any(0<e<1 for _,e in points[w]):
        x,y = zip(*points[w])
        ax.plot(x,[e if 0<e<1 else np.nan for e in y],label='ClassicalRK4',
                color=hs.INK,ls=(0,(6,2,1,2,1,2)),lw=1.2,marker='x',ms=4.5)
    ax.minorticks_off()
handles, labels = axes[0,0].get_legend_handles_labels()
axes[2,1].axis('off')
axes[2,1].legend(handles,labels,loc='center',labelspacing=.35,borderpad=0)
fig.supylabel('Final relative error',fontsize=10.5)
fig.supxlabel('Nonlinear evaluations',fontsize=10.5)
save(fig,'work','Final error against nonlinear calls for five waves. Lines follow tighter tolerances or decreasing fixed steps. Classical RK4 broke down or exceeded the budget on the KdV train.')
