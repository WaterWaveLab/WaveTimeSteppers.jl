# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
from quantities import measured, time_text

traces = rows('long') + rows('long_dp')
period = float(traces[0][1])
final = {}
fig, (a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,3.25),gridspec_kw={'wspace':.04})
a.set(xscale='log',yscale='log',xlabel='Time (periods)',ylabel='Relative error',
      xlim=(.8,1400),ylim=(1e-10,10))
for i,name in enumerate(('ETDRK43','Relaxation(ETDRK43)','LawsonDP54')):
    t, laps, error, shift, residual = np.array([r[1:] for r in traces if r[0]==name],float).T
    final[name] = (round(laps[-1]),error[-1],shift[-1],residual[-1])
    curve(a,i,laps,error,['ETDRK43','Relaxed','LawsonDP54'][i],every=list(range(0,len(laps)-1,3))+[len(laps)-1])
step, time, periods, peak, err = values('upper')
use = (step==max(step)) & (periods>=1)
curve(a,3,periods[use],err[use],'LawsonRK4',every=list(range(0,sum(use)-1,4))+[sum(use)-1])
for power, factor, label, offset in [(1,7e-10,'$t$',-13),(2,3.5e-7,'$t^2$',5)]:
    x = np.array([25.,450.])
    a.plot(x,factor*x**power,color=hs.SLATE,lw=.8)
    a.annotate(label,(100,factor*100**power),xytext=(0,offset),textcoords='offset points',
               ha='center',color=hs.SLATE)
a.minorticks_off()
a.set_xticks([1,10,100,1000],labels=['1','10','100','1000'])
a.set_yticks(10.**np.arange(-10,1,2))

b.set(yscale='log',xlabel='Time  $t$',ylabel='Largest upper harmonic',
      xlim=(-4,162),ylim=(1e-17,10),xticks=[0,40,80,120,160])
doomed = dict(header=['Step','Predicted','Measured','Error at 5','Breakdown'],
              digits=[0]*5,rows=[])
for i,(h,predicted,observed,error5,stop) in enumerate(rows('doomed')):
    rate = float(predicted)
    doomed['rows'].append([h,measured(rate,3),measured(observed,3),
                           measured(error5),time_text(stop) if stop else '–'])
    t, y = time[step==float(h)], peak[step==float(h)]
    fit = (y>1e-14) & (y<1e-9)
    # Fit the height alone in the same window used to measure the rate.
    intercept = np.mean(np.log(y[fit])-rate*t[fit])
    style = hs.series(i)
    b.plot(t,np.exp(intercept+rate*t),label=h,linewidth=1.15,
           markevery=[],**style)
    b.plot(t,y,**dict(style,linestyle='none'),markevery=(2,3,5,9)[i],markersize=3.1,markeredgewidth=.85)
b.minorticks_off()
b.set_yticks(10.**np.arange(-16,1,4))
for ax in (a,b):
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.03),ncol=2,borderaxespad=0,
              handlelength=1.65,handletextpad=.35,columnspacing=.8,fontsize=9)
save(fig,'long','Errors on a travelling KdV train over 1100 periods. For four LawsonRK4 steps, upper harmonics grow at the predicted exponential rates. Only the starting heights of the lines are fitted.')
