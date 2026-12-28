# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
from matplotlib.lines import Line2D
from comparison import table

points, angle, h, rk, dp, etd = values("growth")
theta, a, b = values("growth_formula")
n, forecast = values('growth_cost')
headers, data = table('[65 points](time_steppers_cnoidal_65.csv)')
counts = {row[0]:np.array(row[1:],float) for row in data}
assert [int(x.split()[0].strip('[')) for x in headers[1:]] == list(n)
fig,(left,right) = plt.subplots(1,2,figsize=(hs.WIDTH,3),layout='none',
    gridspec_kw={'width_ratios':[1.7,1],'wspace':.46, 'left':.1, 'right':.97, 'top':.92, 'bottom':.18})
colors = [hs.NAVY,hs.WINE,hs.TEAL]
shapes = ['o','s','^']
left.set(yscale='log',xlim=(0,20),ylim=(.001,100),xticks=range(0,21,5),
         xlabel=r'Angle of the last harmonic, $θ = 3hκk_{\mathrm{max}}^2$ (rad)', ylabel='Growth rate per unit time')
left.set_title('(a)  Disturbance growth')
left.minorticks_off()
left.axhline(.2,ls=':',color=hs.SLATE,lw=.9)
left.plot(theta,a,color=colors[0],lw=1.2)
left.plot(theta,b,color=colors[1],lw=1.35,ls='--')
for count,shape in zip([33,65,97],shapes):
    for rates,color in zip([rk,dp,etd],colors):
        use = (points==count)&(rates>=.001)
        left.plot(angle[use],rates[use],marker=shape,ms=3.1,mfc='white',mew=.85,
                  ls='none',color=color,clip_on=False)
right.set(xscale='log',yscale='log',xlim=(57,295),ylim=(2.5e3,1.3e6),
          xlabel='Grid points', ylabel='Evaluations of $N$')
right.set_title('(b)  Work to time 5')
right.set_xticks(n,labels=[str(int(q)) for q in n])
right.set_yticks([1e4,1e5,1e6])
right.minorticks_off()
right.plot(n,forecast,'--',color=hs.WINE,lw=1.35)
for name,shape,color in [('LawsonDP54()','o',hs.WINE),('ETDRK43()','s',hs.TEAL)]:
    right.plot(n,counts[name],marker=shape,ms=5,mfc='white',mew=1.2,color=color,ls='none')
def key(label,color,style='none',symbol=''):
    return Line2D([],[],label=label,color=color,ls=style,marker=symbol,ms=4.2,mfc='white',lw=1.25)
left.legend(handles=[key('LawsonRK4',hs.NAVY,'-'),key('LawsonDP54',hs.WINE,'--'),
    key('ETDRK4',hs.TEAL,symbol='o'),key('Rate  1/5',hs.SLATE,':')],
    loc='upper center',bbox_to_anchor=(.48,-.195),ncol=2,columnspacing=.7,handlelength=1.5,handletextpad=.35)
fig.legend(handles=[key(str(k)+' points',hs.SLATE,symbol=m) for k,m in zip([33,65,97],shapes)],
    loc='upper center',bbox_to_anchor=(.325,-.095),ncol=3,columnspacing=.55,handlelength=.75,handletextpad=.2)
right.legend(handles=[key('Prediction',hs.WINE,'--'),key('LawsonDP54',hs.WINE,symbol='o'),
    key('ETDRK43',hs.TEAL,symbol='s')],loc='upper center',bbox_to_anchor=(.5,-.195),
    handlelength=1.5,handletextpad=.35)
save(fig,'growth','Growth rises at nearly the same angle of the last harmonic on three grids. Each line gives the largest predicted rate among the harmonics on 65 points, counting the nearest neighbours on either side. Rates below 0.001 are outside the panel. The predicted LawsonDP54 cost follows the measured increase while ETDRK43 takes about 4363 calls on each grid.')
