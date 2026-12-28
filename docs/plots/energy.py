# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
fig, axes = plt.subplots(1,2,figsize=(hs.WIDTH,2.4),gridspec_kw={'wspace':.35})
data = rows('energy')
for i,(ax,m) in enumerate(zip(axes,['LawsonRK4()', 'Relaxation(LawsonRK4())'])):
    t, drift = np.array([(t,e) for name,t,e in data if name==m],float).T
    ax.plot(t,drift,color=hs.SERIES[i],lw=.8,ls=hs.DASHES[i])
    ax.set(title=m, xlabel='Time  $t$', xticks=[0,500,1000])
    ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0),useMathText=True)
    ax.title.set_position((0,1.10))
axes[0].set_ylabel('Energy change')
save(fig,'energy','The pendulum loses energy steadily. Relaxation holds the change near machine precision on a much smaller scale.')
