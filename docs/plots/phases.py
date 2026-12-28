# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
from matplotlib.lines import Line2D
from matplotlib import patheffects as pe

x, y, rk, etd = values('phases')
j, train_x, train_y = values('harmonics')
dim = len(np.unique(x))
assert np.array_equal(x.reshape(dim,dim),y.reshape(dim,dim).T)
sea_x = np.linspace(-1.3,1.3,10)
sea_y = sea_x + np.array([.01,-.016,.008,-.012,.017,-.01,.006,-.012,.015,-.009])
assert np.max(np.abs(sea_y-sea_x))<=.03

fig, axes = plt.subplots(1,2,figsize=(hs.WIDTH,3.35),sharey=True,layout='none',
    gridspec_kw={'wspace':.10, 'left':.10, 'right':.93, 'top':.92, 'bottom':.215})
edge = 1.5 + 1.5/(dim-1)
for ax, errors, name in zip(axes,[rk,etd],['LawsonRK4()', 'ETDRK4()']):
    z = np.log10(np.maximum(errors.reshape(dim,dim),1e-8))
    image = ax.imshow(z,origin='lower',extent=(-edge,edge,-edge,edge),interpolation='nearest',
                      vmin=-8,vmax=0,cmap=hs.DENSITY_COLORMAP)
    ax.set(title=name,xlim=(-1.5,1.5),ylim=(-1.5,1.5),xticks=[-1,0,1],yticks=[-1,0,1])
    for xx, yy, mark, ink, sizes in [(train_x, train_y,'o',hs.WINE,[1.5,5.5,4,5.5,5.5,5.5]),
                                      (sea_x, sea_y,'s',hs.OCHRE,[5]*10)]:
        ax.scatter(xx,yy,marker=mark,s=np.square(sizes),facecolor='none',edgecolor=ink,lw=.88,
                   path_effects=[pe.withStroke(linewidth=1.6,foreground='white')])
fig.text(.48,.105,r'Turns of the wave in a step  $\omega h/(2\pi)$',ha='center')
axes[0].set_ylabel(r'Turns of the force in a step  $\nu h/(2\pi)$')
bar = fig.colorbar(image,ax=axes,pad=.04,fraction=.045,shrink=.86,aspect=15,
                   label=r'$\log_{10}$ (error / $h$)',ticks=[-8,-6,-4,-2,0])
key = [Line2D([],[],marker=shape,ms=6,mfc='none',color=color,ls='none',label=label)
       for shape,color,label in [('o',hs.WINE,'Travelling train'),('s',hs.OCHRE,'Sea (schematic)')]]
fig.legend(handles=key,ncol=2,loc='upper center',bbox_to_anchor=(.48,.091),handletextpad=.15)
save(fig,'phases','The pale band of small error follows the diagonal for LawsonRK4 and the horizontal axis for ETDRK4. Circles mark six train harmonics. The ten squares illustrate a sea of nearly free waves.')
