# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

turns, old, new = values('estimate')
assert np.array_equal(turns[old==0],[4,8,12]) and (new>0).all()
assert min(old[turns<=1].min(),new[turns<=1].min())>.70
one = new[turns==1].item()
four = new[turns==4].item()
fig, ax = plt.subplots(figsize=(hs.WIDTH,3.35))
ax.axvspan(1,12,facecolor=hs.SAND,alpha=.68,lw=0)
ax.axvline(1,color=hs.SLATE,lw=.9,ls=':')
ax.text(6.5,1.14,'watched by a warning',ha='center',color=hs.INK,fontsize=11)
for i,(series, label) in enumerate([(old,'$c = 3/4$'), (new,r'$c = (1 + \sqrt{5})/4$')]):
    style = hs.series(i)
    ax.plot(turns,series,label=label,**style,lw=1.4,ms=4,markevery=slice(399,None,400))
    ax.plot(turns[399::400],series[399::400],**dict(style,linestyle='none'),ms=4,clip_on=False)
ax.set(xlim=(0,12),ylim=(0,1.4),xticks=range(13),yticks=[0,.2,.4,.6,.8,1,1.2,1.4],
       ylabel='Estimated error / step error',xlabel=r'Turns per step  $\omega h/(2\pi)$')
ax.minorticks_off()
legend(ax,2)
save(fig,'estimate','Both estimates see over seventy per cent of the error up to one turn. At high frequencies the share decays. Beyond one turn the library checks for a missed change and may warn.')
