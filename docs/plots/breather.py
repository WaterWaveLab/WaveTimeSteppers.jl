# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
x, t, modulus = values('breather')
i = modulus.argmax()
a = modulus.reshape(len(np.unique(t)), -1).T
fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.05))
image = ax.imshow(a, extent=(-5.025,5.025,x.min()-np.diff(x)[0]/2,x.max()+np.diff(x)[0]/2),
                  origin='lower', aspect='auto', interpolation='nearest',
                  cmap=hs.DENSITY_COLORMAP, vmin=0, vmax=1+np.sqrt(2))
ax.set(xlim=(-5,5), xlabel='Time  $t$', ylabel='Position  $x$', xticks=[-5,-3,-1,0,1,3,5])
ax.plot(t[i], x[i], 'o', markersize=8, mec='white', mew=1.3, mfc='none')
fig.colorbar(image, ax=ax, pad=.035, ticks=[0,.5,1,1.5,2,2.4], label=r'Modulus  $|ψ\,|$')
save(fig, 'breather', 'The train focuses at x = t = 0 and then recedes towards a uniform background.')
