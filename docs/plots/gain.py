# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
from matplotlib.colors import SymLogNorm

x, y, n, tested, untested = values("gain")
turns = np.unique(x)
size = len(turns)
steps = int(n[0])
assert np.all(n == steps) and np.array_equal(x, np.tile(turns,size))
assert np.array_equal(y, np.repeat(turns,size))
assert np.allclose(np.diff(turns),.01) and turns[0]==-1 and turns[-1]==1

# Extrapolate the measured logarithmic rate with all three rules active.
peak = tested.max()
half = tested[(abs(x)<=.5) & (abs(y)<=.5)].max()
million = np.exp(1e6*peak)
half_million = np.exp(1e6*half)

def loss(turn):
    """The largest decay in a step, in parts per million, and in a million steps, in per cent, with both turns at most this long."""
    least = tested[(abs(x)<=turn) & (abs(y)<=turn)].min()
    return -1e6*least, -100*np.expm1(1e6*least)

difference = untested-tested
largest = np.argmax(np.abs(difference))
fig, ax = plt.subplots(figsize=(hs.WIDTH,3.3))
norm = SymLogNorm(linthresh=.01,vmin=-30,vmax=30)
assert np.max(np.abs(tested))*1e6 <= norm.vmax
image = ax.imshow(1e6*tested.reshape(size,size),origin='lower',interpolation='nearest',
                  extent=(-1.005,1.005,-1.005,1.005),cmap=hs.SIGNED_COLORMAP,norm=norm,
                  aspect='auto')
ax.set(xlabel=r'Linear turn  $h\omega$',ylabel=r'Additional turn  $h\alpha$',xlim=(-1,1),ylim=(-1,1),
       xticks=[-1,-.5,0,.5,1],yticks=[-1,-.5,0,.5,1])
bar = fig.colorbar(image,ax=ax,pad=.05,fraction=.05,aspect=16,label='Log growth (ppm)')
ticks = [-10,-1,-.1,0,.1,1,10]
bar.set_ticks(ticks,labels=[str(t).replace('-', '−') for t in ticks])
bar.minorticks_off()
save(fig,'gain','Logarithmic growth in parts per million against the linear turn hω and additional turn hα with all polynomial rules active.')
