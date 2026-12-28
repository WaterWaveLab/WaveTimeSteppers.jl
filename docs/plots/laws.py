# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

history = {}
for law, n, phi, trial, taken, rejected in rows('laws'):
    assert int(rejected) == int(n == '21')
    history.setdefault(law.removesuffix('Controller()').removesuffix('()'), []).append((int(n),float(taken)))

fig, (a,b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.25), gridspec_kw={'wspace': .29})
for i, (name, points) in enumerate(history.items()):
    n, h = np.array(points).T
    for ax, mask in [(a, n <= 20), (b, n >= 21)]:
        curve(ax, i, n[mask], h[mask], name, every=(i % 3, 3))

# The force becomes easier at step 6. All five laws retry step 21 at length 0.9.
a.axvspan(5.5,20.5, color=hs.SAND, zorder=0)
a.set(xlim=(.5,20.5), ylim=(.58,3.02), xticks=[1,6,10,15,20], ylabel='Accepted length  $h_n$')
b.set(xlim=(20.5,35.5), ylim=(.69,.92), xticks=[21,25,30,35])
for ax in (a,b):
    ax.set_xlabel('Step number  $n$')
handles, labels = a.get_legend_handles_labels()
fig.legend(handles, labels, loc='outside upper center', ncol=3)
save(fig, 'laws', 'The error coefficient falls a hundredfold in the shaded interval, steps 6 to 20. '
     'The three filters approach their new lengths gradually, and '
     'all five laws retry step 21 at length 0.9, shown on the finer right scale.')
