# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
runs = {}
for method, order, h, error in rows('orders'):
    runs.setdefault((method, int(order)), []).append((float(h), float(error)))
runs = sorted(runs.items(), key=lambda item: item[0][1])
fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.95), gridspec_kw={'wspace':.28})
split = (len(runs) + 1) // 2
for i, ((method, order), points) in enumerate(runs):
    x, y = np.array(points).T
    slope = np.log2(y[-2]/y[-1])
    assert abs(slope-order) < .25
    name = {'GeneralizedLawson(LawsonDP54(), 1)':'Generalized (1)'}.get(method, method.removesuffix('()'))
    panel, slot = (0, i) if i < split else (1, i - split)
    curve(axes[panel], slot, x, y, f'{name}   {slope:.2f}')
for ax in axes:
    ax.set(xscale='log', yscale='log', xlabel='Step  $h$')
    ax.set_xticks([1/256,1/64,1/16],['1/256','1/64','1/16'])
    ax.minorticks_off()
    legend(ax, 1)
axes[0].set_ylabel('Absolute error')
save(fig,'orders','Final errors decrease faster as the order rises from two to nine. The keys give measured slopes, the generalized method on a mode under a slow force.')
