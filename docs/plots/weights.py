# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

# Integrate the three Lagrange polynomials against exp((1-s)z). Quadrature
# avoids cancellation near zero and also gives the limiting weights there.
x = np.linspace(0, 30, 301)
nodes, w = np.polynomial.legendre.leggauss(32)
s = (1 + nodes)/2
integral = np.exp(np.outer(-x, 1-s)) * (w/2)
etd = integral @ np.array([(1-s)*(1-2*s), 4*s*(1-s), s*(2*s-1)]).T
lawson = np.array([np.exp(-x)/6, 2*np.exp(-x/2)/3, np.full_like(x, 1/6)]).T
assert np.allclose(etd.sum(axis=1), np.r_[1, -np.expm1(-x[1:])/x[1:]], rtol=0, atol=1e-15)

fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.65), sharey=True, gridspec_kw={'wspace':.12})
for ax, weights, title in zip(axes, (etd, lawson), ('Exponential quadrature', 'Lawson RK4')):
    for i, (v, label) in enumerate(zip(weights.T, [r'$b_1$', r'$b_2+b_3$', r'$b_4$'])):
        curve(ax, i, x, v, label, every=(12*i+5, 50))
    ax.plot(x, weights.sum(axis=1), color=hs.INK, lw=1.2, ls='--', label='Sum', zorder=1)
    ax.axhline(0, color=hs.MIST, lw=.7, zorder=0)
    ax.set(xlim=(-.4,30.4), ylim=(-.06,1.05), xticks=[0,10,20,30], xlabel=r'$-z$', title=title)
axes[0].set_ylabel('Weight')
fig.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=4)
save(fig,'weights','The exponential weights sum to φ₁(z), which falls like 1/(−z) under strong damping. '
     'The final weight of Lawson RK4 stays at one sixth even as the others vanish.')
