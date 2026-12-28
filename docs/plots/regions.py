# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

coefficients = {}
for name, order, power, value in rows('regions'):
    coefficients.setdefault(name, {})[int(power)] = float(value)

# Follow the inverse of R along the unit circle, starting at R(0) = 1.
# The component need not be star shaped. One turn of R need not close its boundary.
def boundary(a, count=240):
    evaluate = np.polynomial.polynomial.polyval
    derivative = np.arange(1, len(a)) * a[1:]
    circle = np.exp(2j*np.pi*np.arange(1, count+1)/count)
    z = 0j
    path = [z]
    for _ in range(len(derivative)):
        for target in circle:
            for _ in range(12):
                correction = (evaluate(z, a) - target) / evaluate(z, derivative)
                z -= correction
                if abs(correction) < 1e-12:
                    break
            assert abs(evaluate(z, a) - target) < 1e-10
            path.append(z)
        if abs(z) < 1e-10:
            path[-1] = 0j
            return np.array(path)
    raise ValueError('The boundary did not close.')

# Place each marker on an unobstructed part of the upper arc.
labels = {'LawsonRK4': ('Classical RK4', .54), 'LawsonBS32': ('Bogacki–Shampine', .76),
          'LawsonCashKarp54': ('Cash–Karp', .72), 'LawsonDP54': ('Dormand–Prince', .85),
          'LawsonTsit54': ('Tsitouras', .94), 'LawsonVerner(6)': ('Verner 6', .61),
          'LawsonVerner(7)': ('Verner 7', .44), 'LawsonVerner(8)': ('Verner 8', .40),
          'LawsonVerner(9)': ('Verner 9', .72)}
fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.91), sharex=True, sharey=True,
                         gridspec_kw={'wspace': .14})
for i, (name, (label, fraction)) in enumerate(labels.items()):
    terms = coefficients[name]
    a = np.array([terms.get(k, 0) for k in range(max(terms)+1)])
    z = boundary(a)
    ax = axes[i//5]
    arc = np.cumsum(np.abs(np.diff(z[:len(z)//2+1])))
    j = np.searchsorted(arc, fraction*arc[-1])
    style = dict(hs.series(i%5), markevery=[j], markersize=4, markeredgewidth=1)
    ax.plot(z.real, z.imag, label=label, lw=1.25, **style)
for ax in axes:
    ax.axvline(0, color=hs.SLATE, lw=.65, zorder=0)
    ax.set(aspect='equal', xlim=(-5.6, .7), ylim=(0, 5.2), xticks=[-5,-4,-3,-2,-1,0], yticks=range(6), xlabel=r'$\mathrm{Re}\,h\mu$')
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.025), borderaxespad=0)
axes[0].set_ylabel(r'$\mathrm{Im}\,h\mu$')
save(fig, 'regions', 'Upper halves of the stability boundaries through zero for the classical Runge–Kutta polynomials. '
     'The lower halves follow by reflection in the real axis.')
