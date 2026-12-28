# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *
h, *errors = values('balance')
fig, ax = plt.subplots(figsize=(hs.WIDTH,2.7))
for i, (name,e) in enumerate(zip(['LawsonRK4','GeneralizedLawson(DP54, 2)','ETDRK4'],errors)):
    curve(ax, i, h, np.where(e > 0,e,np.nan), name)
ax.set(xscale='log', yscale='log', xlabel='Step  $h$', ylabel='Absolute error')
ax.set_yticks(10.**np.arange(-16,2,4))
legend(ax, 3)
save(fig,'balance','With strong damping, large steps give large errors for LawsonRK4 but small errors for ETDRK4.')
