# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import *

# Coordinates in points relative to the root, followed by the parent of each new vertex.
trees = [
    ([], [], r'b_j', 1),
    ([(0,1)], [0], r'b_j c_j', 2),
    ([(-9,1),(9,1)], [0,0], r'b_j c_j^2', 3),
    ([(0,1),(0,2)], [0,1], r'b_j a_{jl} c_l', 6),
    ([(-13,1),(0,1),(13,1)], [0,0,0], r'b_j c_j^3', 4),
    ([(-9,1),(9,1),(9,2)], [0,0,2], r'b_j c_j a_{jl} c_l', 8),
    ([(0,1),(-9,2),(9,2)], [0,1,1], r'b_j a_{jl} c_l^2', 12),
    ([(0,1),(0,2),(0,3)], [0,1,2], r'b_j a_{jl} a_{lm} c_m', 24),
]
fig, ax = plt.subplots(figsize=(hs.WIDTH, 1.46))
ax.set(xlim=(0,hs.WIDTH*72), ylim=(-39,66))
ax.set_axis_off()
for x, (children, parents, term, density) in zip([16,54,98,149,200,260,323,395], trees):
    nodes = [(x,0)] + [(x+dx,19*dy) for dx,dy in children]
    for i, p in enumerate(parents, 1):
        ax.plot(*zip(nodes[p], nodes[i]), color=hs.NAVY, lw=.95)
    ax.scatter(*zip(*nodes), s=29, edgecolors=hs.NAVY, facecolors='white', lw=1.2, zorder=3)
    ax.scatter(x, 0, s=29, color=hs.WINE, zorder=4)
    value = '1' if density == 1 else f'1/{density}'
    ax.text(x,-16, r'$\sum '+term+'$', ha='center', va='center', fontsize=9.7)
    ax.text(x,-32, f'$={value}$', ha='center', va='center', fontsize=9.7)
save(fig, 'trees', 'The eight rooted trees up to order four have their roots at the bottom. '
     'Read left to right, the sums below them must equal 1, 1/2, 1/3, 1/6, 1/4, 1/8, 1/12 and 1/24.')
