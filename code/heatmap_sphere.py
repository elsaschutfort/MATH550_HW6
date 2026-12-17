import numpy as np
import matplotlib.pyplot as plt
from icosphere import icosphere
import scipy.sparse.linalg as spla
from FEMmats import get_FEM_Mats

V, T = icosphere(16)
S, M = get_FEM_Mats(V, T)


def heart(V, center, size=0.45, lift=0.05):
    n = np.asarray(center, float)
    n = n / np.linalg.norm(n)

    up = np.array([0, 0, 1.0]) - n[2] * n
    up = up / np.linalg.norm(up)
    right = np.cross(up, n)

    a = (V @ right) / size
    b = (V @ up + lift) / size
    inside = (a**2 + b**2 - 1)**3 - a**2 * b**3 <= 0
    front = V @ n > 0
    return (inside & front).astype(float)

center = np.array([0.6, -1.2, 0.6])
f = heart(V, center)
u = np.zeros(V.shape[0])

dt =  1e-2
kappa = 1.5
N_steps = 300
A = (M + dt * S + dt * kappa * M).tocsc()
solve = spla.factorized(A)
fig = plt.figure(figsize=(13, 3))
plottedvals = [1, 50, 100, 200, 300]

snapshots = {}
for n in range(N_steps + 1):
    u = solve(M @ (u + dt * f))
    if n in plottedvals:
        snapshots[n] = u.copy()

vmax = max(s.max() for s in snapshots.values())

for i, n in enumerate(plottedvals):
    ax = fig.add_subplot(1, len(plottedvals), i + 1, projection='3d')
    surf = ax.plot_trisurf(V[:, 0], V[:, 1], V[:, 2], triangles=T,
                           cmap='viridis', edgecolor='none')
    surf.set_array(snapshots[n][T].mean(axis=1))
    surf.set_clim(0, vmax)
    ax.set_title(f"t = {n*dt:.2f}")
    ax.set_box_aspect([1, 1, 1]); ax.axis('off')

fig.suptitle(r"Heat Equation on the Sphere with a Heart-Shaped Source", fontsize=13)
fig.subplots_adjust(right=0.9, top=0.8)
cax = fig.add_axes([0.92, 0.2, 0.012, 0.6])
fig.colorbar(surf, cax=cax, label='u')


plt.show()