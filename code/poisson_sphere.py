import numpy as np
import scipy.sparse as sp
import matplotlib.pyplot as plt
from icosphere import icosphere
from scipy.spatial.distance import pdist
from FEMmats import get_FEM_Mats

nus = [0, 1, 2, 4, 8, 16]
h_mesh, errors = [], []
eps = 10e-8

for nu in nus:
    V, T = icosphere(nu)
    h_mesh.append(pdist(V).min())
    Nv = V.shape[0]
    Nt = T.shape[0]
    S, M = get_FEM_Mats(V, T)

    u_ex = lambda th, ph: np.cos(th)
    f = lambda th, ph: -2 * np.cos(th)

    x, y, z = V[:, 0], V[:, 1], V[:, 2]
    phi = np.arctan2(y, x)
    theta = np.arccos(z)

    u_ex_i = u_ex(theta, phi)
    f_i = f(theta, phi)

    A = (S + eps * sp.identity(Nv)).tocsc()
    b = -(M @ f_i)
    u = sp.linalg.spsolve(A, b)
    e = np.ravel(u_ex_i - u)
    errors.append(np.sqrt(e @ (M @ e)))


fig = plt.figure()
ax = fig.add_subplot(projection='3d')

cosV = np.abs(u)[:, None] * V
surf = ax.plot_trisurf(cosV[:, 0], cosV[:, 1], cosV[:, 2], triangles=T, cmap='viridis', edgecolor='none')
surf.set_array(u[T].mean(axis=1))
plt.title('FEM Solution on the Unit Sphere')
plt.xlabel('x')
plt.ylabel('y')
fig.colorbar(surf, ax=ax, label='u')
ax.set_box_aspect([0.5, 0.5, 1])
plt.show()


h = np.array(h_mesh)
err = np.array(errors)

plt.loglog(h, err[-1] * (h / h[-1])**2, 'k--', label=r'$O(h^2)$')
plt.loglog(h, err, 'o-', label=r'$\|u_{exact} - u_{FEM}\|_2$')
plt.xlim(0, 1)
plt.ylim(0, 1)

plt.xlabel('min edge length (h)')
plt.ylabel('error')
plt.title('Convergence of the FEM Solution')
plt.grid(True, which='both', alpha=0.3)
plt.legend()
plt.show()
