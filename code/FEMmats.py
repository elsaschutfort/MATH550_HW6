import numpy as np
import scipy.sparse as sp

def local_stiffness(r1, r2, r3):
    E1 = r3 - r2
    E2 = r1 - r3
    E3 = r2 - r1
    E = np.array([E1, E2, E3])
    A = 0.5 * np.linalg.norm(np.cross(E1, E2))
    S = (E @ E.T) / (4 * A)
    M = (A / 12) * (np.ones((3,3)) + np.eye(3))
    return S, M

def global_stiffness(V, T):
    Nv = V.shape[0]
    Nt = T.shape[0]
    I, J, Svals, Mvals = [], [], [], []

    for k in range(Nt):
        tri = T[k]
        r1, r2, r3 = V[tri[0]], V[tri[1]], V[tri[2]]
        Sk, Mk = local_stiffness(r1, r2, r3)
        for i in range(3):
            for j in range(3):
                I.append(tri[i])
                J.append(tri[j])
                Svals.append(Sk[i, j])
                Mvals.append(Mk[i, j])
    S = sp.coo_matrix((Svals, (I, J)), shape=(Nv, Nv)).tocsr()
    M = sp.coo_matrix((Mvals, (I, J)), shape=(Nv, Nv)).tocsr()
    return S, M
