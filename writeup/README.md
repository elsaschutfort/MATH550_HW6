# Homework 6 FEM

## Problem 1

| ![UnitSphere](figures/3dPlotUnitSphere.png) |
| :-: |
| *Figure 1: Unit Sphere using FEM* |

Figure 1 shows the finite element solution $$u_{FEM}$$ to $$\Delta u = - \cos {\theta}$$ on the unit sphere, computed on a refinded icosphere mesh. To make the solution visible in 3D, each vertex is scaled radially by $$|u|$$. Since the exact solution is $$u=\cos \theta$$, this surface should from two tangent spheres of diameter 1 meeting at the origin, which is what we see.

| ![Convergence Plot](figures/ConvergencePlot.png) |
| :-: |
| *Figure 2: Convergence of the FEM solution* |

Figure 2 shows the log-log plot shows the $$L^2$$ error $$\| u_{ex} - u_{FEM} \|_2$$ against the minimum edge length h as the icosphere is refined, with each refinement roughly halving h. The dashed line shows the reference $$O(h^2)$$ rate. The error drops from about $$1.6 \times 10^{-1}$$ on the coarst mesh to about $$3 \times 10^{-3}$$ on the finest, and the data runs nearly parallel to the reference slope of $$O(h^2)$$.

| ![Heat Map](figures/heart.png) |
| :-: |
| *Figure 3: Heat equation with a heart-shaped source* |

Figure 3 shows the solution to the heat equation with thermal diffusivity of 1 and the indicator is equal to 1 on a heart-shaped region on one side of the sphere and 0 elsewhere. The equation is discretized with backward Euler starting from $$u=0$$, and all snapshots are on the same color scale. 
