from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
import numpy as np
from mixed_fem import build_mesh,wall

root=Path(__file__).resolve().parent
fig,axes=plt.subplots(2,1,figsize=(8,4.8),layout='constrained')
tri,_,verts,_,_=build_mesh(8,6)
xp,z=verts.T; y=z*wall(xp,'A',.675)[0]
for sign in [-1,1]:
    axes[0].triplot(Triangulation(xp,sign*y,tri),lw=.35,c='#2a716e')
axes[0].set_title('Body-fitted triangles near the adjacent strong constrictions (coarse mesh)')
with np.load(root/'field_A.npz') as f:
    t=f['t6'];x,y=f['xy'].T;mag=np.hypot(f['ux'],f['uy'])
    t4=np.concatenate([t[:,ids] for ids in ([0,3,5],[3,1,4],[5,4,2],[3,4,5])])
    for sign in [-1,1]:
        c=axes[1].tripcolor(Triangulation(x,sign*y,t4),mag,shading='gouraud',cmap='viridis')
    fig.colorbar(c,ax=axes[1],label='|j| / mean lead current density',shrink=.85)
axes[1].set_title('Viscous limit at unit current (36 elements per module)')
for a in axes:
    a.set(xlim=(3.45,5.),ylim=(-.55,.55),ylabel='y/W',xlabel='x/W',aspect='equal')
fig.savefig(root/'mesh_and_current.png',dpi=170)
