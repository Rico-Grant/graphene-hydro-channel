"""Independent P2/P1 calculation on triangles mapped to an exact channel wall."""
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix,bmat
from scipy.sparse.linalg import spsolve
from threadpoolctl import threadpool_limits

OUT=Path(__file__).resolve().parent
LAYOUT={'A':'M_SS_M','B':'SMSM__','straight':'______'}


def wall(x,layout,mid):
    pos=(x-3.)/.4
    seg=np.floor(pos).astype(int)
    amps=np.array([{'S':.65,'M':1-mid,'_':0}[c] for c in LAYOUT[layout]])
    a=amps[np.clip(seg,0,5)]*((seg>=0)&(seg<=5))
    angle=np.pi*(pos-seg)
    s,c=np.sin(angle),np.cos(angle)
    return (1-a*s**4)/2,-2*a*np.pi/.4*s**3*c


def build_mesh(n,m):
    # Reference coordinates x,z, with y=z*h(x); solve only y>=0 by symmetry.
    edges=np.r_[0.,3.+np.arange(7)*.4,8.4]
    cnt=[max(6,n*2)]+[n]*6+[max(6,n*2)]
    x=np.r_[np.concatenate([np.linspace(a,b,nx,endpoint=False)
                            for a,b,nx in zip(edges[:-1],edges[1:],cnt)]),edges[-1]]
    ids=np.arange(len(x)*(m+1)).reshape(-1,m+1)
    xx,zz=np.meshgrid(x,np.linspace(0,1,m+1),indexing='ij')
    vertices=np.column_stack((xx.ravel(),zz.ravel()))
    a,b,c,d=[q.ravel() for q in [ids[:-1,:-1],ids[1:,:-1],ids[1:,1:],ids[:-1,1:]]]
    flip=(np.indices(ids[:-1,:-1].shape).sum(axis=0)%2).ravel().astype(bool)
    tri=np.vstack((np.column_stack((a,b,np.where(flip,d,c))),
                   np.column_stack((np.where(flip,b,a),c,d))))
    pairs=np.sort(tri[:,[[0,1],[1,2],[2,0]]],axis=2)
    unique,inverse=np.unique(pairs.reshape(-1,2),axis=0,return_inverse=True)
    t6=np.column_stack((tri,len(vertices)+inverse.reshape(-1,3)))
    nodes=np.vstack((vertices,vertices[unique].mean(axis=1)))
    return tri,t6,vertices,nodes,ids


def quad():
    yield np.ones(3)/3,.225
    for a,b,w in [(.059715871789770,.470142064105115,.132394152788506),
                  (.797426985353087,.101286507323456,.125939180544827)]:
        for i in range(3):yield np.roll([a,b,b],i),w


def assemble(tri,t6,verts,nodes,layout,mid,D):
    p=verts[tri]
    d1=p[:,1]-p[:,0];d2=p[:,2]-p[:,0]
    det=d1[:,0]*d2[:,1]-d1[:,1]*d2[:,0]
    assert np.all(det>0)
    g1=np.column_stack((d2[:,1],-d2[:,0]))/det[:,None]
    g2=np.column_stack((-d1[:,1],d1[:,0]))/det[:,None]
    grad=np.stack((-g1-g2,g1,g2),axis=1)
    K=np.zeros((len(p),6,6));Bx=np.zeros((len(p),3,6));By=Bx.copy()
    drag=0. if np.isinf(D) else 1.
    viscosity=1. if np.isinf(D) else D**2
    for bary,weight in quad():
        N=np.r_[bary*(2*bary-1),4*bary*np.roll(bary,-1)]
        gn=np.concatenate(((4*bary-1)[None,:,None]*grad,4*(bary[None,:,None]*np.roll(grad,-1,axis=1)
                           +np.roll(bary,-1)[None,:,None]*grad)),axis=1)
        x,z=np.einsum('nki,k->in',p,bary)
        h,hp=wall(x,layout,mid)
        gx=gn[:,:,0]-gn[:,:,1]*(z*hp/h)[:,None]
        gy=gn[:,:,1]/h[:,None]
        dw=weight*det*h/2
        K+=dw[:,None,None]*(viscosity*(gx[:,:,None]*gx[:,None,:]+gy[:,:,None]*gy[:,None,:])+drag*np.outer(N,N))
        Bx-=dw[:,None,None]*bary[None,:,None]*gx[:,None,:]
        By-=dw[:,None,None]*bary[None,:,None]*gy[:,None,:]
    def sparse(v,rows,cols,shape):
        i=np.broadcast_to(rows[:,:,None],v.shape).ravel()
        j=np.broadcast_to(cols[:,None,:],v.shape).ravel()
        return coo_matrix((v.ravel(),(i,j)),shape=shape).tocsr()
    nv=len(nodes);npres=len(verts)
    return sparse(K,t6,t6,(nv,nv)),sparse(Bx,tri,t6,(npres,nv)),sparse(By,tri,t6,(npres,nv))


def run(n,m,layout,D=np.inf,mid=.675,save=False):
    tri,t6,verts,nodes,ids=build_mesh(n,m)
    K,Bx,By=assemble(tri,t6,verts,nodes,layout,mid,D)
    nv=len(nodes); pp=len(verts)
    A=bmat([[K,None,Bx.T],[None,K,By.T],[Bx,By,None]],format='csr')
    x,z=nodes.T; inlet=np.isclose(x,0);outlet=np.isclose(x,8.4)
    ends=inlet|outlet; wall_nodes=np.isclose(z,1);axis=np.isclose(z,0)
    U=np.zeros(A.shape[0])
    if np.isinf(D): U[:nv][ends]=1.5*(1-z[ends]**2)
    else:
        k=.5/D
        U[:nv][ends]=(1-np.cosh(k*z[ends])/np.cosh(k))/(1-np.tanh(k)/k)
    fix=np.r_[ends|wall_nodes,ends|wall_nodes|axis,np.zeros(pp,dtype=bool)]
    fix[2*nv]=True # fix only the additive electrochemical potential constant
    free=~fix
    U[free]=spsolve(A[free][:,free],-(A@U)[free])
    u,v=U[:nv],U[nv:2*nv]
    R=2*(u@(K@u)+v@(K@v))
    # Independent inlet/outlet flux and flux at all grid-column sections by Simpson rule.
    flux=[]
    for xs in verts[ids[:,0],0]:
        i=np.flatnonzero(abs(x-xs)<1e-11);i=i[np.argsort(z[i])]
        vel=u[i];h=wall(np.array([xs]),layout,mid)[0][0]
        flux.append(2*h*np.sum(vel[:-1:2]+4*vel[1::2]+vel[2::2])/(6*m))
    if save:
        xy=nodes.copy();xy[:,1]*=wall(x,layout,mid)[0]
        np.savez_compressed(OUT/f'field_{layout}.npz',xy=xy,tri=tri,t6=t6,ux=u,uy=v,
                            potential=U[2*nv:],flux=flux,D=D,mid=mid)
    return dict(layout=layout,n=n,m=m,D=D,mid=mid,resistance=R,ndof=len(U),
                flux_max_error=max(abs(np.array(flux)-1)),weak_continuity=max(abs(Bx@u+By@v)))


if __name__=='__main__':
    import argparse
    arg=argparse.ArgumentParser();arg.add_argument('--n',type=int,default=20)
    arg.add_argument('--m',type=int,default=12);arg.add_argument('--D',type=float,default=np.inf)
    arg.add_argument('--mid',type=float,default=.675);arg.add_argument('--save',action='store_true')
    opt=arg.parse_args()
    with threadpool_limits(1):
        rows=[run(opt.n,opt.m,s,opt.D,opt.mid,opt.save and s!='straight') for s in LAYOUT]
    with (OUT/f'results_{opt.n}_{opt.m}_{opt.D}_{opt.mid}.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(rows, 'contrast %',100*(rows[0]['resistance']/rows[1]['resistance']-1))
