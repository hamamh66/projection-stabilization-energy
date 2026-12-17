"""H. Hamam | Periodic P2 and Q2 projection tests. MIT license."""
import numpy as np
import csv
from pathlib import Path

def assemble(shear, gll, weighted):
    B = np.diag([1,4,1])/6 if gll else np.array([[4,2,-1],[2,16,2],[-1,2,4]])/30
    T = np.array([[-3,4,-1],[-1,0,1],[1,-4,3]])
    size = 16 if shear else 4
    M = np.zeros((size,size))
    rhs = np.zeros(size)
    cells = []
    for j,(h,A) in enumerate([(1,9/8),(1,-1)] if shear else [(1,3),(2,-2)]):
        v = np.array([0,A*h/4,0]) - int(shear)
        nu = h/4*(max(abs(v)) if shear else 1)
        for i in range(2 if shear else 1):
            y = (2*j+np.arange(3))%4
            I = (4*y[:,None]+(2*i+np.arange(3))%4).ravel() if shear else y
            q = T@v/h
            if shear:
                q = np.repeat(q,3)
            mass = h*(np.kron(B,B) if shear else B)
            L = mass*(nu if weighted else 1)
            M[np.ix_(I,I)] += L
            rhs[I] += L@q
            cells.append((I,nu,mass,q))
    g = np.linalg.solve(M,rhs)
    out = []
    for I,nu,mass,q in cells:
        r = q-g[I]
        out.append([nu*q@mass@r,nu*r@mass@r,nu*g[I]@mass@r])
    return np.array(out)

rows=[]
for shear in [False,True]:
    for gll in [False,True]:
        for weighted in [False,True]:
            data=assemble(shear,gll,weighted)
            D,R,C=data.sum(axis=0)
            expected=([[-1/18,1/15],[-1/768,5/3456]][shear][weighted])
            np.testing.assert_allclose([D,D-R-C],[expected,0],atol=1e-13,rtol=0)
            if weighted:
                assert abs(C)<1e-13
            print(shear,gll,weighted,D)
            for k,(d,r,c) in enumerate(data):
                rows.append([shear,gll,weighted,k+1,d,r,c,-d])
outdir=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
with (outdir/'contributions.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['shear','GLL','weighted','cell','D','R','C','rate'])
    w.writerows(rows)

# Fig. 1: stabilization contribution to the energy rate (rate = -D), original vs weighted projection
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fractions import Fraction
plt.rcParams.update({'font.family':'sans-serif','font.size':8})
fig,axes=plt.subplots(1,2,figsize=(6.6,1.6))
for ax,shear,title in zip(axes,[False,True],['Periodic advection','Incompressible shear']):
    for y,weighted,col,name in [(1,False,'#b5401c','Original'),(0,True,'#007a63','Weighted')]:
        vals=[-assemble(shear,gll,weighted)[:,0].sum() for gll in (False,True)]
        ax.plot([0,vals[0]],[y,y],color=col,lw=2.5)
        ax.plot(vals[0],y,'o',mfc='white',mec=col,ms=6,mew=1.3)
        ax.plot(vals[1],y,'.',color=col,ms=3)
        lab=str(Fraction(vals[0]).limit_denominator(10000))
        ax.annotate(('+' if vals[0]>0 else '')+lab,(vals[0],y),xytext=(0,6),textcoords='offset points',ha='center',fontsize=7,color=col)
        ax.text(-0.5*vals[0],y,name,ha='center',va='center',color=col,fontsize=8,fontweight='bold')
    m=1.35*max(abs(-assemble(shear,False,w)[:,0].sum()) for w in (False,True))
    ax.axvline(0,color='0.5',lw=0.8); ax.set_xlim(-m,m); ax.set_ylim(-0.6,1.7)
    ax.set_yticks([]); ax.set_xticks([]); ax.set_title(title,fontweight='bold')
    ax.set_xlabel('Energy rate   (−) dissipation  |  (+) input',fontsize=7)
    for s in ('left','right','top'): ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(outdir/'result.pdf')
print('Figure written to',outdir/'result.pdf')
