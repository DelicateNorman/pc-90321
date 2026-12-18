"""Diagnostic checks for PC-90321. All random tests use fixed seeds."""
from fractions import Fraction as F
from itertools import product, permutations
from functools import reduce
import json
from pathlib import Path
import sys
import numpy as np

rng=np.random.default_rng(90321)
I=np.eye(2)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def op(x):
    return np.einsum('i,ijk->jk',x,pauli)
def kron(*a):return reduce(np.kron,a)
def dag(M):return M.conj().T
def rand(*size):return rng.normal(size=size)+1j*rng.normal(size=size)
def density(d,r):
    v=rand(d,r)
    w=v@dag(v)
    return w/np.trace(w)
def close(x,y):np.testing.assert_allclose(x,y,rtol=2e-9,atol=2e-10)
def exp(r,w):return np.trace(r@w).real
def dist(r,s):return abs(np.linalg.eigvalsh(r-s)).sum()/2
def marg(rho,j):return np.trace(rho.reshape((2,)*6),axis1=j,axis2=j+3).reshape(4,4)
def bloch(r):
    a=np.array([exp(r,kron(p,I)) for p in pauli])
    b=np.array([exp(r,kron(I,p)) for p in pauli])
    T=np.array([[exp(r,kron(p,q)) for q in pauli] for p in pauli])
    return a,b,T

# Deterministic assignments are indexed by six bits. Each face is
# represented by the bit mask of its saturating vertices.
V=np.array(list(product([0,1],repeat=6)))
A,B=V[:,:3],V[:,3:]
Q=np.array([[1,1,1],[1,1,-1],[1,-1,0]])
def score(a,b):
    return np.einsum('ni,ij,nj->n',a,Q,b)-a[:,0]-2*b[:,0]-b[:,1]

def facets():
    coords=np.column_stack([np.ones(64),V,(A[:,:,None]*B[:,None,:]).reshape(64,9)])
    flips=list(product([0,1],repeat=3))
    variants=[[a[:,idx]^flip for idx in permutations(range(3)) for flip in flips] for a in [A,B]]
    groups=[set(),set(),set()]
    def add(h,i):
        assert h.max()==0
        groups[i].add(np.packbits(h==0).tobytes())
    for a,b in product(*variants):
        add(-a[:,0]*b[:,0],0)
        add(a[:,0]*(b[:,0]+b[:,1])+a[:,1]*(b[:,0]-b[:,1])-a[:,0]-b[:,0],1)
        add(score(a,b),2)
        add(score(b,a),2)
    assert list(map(len,groups))==[36,72,576]
    assert len(set.union(*groups))==684
    for bits in set.union(*groups):
        sat=np.unpackbits(np.frombuffer(bits,dtype=np.uint8)).astype(bool)
        assert np.linalg.matrix_rank(coords[sat])==15
    print("64 vertices. Distinct relabeled tight faces: 36, 72, 576. Exhaustiveness uses [7,8].")
facets()

def exact():
    v=[8,0,0,3,0,0,3,0]
    def P(z,x):return [[(1+z)/2,x/2],[x/2,(1-z)/2]]
    def tests(z,x):
        return [P(z,x),P(z,-x),P(F(0),F(1))]
    A=tests(F(35,37),F(12,37))
    B=tests(F(4,5),F(3,5))
    unit=[[F(1),F(0)],[F(0),F(1)]]
    for side in (0,2):
        def val(i,j):
            a,b=unit if i==3 else A[i],unit if j==3 else B[j]
            prob=F(0)
            for x,y in product(range(8),repeat=2):
                u,w=[(x>>k)&1 for k in [2,1,0]],[(y>>k)&1 for k in [2,1,0]]
                if u[2-side]==w[2-side]:
                    prob+=v[x]*v[y]*a[u[side]][w[side]]*b[u[1]][w[1]]/82
            return prob
        table=sum(int(Q[i,j])*val(i,j) for i,j in product(range(3),repeat=2))
        gap=table-val(0,3)-2*val(3,0)-val(3,1)
        assert gap==F(9,1517)
    state=np.outer(v,v)/82
    p=F(81,82)*F(2,9)
    assert p==F(9,41)
    close(marg(state,1),np.diag([float(1-p),0,0,0])+float(p)*np.outer([0,1,1,0],[0,1,1,0])/2)
    print("Both I3322 gaps from rational projector entries: 9/1517; nine-qubit extension weight 81/82.")
    obj=dict(sigma_ABC=state.tolist(),rho_AB=marg(state,2).tolist(),rho_BC=marg(state,0).tolist())
    path=Path("submission/candidate.json")
    if "--write" in sys.argv:
        path.write_text(json.dumps(obj,indent=2)+"\n")
    file=json.loads(path.read_text())
    for k,x in obj.items():close(x,file[k])
exact()

def axis():
    y=rng.normal(size=3)
    return y/np.linalg.norm(y)

def frame():
    x,z=axis(),axis()
    y=np.cross(z,x)
    y/=np.linalg.norm(y)
    return np.stack([np.cross(y,z),y,z])

def eval_bound(rho):
    a,b,T=bloch(rho)
    E,G=frame(),frame()
    phi,theta=rng.uniform(0,np.pi/2,2)
    c,s,d,t=np.cos(phi),np.sin(phi),np.cos(theta),np.sin(theta)
    u,v=axis(),axis()
    xa,za=E[0],E[2]
    xb,zb=G[0],G[2]
    A=[(I+op(w))/2 for w in [c*za+s*xa,c*za-s*xa,u]]
    B=[(I+op(w))/2 for w in [d*zb+t*xb,d*zb-t*xb,v]]
    prob=sum(Q[i,j]*exp(rho,kron(A[i],B[j])) for i,j in product(range(3),repeat=2))
    gap=prob-exp(rho,kron(A[0],I))-exp(rho,kron(I,2*B[0]+B[1]))
    r=za@T@zb
    close(2*(1+gap),c*(a@za)-d*(b@zb)+2*c*d*r+s*xa@T@v+t*u@T@xb)
    M=(E@T@G.T)[:2,:2]
    m,l=np.linalg.svd(M,compute_uv=False)
    l*=np.sign(np.linalg.det(M))
    X,Y,D=m+l,m-l,1-r*r
    U2,V2=(1-r)**2-X*X,(1+r)**2-Y*Y
    assert U2>=(a@za-b@zb)**2-1e-10 and V2>=(a@za+b@zb)**2-1e-10
    if np.sum(T*T)<=1+1e-10:
        assert np.sum((T.T@xa)**2)+np.sum((T@xb)**2)<=D+X*Y+1e-10
        w=np.array([.5*(c+d)*(1-r),.5*abs(c-d)*(1+r),np.sqrt((2-c*c-d*d)*D/2)])
        y=np.sqrt(np.maximum([U2/(1-r)**2,V2/(1+r)**2,2*(D+X*Y)/D],0))
        close(w@w,(1-c*d*r)**2-(s*t*r)**2)
        close(y@y,4-(X/(1-r)-Y/(1+r))**2)
        assert 2*(1+gap)<=2*c*d*r+w@y+1e-10<=2+2e-10
        return 1
    return 0

def triangle_tests():
    count=0
    for i in range(180):
        rho=density(8,1 if i%2 else 4)
        pairs=[marg(rho,j) for j in range(3)]
        scores=[np.sum(bloch(r)[2]**2) for r in pairs]
        if i%2:close(sum(scores),3.)
        assert sum(scores)<=3+1e-10
        for r in pairs:
            count+=eval_bound(r)
        # Rescale a full-rank or rank-one two-qubit sample onto the unit ball if needed.
        w=density(4,1 if i%2 else 4)
        lam=1/max(1,np.linalg.norm(bloch(w)[2]))
        assert eval_bound(lam*w+(1-lam)*np.eye(4)/4)==1
    print(f"720 direct Born expansions and positivity comparisons; {count+180} inside unit ball; 180 total budgets.")
triangle_tests()

def rank_tests():
    for _ in range(16):
        r=density(8,8)
        w=rand(3,8,8)
        H=w+w.conj().transpose(0,2,1)
        vals=lambda x:np.einsum('ijk,kj->i',H,x).real
        orig=vals(r)
        for rank in range(8,1,-1):
            spec,U=np.linalg.eigh(r)
            assert spec[-rank]>1e-12
            B=U[:,-rank:]*np.sqrt(spec[-rank:])
            h=np.array([dag(B)@v@B for v in H])
            g=rand(4,rank,rank)
            g=g+g.conj().transpose(0,2,1)
            Fm=np.array([dag(B)@B,h[0]-h[2],h[1]-h[2]])
            coeff=np.linalg.svd(np.einsum('ijk,lkj->il',Fm,g).real)[2][-1]
            D=np.einsum('i,ijk->jk',coeff,g)
            if exp(D,h[2])<0: D=-D
            r=B@(np.eye(rank)-D/np.linalg.eigvalsh(D)[0])@dag(B)
            close(np.trace(r),1)
            assert np.linalg.eigvalsh(r).min()>-1e-10
        close(np.trace(r@r),1)
        gain=vals(r)-orig
        assert gain.min()>=-1e-9
        close(gain,np.full(3,gain[0]))
    print("112 positivity-boundary reductions: equal nonnegative gains and pure endpoints.")
rank_tests()

def channel_tests():
    for i in range(72):
        k=np.linalg.qr(rand(8,2))[0].reshape(4,2,2)
        raw=lambda x:sum(A@x@dag(A) for A in k)
        p=10**(-i%5-5) if i%2 else .75
        def channel(x): return (1-p)*x+p*raw(x)
        t=np.array([exp(channel(I/2),a) for a in pauli])
        M=np.array([[exp(channel(b/2),a) for b in pauli] for a in pauli])
        diff=M-np.eye(3)
        r=density(8,1)
        ab=marg(r,2)
        a,b,T=bloch(ab)
        C=T-np.outer(a,b)
        U,s,_=np.linalg.svd(C)
        w=(1-p)*r+p*sum(kron(A,np.eye(4))@r@dag(kron(A,np.eye(4))) for A in k)
        d=dist(marg(w,2),ab)
        kp=4*d/s[1]
        assert max(np.linalg.norm(diff@u) for u in U.T[:2])<=kp+1e-10
        assert np.linalg.norm(t)<=4*kp and np.linalg.norm(diff)<=6*kp
        assert dist(r,w)<=8*kp
        # Independently test the Choi Pauli expansion and the PPT mixture.
        omega=np.array([1,0,0,1])/np.sqrt(2)
        P=np.outer(omega,omega)
        J=(1-p)*P+p*sum(kron(A,I)@P@dag(kron(A,I)) for A in k)
        close(np.linalg.norm(J-P),np.sqrt(np.linalg.norm(t)**2+np.linalg.norm(diff)**2)/2)
        pt=ab.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
        assert np.linalg.eigvalsh(pt).min()>=-s[1]/2-1e-9
    print("72 channel/PPT tests: covariance, third direction, Choi expansion and global distance.")
channel_tests()

def menu_tests():
    for m,r in product([16,17,32,64,512],[1,2,3,4]):
        for _ in range(6):
            V=np.linalg.qr(rand(2*r,2))[0].reshape(r,2,2)
            orig=[dag(A)@A for A in V]
            vals=[]
            for E in orig[:-1]:
                P=(m-16)*E+(16/r)*I
                vals.append((np.rint(P.real)+1j*np.rint(P.imag))/m)
            vals.append(I-sum(vals))
            for G,E in zip(vals,orig):
                assert np.linalg.eigvalsh(G).min()>-1e-12
                assert np.linalg.norm(G-E,2)<=20/m
            close(sum(vals),I)
    print("120 rounded menus of 1 to 4 outcomes; PSD, completeness and error bounds OK.")
menu_tests()
