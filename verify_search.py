"""Independent check of the Rust search: different algorithm (subset growth over a finite patch, geometry in exact
arithmetic with explicit circumcentres), no diametral normalisation. Counts similarity-free classes by a canonical form."""
import sys, itertools
from fractions import Fraction
from collections import Counter
def run(n,t,m,M):
    q=lambda x:x[0]*x[0]+t*x[0]*x[1]+m*x[1]*x[1]
    r=int((4*M)**.5)+3
    # points with lexicographically smallest point at the origin
    pts=[(a,b) for a in range(0,r+1) for b in range(-r,r+1) if (a>0 or b>0) and q((a,b))<=M]
    D=lambda x,y:q((x[0]-y[0],x[1]-y[1]))
    def circ(a,b,c):   # centre in lattice coordinates, None if collinear
        # solve B(p,b-a)=... with Gram matrix [[2,t],[t,2m]]
        rows=[]
        for z in (b,c):
            u=(z[0]-a[0],z[1]-a[1]); rows.append((2*u[0]+t*u[1],t*u[0]+2*m*u[1],q(z)-q(a)))
        (p,s,e),(p2,s2,e2)=rows; d=p*s2-p2*s
        if d==0: return None
        return (Fraction(e*s2-e2*s,d),Fraction(p*e2-p2*e,d))
    out=set()
    def fits(c): 
        v=sorted(c.values(),reverse=True); return len(v)<n and all(x<=n-1-i for i,x in enumerate(v))
    def grow(S,c,start,circles):
        if len(S)==n: out.add(tuple(S)); return
        for i in range(start,len(pts)):
            x=pts[i]; ds=[D(x,y) for y in S]
            if max(ds)>M: continue
            c2=c.copy(); c2.update(ds)
            if not fits(c2): continue
            new=[]; ok=True
            for y,z in itertools.combinations(S,2):
                o=circ(y,z,x)
                if o is None or o in new and False: ok=False;break
                new.append((o,D(o,x)))
            if not ok or len(set(new))<len(new) or set(new)&circles: continue
            grow(S+[x],c2,i+1,circles|set(new))
    grow([(0,0)],Counter(),0,frozenset())
    return out
n,t,m,M=map(int,sys.argv[1:5]); o=run(n,t,m,M)
def canon(S,auts):
    b=None
    for g in auts:
        T=[(g[0]*x+g[1]*y,g[2]*x+g[3]*y) for x,y in S]; o0=min(T); T=tuple(sorted((x-o0[0],y-o0[1]) for x,y in T))
        b=T if b is None or T<b else b
    return b
auts=[(a,b,c,d) for a,b,c,d in itertools.product(range(-1,2),repeat=4) if abs(a*d-b*c)==1 and a*a+t*a*c+m*c*c==1 and b*b+t*b*d+m*d*d==m and (a+b)**2+t*(a+b)*(c+d)+m*(c+d)**2==1+t+m]
print('n',n,'form',(1,t,m),'M<=',M,'translates',len(o),'classes',len({canon(S,auts) for S in o}))
