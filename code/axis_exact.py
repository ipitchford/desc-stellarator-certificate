"""Independent rational four-point obstruction. Python standard library only.
Argument: data/desc-h5-dump.json, the bit-exact export of the DESC file (see desc_data.py)."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import permutations
from pathlib import Path
import struct, sys, hashlib, tempfile, subprocess
if not __debug__:
    raise RuntimeError("Run without -O")
print('Python',sys.version.split()[0])
sys.path.insert(0,str(Path(__file__).resolve().parent))
import desc_data
source=Path(sys.argv[1])
assert source.resolve()==desc_data.EXPORT.resolve()
doc=desc_data.load()
print(doc['h5dump_version'])  # h5dump version that produced the export
sig=doc['source']['sha256']   # SHA-256 of the exported HDF5 file; the export's own digest is checked by desc_data
print("SHA256",sig)
assert sig=="cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f"

def data(key,kind):
    vals=desc_data.get(key,integer=kind[0]=='q')
    assert len(vals)%len(kind)==0
    return [tuple(vals[i:i+len(kind)]) for i in range(0,len(vals),len(kind))]

# QQ[x,y,h] with disk degree and h degree each at most 3.
# Once restricted to a disk ray, x instead denotes rho and y is zero.
sc=lambda v:v
def scalar(v):
    if isinstance(v, F):return sc(v)
    if isinstance(v,int):return sc(F(v))
    return v
def nonzero(v):
    if isinstance(v,F) or isinstance(v,int):return v!=0
    return not v.is_zero()
class Jet:
    def __init__(self,expr):
        if isinstance(expr,Jet): self.map=expr.map
        elif isinstance(expr,dict): self.map={k:scalar(v) for k,v in expr.items() if nonzero(v)}
        else: self.map={(0,0,0):scalar(expr)} if nonzero(expr) else {}
    def const(self):return self.map.get((0,0,0),sc(F()))
    def __add__(self,other):
        out=dict(self.map)
        for k,v in Jet(other).map.items(): out[k]=out.get(k,0)+v
        return Jet(out)
    __radd__=__add__
    def __neg__(self):return Jet({k:-v for k,v in self.map.items()})
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return other+(-self)
    def __mul__(self,other):
        out={}
        rows=Jet(other).map.items()
        for (a,b,c),u in self.map.items():
            for (i,j,k),v in rows:
                if a+b+i+j>3 or c+k>3: continue
                key=(a+i,b+j,c+k)
                out[key]=out.get(key,0)+u*v
        return Jet(out)
    __rmul__=__mul__
    def __truediv__(self,other):
        t=Jet(other)
        scalar=t.const()
        assert (scalar>0 or scalar<0)
        p=1-t*(1/scalar)
        # The exact constant of 1 - t/t(0) is zero for every member.
        p.map.pop((0,0,0),None)
        inv=Jet(1)
        for k in range(6): inv=1+p*inv
        return self*inv*(1/scalar)
    def d(self,j):
        out={}
        for k,v in self.map.items():
            if k[j]:
                l=list(k)
                l[j]-=1
                out[tuple(l)]=k[j]*v
        return Jet(out)
    def ray(self,c,s):
        terms={}
        for (i,j,k),v in self.map.items():
            key=(i+j,0,k)
            terms[key]=terms.get(key,0)+v*sc(c**i*s**j)
        return Jet(terms)
    def coeff(self,j):
        assert all(y==0 for (x,y,h) in self.map)
        return Jet({(0,0,h):v for (x,y,h),v in self.map.items() if x==j})

def shape(name):
    assert data('_'+name+'_basis/_NFP','q')==[(2,)]
    coeffs=data('_'+name+'_lmn','d')
    modes=data('_'+name+'_basis/_modes','qqq')
    # Exact Cartesian disk coefficients, grouped by signed toroidal harmonic.
    pol={}
    for (c,),(l,m,n) in zip(coeffs,modes,strict=True):
        a=abs(m)
        assert l>=a and (l-a)%2==0
        for b in range((l-a)//2+1):
            degree=l-2*b
            if degree>3: continue
            # rho^(2e) times the real or imaginary part of (x+i*y)^a.
            e=(degree-a)//2
            zernike=(-1)**b*comb(l-b,b)*comb(l-2*b,e)
            for j in range(int(m<0),a+1,2):
                w=F(c)*zernike*comb(a,j)*(-1)**(j//2)
                for i in range(e+1):
                    key=(degree-j-2*i,j+2*i,0)
                    table=pol.setdefault(n,{})
                    table[key]=table.get(key,0)+w*comb(e,i)
    return {n:Jet(table) for n,table in pol.items()}

r,z=shape('R'),shape('Z')
def evaluate(table,c,s):
    answer=Jet(0)
    for n,v in table.items():
        # angle t=2*zeta. Vary zeta by h, keeping disk labels fixed.
        co,si=1,0
        for j in range(abs(n)): co,si=co*c-si*s,si*c+co*s
        trig={}
        for j in range(4):
            trig[0,0,j]=(co if n>=0 else si)/F(factorial(j))
            co,si=-2*abs(n)*si,2*abs(n)*co
        answer+=v*Jet(trig)
    return answer

def geometry(t_cos,t_sin,delta=None):
    global sc
    sc=lambda v:v
    x,z0=evaluate(r,t_cos,t_sin),evaluate(z,t_cos,t_sin)
    if delta is not None:
        sc=lambda v: arb(v.numerator)/v.denominator
        # Independent interval errors in the local Taylor coefficients of R,Z.
        # No common signs assumed, even within one local coordinate jet.
        from flint import arb
        def enclose(p):
            m={k:arb(v.numerator)/v.denominator for k,v in p.map.items()}
            for a in range(4):
                for b in range(4-a):
                    for j in range(4-a-b):
                        m[a,b,j]=m.get((a,b,j),arb(0))+arb(0,delta)
            return Jet(m)
        x,z0=enclose(x),enclose(z0)
    # X_x,X_y,X_zeta in orthonormal cylindrical components.
    dX=[(x.d(j),x if j==2 else Jet(0),z0.d(j)) for j in range(3)]
    det=sum(dX[0][i]*(dX[1][(i+1)%3]*dX[2][(i+2)%3]-dX[2][(i+1)%3]*dX[1][(i+2)%3]) for i in range(3))
    J=det/2
    assert J.const()>0
    def ray(c,s):
        e,f,Y=[[v.ray(c,s) for v in vec] for vec in dX]
        radial=[sc(c)*a+sc(s)*b for a,b in zip(e,f)]
        pol=[sc(c)*b-sc(s)*a for a,b in zip(e,f)]
        def product(v,w):
            return sum(a*b for a,b in zip(v,w))/J.ray(c,s)
        H,T,K,A=product(Y,Y),product(radial,Y),product(pol,Y),product(pol,pol)
        h=H.coeff(0)
        k=K.coeff(0)
        t=T.coeff(0)
        l=t.d(2)-H.coeff(1)
        return (A.coeff(0)-k*k/h, K.coeff(1)+k*l/h, H.coeff(2)-l*l/h,
                (t*l/h-T.coeff(1))/2, h)
    # Two perpendicular directions suffice for every poloidal average.
    vals=[ray(F(3,5),F(4,5)),ray(-F(4,5),F(3,5))]
    a,b,g,R,H=[(x+y)/2 for x,y in zip(*vals)]
    assert H.const()>0 and a.const()>0
    return J.const(),H.const(),1/a.const(),(g-b*b/a+R.d(2)).const()

points=[(F(1),F(0)),(F(0),F(1)),(F(-1),F(0)),(F(3,5),F(4,5))]
matrix=[geometry(*p) for p in points]
def term(p):
    ans=F(1)
    for i,k in enumerate(p):
        ans*=matrix[i][k]*(-1)**sum(l>k for l in p[:i])
    return ans
D=sum(map(term,permutations(range(4))))
assert D
print("Exact determinant sign",1 if D>0 else -1)
print("Numerator and denominator bit lengths",abs(D.numerator).bit_length(),D.denominator.bit_length())
scale=10**15
print("Integer lower and upper bounds times 10^-15",D*scale//1,1+(D*scale//1))
assert -3898239143035 < D*scale < -3898239143034

if len(sys.argv)==3:
    from flint import ctx, arb, arb_mat
    ctx.prec=192
    scale=int(sys.argv[2])
    rad=arb(10)**(-scale)
    boxes=[geometry(*p,delta=rad) for p in points]
    det=arb_mat(boxes).det()
    print('Taylor coefficient radius 10^(-%d) m, interval determinant'%scale,det)
    print('determinant bounds',det.lower(),det.upper())
    assert det>arb('-.0063') and det<arb('-.0015')
