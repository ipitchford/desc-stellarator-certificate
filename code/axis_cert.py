"""Fixed-foliation axis obstruction. Run with data/desc-h5-dump.json (bit-exact export of the DESC file) as the only argument."""
import sys, math, hashlib, subprocess, struct, tempfile
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import flint
from flint import arb, acb, ctx

if not __debug__:
    raise RuntimeError('Use Python with assertions enabled')
ctx.prec = 160
file = Path(sys.argv[1])
print('Python',sys.version.split()[0],'python-flint',flint.__version__,'bits',ctx.prec)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import desc_data
assert file.resolve() == desc_data.EXPORT.resolve()
print(desc_data.load()['h5dump_version'])  # h5dump version that produced the export
sha = desc_data.load()['source']['sha256']  # digest of the exported HDF5 file; export digest checked by desc_data
assert sha == 'cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f'
print('SHA256',sha)

def get(name, integer=False):
    data = desc_data.get(name, integer)
    return data if integer else tuple(map(F,data))

def modes(name):
    values=get(name+'/_modes',True)
    assert len(values)%3==0
    return list(zip(values[0::3], values[1::3],values[2::3],strict=True))

def ball(f):
    return arb(f.numerator)/f.denominator

def profile(name):
    assert modes('_'+name+'/_basis')==[(2*j,0,0) for j in range(11)]
    values=get('_'+name+'/_params')
    assert len(values)==11
    return values

assert [get('_'+n,True)[0] for n in ('L','M','N','NFP')]==[10,10,20,2]
p=profile('pressure')
c=profile('current')
assert c[0]==0
flux, = get('_Psi')
mu=F('0.00000125663706127')
q0=ball(flux)/(2*arb.pi())
cp=ball(mu*c[1])/(2*arb.pi())
pp=ball(mu*p[1])
print('Q(0), Cprime(0), mu pprime(0)', q0,cp,pp, flush=True)

# Evaluate angular zeroth and first derivatives at theta=h*pi/2, h=0,1.
# Coefficients labeled (name,j,h,dtheta,dzeta) at signed toroidal n.
def theta_factor(m,h,d):
    a=abs(m)
    return a**d*(1,0,-1,0)[(a*h+d-int(m<0))%4]

def zeta_factor(n,d):
    # n>=0 cosine, n<0 sine; differentiated in zeta, t=2*zeta.
    a=abs(n)
    phi=(d-int(n<0))%4
    return (-a if phi%2 else a), (2*a)**d*(1,-1,-1,1)[phi]

def prepare():
    polynomials=defaultdict(lambda:defaultdict(F))
    for name in ('R','Z'):
        assert get('_'+name+'_basis/_NFP',True)==(2,)
        for coeff,(l,m,n) in zip(get('_'+name+'_lmn'),modes('_'+name+'_basis'),strict=True):
            a=abs(m)
            assert 0<=a<=l<=10 and (l-a)%2==0 and abs(n)<=20
            for j in range(a,min(3,l)+1,2):
                k=(l-j)//2
                z=(-1)**k*math.factorial(l-k)//(math.factorial(k)*math.factorial((l+a)//2-k)*math.factorial((l-a)//2-k))
                for h in (0,1):
                    for dt in range(1+int(j!=0)):
                        for dz in range(3 if j==0 else (2 if j==1 or (j==2 and not dt) else 1)):
                            idx=(name,j,h,dt,dz)
                            key,val=zeta_factor(n,dz)
                            polynomials[idx][key]+=coeff*z*theta_factor(m,h,dt)*val
    return {k: [(n,ball(v)) for n,v in poly.items() if v] for k,poly in polynomials.items()}

polys=prepare()

def values(t):
    cs={0:1}
    for n in range(1,21):
        cs[n]=(t*n).cos()
        cs[-n]=(t*n).sin()
    return {k:sum(v*cs[n] for n,v in row) for k,row in polys.items()}

def jets(table,h):
    def r(j,dt=0,dz=0):
        return table['R',j,h,dt,dz]
    def z(j,dt=0,dz=0):
        return table['Z',j,h,dt,dz]
    r0,r1,r2,r3=(r(j) for j in range(4))
    z1,z2,z3=(z(j) for j in range(1,4))
    y1,y2,y3=(r(j,1) for j in range(1,4))
    w1,w2,w3=(z(j,1) for j in range(1,4))
    dr0,dr1,dr2=(r(j,0,1) for j in range(3))
    dz0,dz1,dz2=(z(j,0,1) for j in range(3))
    d0=z1*y1-r1*w1
    d1=2*z2*y1+z1*y2-2*r2*w1-r1*w2
    d2=3*z3*y1+2*z2*y2+z1*y3-3*r3*w1-2*r2*w2-r1*w3
    dd0=dz1*y1+z1*r(1,1,1)-dr1*w1-r1*z(1,1,1)
    J=r0*d0/2
    J1=(r1*d0+r0*d1)/2
    J2=(r2*d0+r1*d1+r0*d2)/2
    dJ=(dr0*d0+r0*dd0)/2
    assert J.real>0
    A=(y1*y1+w1*w1)/J
    K=(y1*dr0+w1*dz0)/J
    K1=(y2*dr0+w2*dz0+y1*dr1+w1*dz1-K*J1)/J
    H=(dr0*dr0+dz0*dz0+r0*r0)/J
    assert H.real>0
    H1=(2*(dr0*dr1+dz0*dz1+r0*r1)-H*J1)/J
    H2=(2*(dr0*dr2+dz0*dz2+r0*r2)+dr1*dr1+dz1*dz1+r1*r1-H*J2-H1*J1)/J
    # D = partial_theta^{-1} partial_zeta K
    D=(dr1*dr0+r1*r(0,0,2)+dz1*dz0+z1*z(0,0,2)-(r1*dr0+z1*dz0)*dJ/J)/J
    T=(r1*dr0+z1*dz0)/J
    U=(dr1*r1+dz1*z1+2*(dr0*r2+dz0*z2)-J1*T)/J
    R=(T*(D-H1)/H-U)/2
    return J,A,K,K1,H,H1,H2,D,R

def coefficients(t):
    table=values(t)
    rows=[jets(table,h) for h in (0,1)]
    a=sum(A-K*K/H for J,A,K,K1,H,H1,H2,D,R in rows)/2
    assert a.real>0
    c=sum(K1+K*(D-H1)/H for J,A,K,K1,H,H1,H2,D,R in rows)/2
    u=1/a
    v=sum(H2-(D-H1)**2/H for J,A,K,K1,H,H1,H2,D,R in rows)/2-c*c/a
    return rows[0][0],rows[0][4],u,v,(rows[0][8]+rows[1][8])/2

def integrands(t):
    J,H,U,V,R=coefficients(t)
    result=[]
    for n in range(4):
        c=(n*t).cos()
        s=(n*t).sin()
        result.extend([J*c,H*c,U*c,V*c+2*n*s*R])
    return result

if __name__=='__main__':
    N=2048
    sample=[sum(col)/N for col in zip(*(integrands(2*arb.pi()*j/N) for j in range(N)),strict=True)]
    print('Sample moments, in row major order',sample,flush=True)
    width=arb(1)/32
    nbins=256
    bound=[arb(0)]*16
    for j in range(nbins):
        h=arb.pi()/nbins
        vals=integrands(acb(h*(2*j+1)+arb(0,h),arb(0,width)))
        for k,z in enumerate(vals):
            assert z.is_finite()
            bound[k]=max(bound[k],abs(z).upper())
    assert all(x<120 for x in bound)
    print('Analytic strip bounds',bound,flush=True)
    tail=[2*x/((N*width).exp()-1) for x in bound]
    print('Quadrature errors',tail)
    data=[s+arb(0,t) for s,t in zip(sample,tail,strict=True)]
    matrix=flint.arb_mat(4,4,data)
    print(matrix)
    det=matrix.det()
    print("determinant",det,flush=True)
    assert -arb(2582)/10**8 < det < -arb(2581)/10**8
    J,H,U,V=data[:4]
    print('Enclosed means J, H, U, V',J,H,U,V)
    defect=J*pp+U*cp**2+V*q0**2
    print('Defect',defect)
    print('Necessary pressure slope change',-defect/(J*ball(mu)))
    assert arb(1199)/10**9 < defect < arb(1200)/10**9
    assert -arb(2673)/100 < -defect/(J*ball(mu)) < -arb(2672)/100
    a=arb(0,arb(1)/10000)
    robust=J*(1+a)*pp+U*((1+a)*cp)**2+V*((1+a)*q0)**2+H*q0**2*(1+a)*a
    print('Defect after relative 1e-4 changes, lower and upper',robust.lower(),robust.upper())
    assert robust>arb(2)/10**7
