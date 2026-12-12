"""Deterministic polynomial audit in independent jets, including the symmetry-breaking phase."""
from sys import version
from pathlib import Path
import json
import sympy as s
if not __debug__:
    raise RuntimeError("Use Python without -O")
i=s.I
# Each barred expression has its own symbols. This is at least as general
# as specialization to conjugate pairs. q = exp(-i lambda z).
w,W,K,L,A,a,C,c,q,Q,lam=s.symbols('w wb K Kb sinXi sinXib cosXi cosXib q qb lam', nonzero=True)
# Spatial first derivatives of primitives. D = (d/dw,d/dwb,d/dz).
dxi=(K,w*W/K,0)
dxib=(w*W/L,L,0)
jets={w:(1,0,0),W:(0,1,0),K:(0,W/K,0),L:(w/L,0,0),
      A:tuple(C*j for j in dxi),C:tuple(-A*j for j in dxi),
      a:tuple(c*j for j in dxib),c:tuple(-a*j for j in dxib),
      q:(0,0,-i*lam*q),Q:(0,0,i*lam*Q)}
def d(f,j):
    return sum(s.diff(f,t)*v[j] for t,v in jets.items())
def grad(f):
    u,v=d(f,0),d(f,1)
    return s.Matrix([u+v,i*(u-v),d(f,2)])
U=i*q*A/(2*K)
V=-i*Q*a/(2*L)
X=(q*C+Q*c)/2
Y=(q-Q)/(2*i)
B=s.Matrix([(U+V)/2,(U-V)/(2*i),X/lam])
psi=(X*X+Y*Y)/2
p=-psi/lam**2
db=s.Matrix.hstack(*(grad(b) for b in B)).T
curl=s.Matrix([db[2,1]-db[1,2],db[0,2]-db[2,0],db[1,0]-db[0,1]])
force=curl.cross(B)-grad(p)
div=db.trace()
results={}
def check(name,expr):
    num,den=s.fraction(s.cancel(expr))
    # Monomial denominators only, involving nonzero K,Kbar,lambda and numbers.
    assert den.free_symbols <= {K,L,lam} and len(s.Add.make_args(s.expand(den)))==1
    rest=s.expand(num).subs({A**2:1-C**2,a**2:1-c**2}).expand()
    assert rest==0, (name,rest)
    results[name]="0"
for j,label in enumerate("xyz"):
    check("MHS force "+label,force[j])
check("divergence",div)
check("B dot grad psi (also boundary numerator)",B.dot(grad(psi)))
check("B dot grad Y",B.dot(grad(Y))+X*(q+Q)/2)
check("B dot grad X",B.dot(grad(X))-Y*(q+Q)/2)
check("toroidal numerator", (U*K-V*L)/(2*i)-(q*A+Q*a)/4)
# Independent real identities. cx and sx are cos and sin xi,
# ch and sh are cosh and sinh nu, ct and st are cos and sin tau.
sx,cx,sh,ch,st,ct=s.symbols('sx cx sh ch st ct',real=True)
x=-sx*ch*ct+cx*sh*st
u=cx*ch*st-sx*sh*ct
T=cx*ch*ct+sx*sh*st
def trig(name,expr):
    rest=s.expand(s.expand(expr).subs({cx**2:1-sx**2,ct**2:1-st**2,ch**2:1+sh**2}))
    assert rest==0,(name,rest)
    results[name]="0"
trig("two circle coordinates",x*x+st*st-sx*sx-u*u)
trig("positive square-root radicand",T*T+x*x+st*st-ch*ch)
trig("dX/dxi plus T",cx*s.diff(x,sx)-sx*s.diff(x,cx)+T)
trig("dU/dtau minus T",ct*s.diff(u,st)-st*s.diff(u,ct)-T)
# Horizontal confocal coordinates and Jacobian. da/dsigma=b/h, db/dsigma=a/h.
b0,a0,m,n=s.symbols('b0 a0 m n',real=True)
G=b0*b0*m*m+a0*a0*n*n
h=a0*a0+b0*b0
J=s.Matrix([[b0*m/h,-a0*n],[a0*n/h,b0*m]])
assert s.cancel(J.det()-G/h)==0
assert s.simplify(J[:,0].dot(J[:,1]))==0
results['confocal determinant residual']="0"
results['confocal orthogonality residual']="0"
# K^2 - conjugate(omega)^2 = epsilon and omega K = sigma + i nu0
ww=a0*m+i*b0*n
kk=b0*m-i*a0*n
for name,expr in [('square root',kk**2-ww.conjugate()**2-(b0*b0-a0*a0)),
                  ('complex product',ww*kk-a0*b0-i*(b0*b0-a0*a0)*n*m)]:
    assert s.expand(s.expand(expr).subs(m*m,1-n*n))==0
    results[name]="0"
doc={"python":version.split()[0],"sympy":s.__version__,"seeds":[],
     "exact_residuals":results,"method":"exact polynomial numerators after analytic first derivatives"}
print(json.dumps(doc,indent=2,sort_keys=True))
