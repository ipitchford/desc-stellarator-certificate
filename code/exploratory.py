"""Optional floating-point exploration only. This calculation supplies no proof premise."""
import numpy as np, math, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import desc_data
def dat(name):
 rec=desc_data.load()['datasets'][name.lstrip('/')]
 return np.array(desc_data.get(name,rec['type']=='H5T_STD_I64LE'),dtype=float)
def pol(l,m):
 for k in range((l-m)//2+1):
  yield l-2*k,(-1)**k*math.comb(l-k,k)*math.comb(l-2*k,(l-m)//2-k)
def coeff(n):
 p=np.zeros((11,21,41))
 for a,(l,m,t) in zip(dat('_'+n+'_lmn'),dat('_'+n+'_basis/_modes').reshape(-1,3).astype(int)):
  for j,u in pol(l,abs(m)):p[j,m,t]+=a*u
 return p
def ang(t,n,mult=1):
 return np.array([(-j*mult) * (np.cos(j*t) if j<0 else np.sin(j*t)) if mult else (np.sin(-j*t) if j<0 else np.cos(j*t)) for j in np.r_[0:n+1,-n:0]])
def arr(p,N):
 z=np.zeros_like(p)
 if N==1:z[:10]=np.arange(1,11)[:,None,None]*p[1:]
 if N==2:z[:10]=p[1:]
 if N==0:z=p
 return np.einsum('abc,ad->dbc',z,np.array([np.pad(np.polynomial.chebyshev.poly2cheb([0]*a+[1]),(0,10-a)) for a in range(11)]))
if __name__=='__main__':
 print(dat('_Psi'),dat('_pressure/_params'),dat('_current/_params'))
 ns,ms,ps=61,90,112
 t=np.arange(ms)*2*np.pi/ms
 v=np.arange(ps)*2*np.pi/ps
 r=np.cos((np.arange(ns)+.5)*np.pi/(2*ns))[:,None,None]
 u=1.25663706127e-6
 def get(n):
  a=coeff(n)
  c=lambda j,k,l: np.einsum("ai,bj,ck,abc->ijk", np.cos(np.arange(11)[:,None]*np.arccos(r[:,0,0])),ang(t,10,k),ang(v,20,l),arr(a,j),optimize=True)
  w=arr(a,0); w[0,0,0]=0
  for d in [.15,.2,.25,.3,.4,.5]:
   print(n,d,'delta',*[round(np.sum(abs(w)*np.expm1(d*abs(k))),4) for k in [np.arange(11)[:,None,None],np.r_[0:11,-10:0][None,:,None],np.r_[0:21,-20:0][None,None,:]]])
  return c(0,0,0), c(1,0,0), c(2,1,0),c(0,0,2)
 R,A,C,E=get('R'); Z,B,D,F=get('Z'); la,unused,lr,lp=get('L'); lt=r*lr
 J=R*(B*C-A*D)
 def rng(**d):
  for k,x in d.items():print(k,np.min(x),np.max(x))
 rng(R=R,Z=Z,J=J,A=A,B=B,C=C,D=D,E=E,F=F,lt=lt,lp=lp,la=la)
 M=dat('_Psi')[0]/np.pi
 pct=np.polynomial.polynomial.polyval(r**2,dat('_pressure/_params'))
 ic=np.polynomial.polynomial.polyval(r**2,dat('_current/_params')[1:])
 U=(C*C+D*D)/J
 V=(E*C+F*D)/J
 av=lambda a:np.mean(a,(1,2),keepdims=True)
 iota=(u*ic/(2*np.pi*M)+av(lp*U-(1+lt)*V/r))/av(U)
 rng(iota=iota,U=av(U))
 cf=np.polynomial.chebyshev.chebfit(r[:,0,0]*r[:,0,0]*2-1,iota[:,0,0],14)
 print('iota cf',cf.tolist())
 br=M/J*((iota-lp)*r*C+(1+lt)*E)
 bz=M/J*((iota-lp)*r*D+(1+lt)*F)
 bp=M/J*(1+lt)*R
 K=np.sqrt(R*R+1.08*np.exp(1j*v));w=R*K-3
 q=np.exp(-3.5j*Z)
 H=1j*q*np.cos(w)/(2*K); X=-(q*np.sin(w)).real;Y=q.imag
 S=X**2+Y**2
 rng(K=K.real,xi=w.real,nu=w.imag,Br=br,Bz=bz,Bp=bp,er=br-H.real,ez=bz-X/3.5,ep=bp-H.imag,se=S-.49+24.5*u*pct,em=np.hypot(-X-.7*r*np.cos(t)[None,:,None],Y-.7*r*np.sin(t)[None,:,None]))
 rr=np.sqrt(.49-24.5*u*pct)
 rng(dx=X+rr*np.cos(t)[None,:,None],dy=Y-rr*np.sin(t)[None,:,None],uwall=(R[:1]**2),jp=J*bp,Jg=J*br)
