"""Reproducible all-point estimates. All comparisons performed on intervals or integers."""
import sys
from flint import ctx,arb
from pathlib import Path
if not __debug__:raise RuntimeError("Keep assertions enabled")
ctx.prec=160
raw=Path(sys.argv[1]).read_text().splitlines()
assert raw[0]=='dimensions 768 512 512'
d=dict((k,int(a)) for k,a in (row.split() for row in raw[1:]))
assert d['common_denominator']==2**50
d={k:arb(v)/2**50 for k,v in d.items()}
tab=Path(sys.argv[2]).read_text().splitlines()
rows=[[arb(int(q))/10**6 for q in t.split()] for t in tab[2::2]]
assert len(rows)==10 and all(len(row)==6 for row in rows)
assert [t.split(' sum')[0] for t in tab[1::2]]==['R 0','Z 0','R 1','Z 1','R 2','Z 2','R 3','Z 3','L 2','L 3']
pi=arb.pi()
N=(768,512,512)
def a(s):return arb(str(s))
def upper(name,x):
    print(name,'at most',str(int((x*10**14).upper().ceil().unique_fmpz()))+'e-14')
def transfer(x,degree,n,tail=0):
    beta=(pi*degree/n)**2/2
    assert beta<1
    return (x+2*tail)/(1-beta)
def real(k,ds):
    x=d[k]
    for n,d0 in zip(N,ds):x=transfer(x,d0,n)
    upper(k,x)
    return x
I=[real(k,(10,10,20)) for k in ('R','Z','A','B','C','D','E','F','Lt','Lp')]
R,Z,A,B,C,D,E,F,Lt,Lp=I
Rmin=2-real('R-2',(10,10,20))
Jmin=a('.1')-real('J-.1',(30,30,60))
Jmax=real('J',(30,30,60))
assert Rmin>a('1.31') and R<a('2.11') and Z<a('.224')
assert A<a('.34') and B<a('.257') and C<a('.311') and D<a('.213')
assert E<a('.46') and F<a('0.000015') and Lt<a('.365') and Lp<a('.76')
assert Jmin>a('.063') and Jmax<a('.136')
# Real part of J on strips of width 0.1, one coordinate at a time.
def reprod(i,j):
    x1,y1=rows[i][1:3]; x2,y2=rows[j][1:3]
    return x1*I[j]+x2*I[i]+x1*x2+y1*y2
def improd(i,j):
    x1,y1=rows[i][1:3]; x2,y2=rows[j][1:3]
    return (I[i]+x1)*y2+(I[j]+x2)*y1
loss=(R+rows[0][1])*(reprod(3,4)+reprod(2,5))+rows[0][1]*(B*C+A*D)+rows[0][2]*(improd(3,4)+improd(2,5))
upper('loss Re J .10',loss)
assert Jmin-loss>a('.02')
# Complex estimates. For d=.10 we may use total upper bounds at d=.25.
r,z,aa,bb,cc,dd,ee,ff,ll,lp=(row[5] for row in rows)
rho=a('.25').cosh()
assert rho<a('1.1') and a('.5').exp()<a('1.65')
V=cc**2+dd**2
W=rho*(7+lp)*V+(1+rho*ll)*(cc*ee+dd*ff)
assert W/a('.02')<600 and V/a('.02')<50
# Angular trapezoid tails on sampled radial rows, then radial sampling.
def alias(m):return 4*m/((a('.1')*512).exp()-1)
def rem(m,h,degree):return 2*m*(-a(h)*(degree+1)).exp()/(1-(-a(h)).exp())
Uerr=transfer(d['U-.6']+alias(50),185,768,rem(51,'.1',185))
assert (pi/768).sin()>a('.004')
moment=transfer(d['iota_moment']+alias(600)/a('.004'),326,768,rem(6010,'.1',326))
upper('mean U minus .6',Uerr);upper('iota moment',moment)
Umin=a('.6')-Uerr
delta=moment/Umin
upper('true reconstructed iota minus trial',delta)
assert Umin>a('.55') and delta<a('1e-7')
# One-coordinate strips of width .25. Conjugated real-section factors
# are analytically continued as reflected functions, not conjugated off the real.
x0,y0=rows[0][3:5]; yZ=rows[1][4]
rad=a('1.08')*a('.25').exp()
K2min=(Rmin-x0)**2-y0*y0-rad
assert K2min>a('.2')
K=(r*r+rad).sqrt()
imK=((2*(R+x0)*y0+rad)/2).sqrt()
imw=(R+x0)*imK+y0*K
qq=(a('3.5')*yZ).exp()
X=qq*imw.exp(); H=X/(2*K2min.sqrt())
upper('strip X',X);upper('strip horizontal field',H)
J=r*(bb*cc+aa*dd)
assert sum(aa0<50 for aa0 in [X+2,qq+2,(X*X+qq*qq+1)/24+1,
    a('.013')*(rho*(7+lp)*(cc+dd)+(1+rho*ll)*(ee+ff+r))+J*(H+X/a('3.5'))])==4
def err(k):
    x=d[k]
    for n in N:x=transfer(x,109,n,rem(50,'.25',109))
    upper(k,x)
    return x
dx,dy,pe,er,ez,ep=map(err,['dx','dy','mu_dp','er','ez','ep'])
assert dx<a('0.000036') and dy<a('0.000021')
mu=a('.00000125663706127')
assert pe/mu<a('.51')
M=a('.03944')/pi
b=((er*er+ez*ez+ep*ep).sqrt()+M*delta*(C*C+D*D).sqrt())/Jmin
upper('B common position',b)
assert b<a('.0001')
# derivative bound from 1-D Fourier tail on theta
def dif(x):
    q=(-a('.25')).exp()
    return 109*(x+rem(50,'.25',109))+100*q**110*(110-109*q)/(1-q)**2
assert dif(dx)<a('.004') and dif(dy)<a('.0024')
print('all assertions passed')
# Even function of rho and therefore critical at all multiples of pi/2 in alpha.
def deriv(m,B,d0):
    q=(-a('.1')).exp()
    e=rem(m,'.1',d0)
    j=d0+1
    return pi/4*(d0**2*(B+e)+e*(j*j+2*j*q/(1-q)+q*(1+q)/(1-q)**2))
slope=(deriv(6010,moment,326)+delta*deriv(51,Uerr,185))/Umin
upper('error of iota slope versus trial',slope)
assert slope<a('.0053')
# Inverse estimate and field transfer on disk radius .71
assert a('.8').sin()>a('.71')
bmax=((a('7.6')**2+a('1.08')**2).sqrt()+a('1.08'))/2
assert bmax.sqrt()<a('2.11')
assert ((a('4.4')**2+a('1.08')**2).sqrt()-a('1.08'))/2>a('1.31')**2
assert (a('1.08')/(2*a('2.2'))).asinh().exp()<a('1.28')
assert a('.54').cosh()<a('1.15') and (a('.54').sinh()**2+a('.71')**2).sqrt()<a('.92')
assert a('1.08')**2/(2*a('2.2')*a('4.4'))<a('.061')
assert (1-a('.71')**2).sqrt()>a('.704')
ds=(a('.000036')+a('.92')/a('.704')*a('.000021'))/(a('.704')-a('.71')*a('.061'))
dt=a('.000021')/a('.704')
dR=a('2.11')*a('1.28')/a('4.4')*ds
dz=dt/a('3.5')
assert (dR*dR+dz*dz).sqrt()<a('.000065')
dh=(a('.92')*a('1.003')*ds+a('1.15')*(dt+a('.75')*ds))/(2*a('1.31'))
change=(dh*dh+(a('.000036')/a('3.5'))**2).sqrt()
upper('distance of matched points',(dR*dR+dz*dz).sqrt())
upper('field distance at matched points',b+change)
assert b+change<a('.00018')
print('slope and matched bounds passed')
