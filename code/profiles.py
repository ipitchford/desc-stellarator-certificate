"""Continuum checks of flux, enclosed current, pressure and transform against matched exact surfaces."""
import sys
from pathlib import Path
from flint import arb,arb_series,arb_poly,ctx
from math import comb
from fractions import Fraction as F
# Share exact HDF5 readers and input constants, no reformatting.
from maketables import c,p,a,mu,flux,ball,cf
ctx.prec=384; ctx.cap=210
pi=arb.pi(); lam=arb('3.5'); eps=arb('1.08')
x=arb_series([0,1]); y=arb_poly([0,1])
s=x.asin()+3
f=((4*s*s+eps*eps)*(1-x*x)).rsqrt()
m=90
b=[arb(comb(2*j,j))/4**j for j in range(m+1)]
den=arb_poly([f[2*j]*b[j] for j in range(m)])
cur=y*arb_poly([f[2*j]*(b[j]-b[j+1])/2 for j in range(m)])+y*(1-y)*arb_poly([b[j]*(2*j+1)*b[j+1]/(lam*lam) for j in range(m)])
# Expanding angular mean of inverse square root in t.
q=1024
h=[(eps/2*(arb(4*j)/q).sin_pi()).cosh() for j in range(q)]
v=[1/u for u in h]
num=[]
for j in range(m):
    num.append(sum(v)*b[j]/q)
    v=[a1/(u*u) for a1,u in zip(v,h)]
num=arb_poly(num)
# 0.20 strip in zeta: abs(cosh(nu))>0.97.
assert (eps/2*arb('.40').sinh()).cos()>arb('.97')
assert 2*(arb(1)/arb('.97'))**(2*m)/( (arb('.2')*q).exp()-1)<arb('1e-77')
tail=arb('1e-20')
assert 2*(arb('.5')/arb('.95')**2)**m/(1-arb('.5')/arb('.95')**2)<tail
assert 4*(m+2)*arb('.5')**m<tail
t=y*arb_poly([ball(v) for v in a])
# exact wall k^2=.49
cor=F('.49')-sum(a)
t+=ball(cor)*y
def poly(cs):return arb_poly([ball(z) for z in cs])
def test(name,pol,extra,goal,segments=8):
    mx=arb(0)
    for j in range(segments):
        # map [-1,1] to one closed segment, sum absolute coefficients
        part=pol(arb_poly([arb(2*j+1)/(2*segments),arb(1)/(2*segments)]))
        w=sum(abs(a) for a in part.coeffs())+arb(extra)
        assert w<arb(goal),(name,w,goal)
        mx=mx.max(w)
    print(name,'enclosed below',goal,'ceil in 1e-16 units',int((mx*10**16).upper().ceil().unique_fmpz()))
P=den.integral()(t)*(pi/(2*lam))
test('flux [Wb]',P-ball(flux)*y,'1e-19','1e-12')
test('current [A]',cur(t)*(2*pi/ball(mu))-poly(c),'1e-12','1e-5')
test('pressure [Pa]',(arb('.49')-t)*(1/(2*lam*lam*ball(mu)))-poly(p),'0','1e-5')
G=arb_poly([0]);T0=arb_poly([1]);T1=2*y-1
for v0 in cf:
    G+=T0*ball(v0)
    T0,T1=T1,2*(2*y-1)*T1-T0
# D > 1/8 on t in [0,0.49]
test('trial minus exact iota',8*(G*den(t)-num(t)),'1e-17','0.00012')
test('slope in squared radius vs .50',G.derivative()-arb('.50'),'0','.22')
assert sum((k+1)*abs(j) for k,j in enumerate(a))+abs(cor)<1
assert sum(k*abs(u) for k,u in enumerate(c))<225000
assert sum(k*abs(u) for k,u in enumerate(p))<21000
z=arb('.5')/arb('.95')**2
assert 4*z**m*(m/(1-z)+z/(1-z)**2)<arb('1e-18')
test('derivative of 8 times transform numerator gap',8*(G*den(t)-num(t)).derivative(),'1e-13','.0016')
test('derivative of denominator',den(t).derivative(),'1e-13','.048')
