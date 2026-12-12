"""Turn one checksum-pinned file into dyadic coefficient, profile and trigonometric intervals."""
import hashlib,subprocess,sys,struct,tempfile,collections,math,os
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx
if not __debug__: raise RuntimeError("Do not disable assertions")
ctx.prec=160
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import desc_data
# Exact values of the checksum-pinned DESC file (source SHA-256 cc8eb0bd...1f67f), from its bit-exact text export.
assert desc_data.load()['source']['sha256']=='cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f'
def get(name,integer=False):
    return desc_data.get(name,integer)
def modes(path):
    a=get(path+'/_modes',True)
    return list(zip(*[iter(a)]*3,strict=True))
def pol(l,m):
    assert l>=m and (l-m)%2==0 and l<=10
    for k in range((l-m)//2+1):
        yield l-2*k,(-1)**k*math.comb(l-k,k)*math.comb(l-2*k,(l-m)//2-k)
def trans(l,s):
    if not s:return l,1
    return (-l,-l*s) if l else (0,0)
def expand(name,d=0):
    res=collections.defaultdict(F)
    for coeff,(l,m,n) in zip(get('_'+name+'_lmn'),modes('_'+name+'_basis'),strict=True):
        assert abs(m)<=10 and abs(n)<=20
        a,u=trans(m,int(d==2)); b,v=trans(n,2*int(d==3))
        assert (m<0)^(n<0)==(name!='R')
        for j,z in pol(l,abs(m)):
            f=F(coeff)*u*v*z*(j if d==1 else 1)
            if not f:continue
            i=j-int(d in (1,2))
            assert i>=0 and (i-a-int(d in (1,2)))%2==0
            for k in range(i//2+1):
                res[i-2*k,a,b]+=f*math.comb(i,k)*int(1+(i!=2*k))/(2**i)
    return res
assert [get('_'+n,True)[0] for n in ('L','M','N','NFP')]==[10,10,20,2]
assert all(get('_'+c+'_basis/_NFP',True)==(2,) for c in 'RZL')
def profile(n):
    assert modes('_'+n+'/_basis')==[(2*i,0,0) for i in range(11)]
    return [F(x) for x in get('_'+n+'/_params')]
p=profile('pressure'); c=profile('current'); flux=F(get('_Psi')[0])
assert c[0]==0
mu=F('0.00000125663706127')
def ball(f):return arb(f.numerator)/f.denominator
def ev(cs,x):
    y=arb(0)
    for a in cs[::-1]:y=y*x+ball(a)
    return y
# Auxiliary polynomial in 2*rho^2-1 chosen numerically. Accuracy verified by the proof.
cf=list(map(F,('5.937909367242306','.2638213781050156','.01564497489747604','.000999624445918963','.00006256230363911614','-.00001295541931706614','-.0000007535165643765','-.00000003789625318522','.0000000007009693396','.0000000008870828884','.00000000004001437284','.00000000000206293319')))
assert abs(1-F(49,2)*mu*p[0]/F('.49')) < F('1e-9')
assert abs(-F(49,2)*mu*sum(p[1:])-F('.49')) < F('1e-9')
assert abs(mu*p[0]-F('.02'))<F('1e-11')
a=[-F(49,2)*mu*v for v in p[1:]]
assert a[0]-sum(abs(v) for v in a[1:])>F('.48')
assert a[0]-sum((k+1)*abs(v) for k,v in enumerate(a[1:],1))>F('.42')
assert F('.03943')<flux<F('.03944')
assert sum(abs(j)*F('1.1')**(2*k) for k,j in enumerate(c[1:]))*mu/(2*flux)<4
assert sum(abs(v)*F('1.65')**k for k,v in enumerate(cf))<7
assert sum(abs(v) for v in cf[1:])<F('.29')
assert a[0]-sum(abs(j)*F('1.1')**(2*k) for k,j in enumerate(a[1:],1))>F('.4')
assert sum(abs(v)*F("1.1")**(2*i) for i,v in enumerate(a))<F(".7")
assert sum(abs(v)*F("1.1")**(2*i) for i,v in enumerate(p))*mu<F(".1")
if __name__=='__main__':
    print('surface and auxiliary profile bounds passed')
    stream=open(sys.argv[1],'wb')
    na,nt,nv=map(int,sys.argv[2:5])
    assert not na%4 and not nt%2 and not nv%2
    Q=2**50
    def put(y):
        z=y*Q
        if isinstance(y,arb):
            lo=int(z.lower().floor().unique_fmpz()); hi=int(z.upper().ceil().unique_fmpz())
        else:lo=math.floor(z);hi=math.ceil(z)
        assert hi-lo<=2
        stream.write(struct.pack('<qq',lo,hi))
    stream.write(struct.pack('<qqq',na,nt,nv))
    put(ball(flux)/arb.pi()); put(F('1.08'))
    for j in range(20): put(F(1,math.factorial(j)))
    for name,der in [('R',0),('Z',0),('R',1),('Z',1),('R',2),('Z',2),('R',3),('Z',3),('L',2),('L',3)]:
        w=expand(name,der)
        print(name,der,'sum bounds at widths 0, .1 (real change, imaginary), .25 (real change, imaginary, total)')
        def show(y):
            print(int((y*1000000).upper().ceil().unique_fmpz()),end=' ')
        show(ball(sum(map(abs,w.values()))))
        for delta in [arb(1)/10,arb(1)/4]:
            for fn in (lambda t:t.cosh()-1,arb.sinh,arb.exp)[:2 if delta<.2 else 3]:
                fac=[fn(delta*h) for h in range(21)]
                vals=[sum(ball(abs(z))*fac[abs(k[d])] for k,z in w.items()) for d in range(3)]
                show(arb(max(int((v*10**14).upper().ceil().unique_fmpz()) for v in vals))/10**14)
        print()
        for i in range(11):
            for m in range(-10,11):
                for n in range(-20,21):put(w[i,m,n])
    for N,L,npts in [(nt,10,nt),(nv,20,nv//2+1)]:
        vals=[(arb(2*i)/N).sin_cos_pi() for i in range(N)]
        for i in range(npts):
            for k in range(-L,L+1):put(vals[abs(k)*i%N][int(k>=0)])
    for i in range(na//4):
        z=arb(2*i+1)/na
        r=z.cos_pi()
        for k in range(11):put((z*k).cos_pi())
        put(r*ev(a,r*r).sqrt());put(ev(c[1:],r*r)*ball(mu/(2*flux)))
        put(sum(ball(f)*(2*k*z).cos_pi() for k,f in enumerate(cf)))
        put(ball(mu)*ev(p,r*r))
    stream.close()
