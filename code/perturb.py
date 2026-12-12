"""Exact rational upper bounds for the sample deterministic perturbation budgets."""
from fractions import Fraction as F
from math import ceil
a,c,h,z,J,M,B,u=map(F,('.427','.378','.461','2.17','.063','.01256','.51','.55'))
assert a*a>F('.34')**2+F('.257')**2 and c*c>F('.311')**2+F('.213')**2
assert z*z>F('2.11')**2+h*h and M>F('.03944')/F('3.14159')
def budget(e,l,f,i,p):
    dj=e*a*c+(F('2.11')+e)*(e*(a+c)+e*e)
    j=J-dj
    assert j>0
    U=(J*u-2*c*e-e*e)/(J+dj)
    # Compare J/(J+dj) against its value at the lower bound J.
    assert U>0
    ds=7*e+l*(c+e)+F('1.365')*2*e+l*(z+2*e)
    db=(M*ds+B*dj)/j
    d=(F('0.00000125663706127')*(i+225000*f)/(F('6.28318')*(1-f))+db*(c+e)+B*e)/U
    field=(1+f)*(db+d*(c+e)/j)+B*f+F('.00018')
    print(*[str(v) for v in (e,l,f,i,p)],'-> position um, field uT, pressure microPa:',
          ceil((F('.000065')+e)*10**6),ceil(field*10**6),ceil((F('.00001')+p)*10**6))
    return field
for e,l,f,i,p in [('0','0','0',0,0),('0','0','0',100,0),('0','0','0',0,100),
                  ('.00001','.00001','.00001',10,10),('.0001','.0001','.0001',100,100),('.001','.001','.001',1000,1000)]:
    budget(F(e),F(l),F(f),F(i),F(p))
