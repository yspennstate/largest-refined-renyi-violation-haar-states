"""Exact proof of the order-22 inequalities. Python 3.10+, standard library.

All polynomial lists are in ascending order. Every sign check is rational.
There are no network or file reads. Run without arguments to print JSON.
"""
from fractions import Fraction as F
from math import comb, lcm
import json

P = 22
TERMS = 20

def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)

def add(*polys):
    return [sum(a[j] for a in polys if j < len(a))
            for j in range(max(map(len, polys)))]

def scale(k, a):
    return [k*x for x in a]

def mul(a, b):
    q = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            q[i+j] += x*y
    return q

def euler(a):
    return [i*x for i,x in enumerate(a)]

def val(a, x):
    s = F(0)
    for v in reversed(a):
        s = s*x+v
    return s

def moments(p):
    # Differentiate before specializing the order. The last moment
    # coefficient vanishes but its first derivative is nonzero.
    z, a = [F(1)], [F(0)]
    for j in range(p+1):
        r = F((p-j-1)*(p-j), (j+2)*(j+1))
        dr = F(2*p-2*j-1, (j+2)*(j+1))
        z.append(z[-1]*r)
        a.append(a[-1]*r+z[-2]*dr)
    check(z[p] == z[p+1] == a[p+1] == 0 and a[p] > 0, "termination")
    check(all(z[j] == F(comb(p,j)*comb(p,j+1),p)
              for j in range(p)), "Narayana cross-check")
    check(sum(z) == F(comb(2*p,p),p+1), "Catalan cross-check")
    check(a[p] == F(1,p*(p+1)), "last derivative")
    return z[:-1],a[:-1]

Z,A = moments(P)
U,V = euler(Z),euler(A)
W,X = euler(U),euler(V)
# G''(t) = 4*N(c)/Z(c)^3, c=exp(-2t)
N = add(mul(add(mul(W,Z),scale(-1,mul(U,U))),Z),
        scale(-P,add(mul(X,mul(Z,Z)),scale(-1,mul(W,mul(A,Z))),
                     scale(-2,mul(U,mul(V,Z))),scale(2,mul(A,mul(U,U))))))
while N and N[-1] == 0:
    N.pop()

def slope(c):
    z,a,u,v = (val(h,c) for h in (Z,A,U,V))
    return -1-2*(u/z-P*(v*z-u*a)/z**2)

def transform(poly, lo, hi):
    # Coefficients of (1+t)^n poly((lo+hi*t)/(1+t)).
    # Clear denominators with a common positive multiplier.
    n = len(poly)-1
    d = lcm(lo.denominator, hi.denominator)
    m = lcm(*(z.denominator for z in poly))
    L,H = int(lo*d),int(hi*d)
    out = [0]*(n+1)
    for j,v in enumerate(poly):
        c = int(m*v)*d**(n-j)
        for i in range(j+1):
            b = c*comb(j,i)*L**(j-i)*H**i
            for h in range(n-j+1):
                out[h+i] += b*comb(n-j,h)
    check(F(out[0],m*d**n)==val(poly,lo), "lower endpoint")
    check(F(out[-1],m*d**n)==val(poly,hi), "upper endpoint")
    check(F(sum(out),m*(2*d)**n)==val(poly,(lo+hi)/2), "midpoint")
    return out

def sign_certificate(lo,hi,sign):
    coeff = transform(N,lo,hi)
    check(all(sign*v>0 for v in coeff), "polynomial sign")
    return dict(interval=[str(lo),str(hi)],sign=sign,count=len(coeff))

def small_log(x):
    check(1 <= x <= 2,"range reduction")
    z = (x-1)/(x+1)
    s = 2*sum(z**(2*j+1)/(2*j+1) for j in range(TERMS))
    rem = 2*z**(2*TERMS+1)/((2*TERMS+1)*(1-z*z))
    return s,s+rem

def log_interval(x):
    check(x>0,"positive log argument")
    k = x.numerator.bit_length()-x.denominator.bit_length()
    b = x/F(2)**k
    if b<1:
        k -= 1
        b *= 2
    l,h = small_log(b)
    l2,h2 = small_log(F(2))
    return (l+min(k*l2,k*h2), h+max(k*l2,k*h2))

def gap(c,d):
    # G(-log(c)/2)-G(-log(d)/2), one combined logarithm.
    z,w = val(Z,c),val(Z,d)
    a,b = val(A,c),val(A,d)
    x,y = log_interval(c*z*z/(d*w*w))
    t = P*(a/z-b/w)
    return x/2-t, y/2-t

def fixed(q,digits=12):
    sign = "-" if q < 0 else ""
    a = str(abs(q)).zfill(digits+1)
    return sign+a[:-digits]+"."+a[-digits:]

def outward(interval):
    x,y = interval
    check(x<=y,"order")
    return [fixed((10**12*x)//1),fixed(-((-10**12*y)//1))]

def certificate():
    zero,k,w,r = F(1),F(13,14),F(1,182),F(25,338)**2
    lo,hi,mid = F(1,13**2),F(1,14**2),F(16,17)**2
    signs = [sign_certificate(mid,zero,1),sign_certificate(hi,lo,-1)]
    check(slope(zero)==0, "evenness")
    check(0<slope(w)<F(12,10000) and slope(r)<0,"peak")
    check(r<w and (F(338,25)**2)<182*(1+F(3,1000))**2, "bracket width")
    check(gap(w,zero)[0]>F(2,5), "strict violation")
    check(0<gap(k,zero)[0]<=gap(k,zero)[1]<F(15,100000), "candidate cost")
    check(gap(mid,zero)[0]>F(31,100000),"middle exclusion")
    check(min(gap(w,j)[0] for j in [lo,hi])>F(31,100000),"outer exclusion")
    check(2*(F(15,100000)+F(12,10000)*F(3,1000)) < F(31,100000), "total slack")
    check(13*F(16,17)>12 and 14*F(17,16)<15,"dimension exclusion")
    pairs = {"G(w)-G(0)":(w,zero),"G(k)-G(0)":(k,zero),
             "G(u)-G(0)":(mid,zero),"G(w)-G(log13)":(w,lo),
             "G(w)-G(log14)":(w,hi)}
    objective = {name:outward(tuple(2*z for z in gap(c,d)))
                 for name,c,d in [("13,14",k,w),("13,13",zero,lo),("14,14",zero,hi)]}
    check(gap(k,w)[1]<min(gap(zero,t)[0] for t in (lo,hi)), "balanced control")
    return dict(order=P,degree=len(N)-1,log_terms=TERMS,curvature=signs,
                derivatives={"w":outward([slope(w)]*2),"v":outward([slope(r)]*2)},
                comparisons={j:outward(gap(c,d)) for j,(c,d) in pairs.items()},
                centered_defects=objective)

if __name__ == "__main__":
    print(json.dumps(certificate(),indent=2,sort_keys=True))
