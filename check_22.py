"""Cross-check the order-22 report from a second coefficient formula and by integration.

No imports of certify_22.py. The quadrature is diagnostic only. Python 3.11+.
"""
import math
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path
import json,sys

def require(v,msg):
    if not v: raise ValueError(msg)

def moments(c):
    # Direct binomial coefficients and derivatives of the falling products.
    # This omits no endpoint term when the order is an integer.
    z=F(0);a=F(0);u=F(0);v=F(0)
    for i in range(23):
        if i<22:
            b=F(math.comb(22,i)*math.comb(22,i+1),22)
            d=b*sum(F(1,22-j)+F(1,21-j) for j in range(i))
        else:
            b=F(0)
            d=F(math.factorial(22)*math.factorial(21),math.factorial(22)*math.factorial(23))
        z+=b*c**i
        a+=d*c**i
        u+=i*b*c**i
        v+=i*d*c**i
    return z,a,u,v

def dec(x):
    return D(x.numerator)/D(x.denominator)

def profile(c):
    z,a,u,v=moments(c)
    return dec(c).ln()/2+dec(z).ln()-22*dec(a/z),dec(44*(v*z-a*u)/z**2-2*u/z-1)

def quadrature(c,n=800):
    r=math.sqrt(float(c))
    # Substitute y=(1-r)^2+4r sin^2(theta/2) in the MP density.
    # Gaussian quadrature of the second kind has nodes j*pi/(n+1).
    z=[];a=[]
    for j in range(1,n+1):
        t=j*math.pi/(n+1)
        y=(1-r)**2+4*r*math.sin(t/2)**2
        weight=2/(n+1)*math.sin(t)**2*y**21
        z.append(weight)
        a.append(weight*math.log(y))
    m=math.fsum(z)
    return math.log(r)+math.log(m)-22*math.fsum(a)/m

def controls():
    pts=dict(o=F(1),u=F(16,17)**2,k=F(13,14),w=F(1,182),
             a=F(1,169),b=F(1,196),v=F(25,338)**2)
    f={};s={};errors=[]
    for key,x in pts.items():
        f[key],s[key]=profile(x)
        errors.append(abs(float(f[key])-quadrature(x)))
    require(max(errors)<1e-12,"quadrature")
    return dict(comparisons={"G(k)-G(0)":f["k"]-f["o"],"G(w)-G(0)":f["w"]-f["o"],
        "G(u)-G(0)":f["u"]-f["o"],"G(w)-G(log13)":f["w"]-f["a"],
        "G(w)-G(log14)":f["w"]-f["b"]},derivatives={"w":s["w"],"v":s["v"]},
        centered_defects={"13,14":2*(f["k"]-f["w"]),"13,13":2*(f["o"]-f["a"]),
                         "14,14":2*(f["o"]-f["b"])}),max(errors)

def verify(oracle,stored):
    checks=0
    for group,d in oracle.items():
        require(set(stored[group])==set(d),"key mismatch")
        for label,x in d.items():
            l,r=map(D,stored[group][label])
            require(l<x<r and r-l==D("1e-12"),label)
            checks+=1
    return checks

def main():
    with localcontext() as c:
        c.prec=70
        oracle,e=controls()
        values=json.loads(Path(__file__).with_name('certificate_22.json').read_text('utf8'))
        n=verify(oracle,values)
        caught=0
        for group,row in oracle.items():
            for k in row:
                corrupt=json.loads(json.dumps(values))
                corrupt[group][k]=[str(D(q)+D("0.000001")) for q in corrupt[group][k]]
                try: verify(oracle,corrupt)
                except ValueError: caught+=1
                else:raise ValueError("negative control accepted")
        print("Intervals verified",n,"deliberate changes rejected",caught)
        print("MP quadrature at seven points, maximum difference",format(e,'.3g'))
        print("Independent centered minimum",str(oracle["centered_defects"]["13,14"])[:32])

if __name__=="__main__":main()
