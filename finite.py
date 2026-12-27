"""Threshold diagnostics at finite n using a complex resultant jet.
Requires Python 3.11 and python-flint. The truncation error of the
quadrature is not bounded by these tests.
"""
from math import comb
import sys
from flint import arb, acb, ctx, acb_poly, fmpz_poly


def field_zero(n):
    # Initial condition from the first three displacements.
    z = acb("6.89401213555388623079","7.40415182007726656014")
    h = 1/arb(n).sqrt()
    u1 = 3*z*z/20-arb(8)/5
    u2 = 171*z**3/11200-96*z/175
    u3 = 99*z**4/112000-33*z**2/350+arb(208)/375
    z += h*(u1+h*(u2+h*u3))
    for _ in range(16):
        s = (4+h*z)/n
        a,b = acb(0),acb(0)
        for j in range(n//2+1):
            v = -arb(j*(n-j))/2
            c = comb(n,j)*(2 if 2*j<n else 1)*(s*v).exp()
            a += c
            b += c*v
        step = n*a/(h*b)
        z = (z-step).mid()
        if abs(step)<arb("1e-48"):
            return z
    raise ArithmeticError("Newton")


def basis(n):
    # F=H(X+1/X)*X^floor(n/2) times (X+1) if n is odd, up to scaling.
    m = n//2
    x = fmpz_poly([0,1])
    left = fmpz_poly([2-n%2])
    cur = x-n%2
    polys = [fmpz_poly([1]),cur]
    for j in range(2,m+1):
        left,cur = cur,x*cur-left
        polys.append(cur)
    return [acb_poly(p*comb(n,m-j)) for j,p in enumerate(polys)]


def log2(w):
    return 2*w[2]/w[0]-(w[1]/w[0])**2


def disc2(f):
    # Return the second s derivative of log disc(H).
    m = f[0].degree()
    a = acb(0)
    g = [u.derivative()*(arb(1)/m) for u in f]
    for j in range(m-1,0,-1):
        c = [u[j]-v[j-1] for u,v in zip(f,g)]
        rem = []
        for h in range(3):
            w = f[h]-g[h].left_shift(1)
            for i in range(h+1):
                w -= g[i]*c[h-i]
            rem.append(w.truncate(j))
        b = [w[j-1] for w in rem]
        a += j*log2(b)
        q = []
        inv = 1/b[0]
        for h in range(3):
            w = rem[h]
            for i in range(h):
                w -= q[i]*b[h-i]
            y = w*inv
            y[j-1] = 1 if h==0 else 0
            q.append(y)
        f,g = g,q
    return a


def curvature(n,polys,z):
    m = n//2
    s = (4+z/arb(n).sqrt())/n
    q = s.exp()
    f = [acb_poly([]) for _ in range(3)]
    for j,p in enumerate(polys):
        r = -arb((m-j)*(n-m+j))/2
        term = p*(s*r).exp()
        f[0] += term
        f[1] += term*r
        f[2] += term*(r*r/2)
    S = 2*disc2(f)+log2([p(2) for p in f])+(1+2*(n%2))*log2([p(-2) for p in f])
    return (S+comb(n,2)*q/(q-1)**2)/n**3


def averages(n,z,N):
    x,y = z.real,z.imag
    pol = basis(n)
    H,Q = arb(0),acb(0)
    for k in range(N//2):
        u = (arb.pi()*(2*k+1)/(2*N)).cos()
        Z = acb(x,y*u)
        g2 = curvature(n,pol,Z)+1/(Z-z)**2+1/(Z-z.conjugate())**2
        H += (1-u*u)*g2.real
        Q += acb(g2.real,u*g2.imag)
    return H*y*y/N, Q*2/(n*N)


def run(n,N,bits):
    ctx.prec = bits
    z = field_zero(n)
    H,Q = averages(n,z,N)
    if H.rel_accuracy_bits()<60 or Q.rel_accuracy_bits()<60:
        raise ArithmeticError(("precision",n,bits,H.str(5),Q.str(5)))
    zeta = arb("-2.338107410459767038489197252446735440638540145672")
    S = H-zeta*(n*z.imag**2/4).root(3)*Q.root(3).real-arb(3)/2
    S += 2*zeta**2/(15*H.root(3))
    S += (3*zeta**3/175-arb(9)/560)/H
    print(n,N,z.str(12,radius=False),H.str(14,radius=False),S.str(14,radius=False),flush=True)
    return float(S)


# Table in orders.txt of the companion paper on Toeplitz minors.
REFERENCE = [None]*4+[3,3,4,4,5,5,6,6,7,7,7,8,8,8,9,9,9,10,10,10,10,11,11,11,12,12,12,12,13,13,13,13,14,14,14,14,15,15,15,15,16,16,16,16,17,17,17,17,17,18,18,18,18,19,19,19,19,19,20,20,20]


def main():
    mismatch = []
    worst = 0
    for n in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(4,65)):
        a = run(n,24,256+8*n)
        b = run(n,48,320+9*n)
        worst = max(worst,abs(a-b))
        if n<len(REFERENCE) and int(b)!=REFERENCE[n]:
            mismatch.append((n,int(b),REFERENCE[n]))
    print("largest mesh change",worst)
    print("different floors (n, predicted, exact)",mismatch)


if __name__=="__main__":
    main()
