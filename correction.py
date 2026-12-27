"""Diagnostics for the next logarithmic and regular corrections.

Run with constant_term.py next to this file. All extrapolations and
quadratures here are numerical checks, without rigorous error bounds.
"""
import sys
from mpmath import mp
from constant_term import m, jets, coeff, functional, x, y, z, v as V, v1 as V1, e2, e3, e4

pi = +mp.pi
c = mp.sqrt(3)/(8*pi)

# A'_1,...,A'_4 and B'_1,B'_2. See the saddle expansion in the paper.
a1p = 3/(160*mp.sqrt(c))
a2p = m(3)/128
a3p = -3*mp.sqrt(c)/160
a4p = -9*c/256
b1p = mp.sqrt(c)*(-m(1)/160+mp.sqrt(3)*pi/240)
b2p = 3*c/640
a40 = 45*c**m("1.5")/4096
b20 = c**m("1.5")*(-m(9)/256-mp.sqrt(3)*pi/384)


def continuum(order):
    mp.dps = 70
    root=mp.findroot(lambda x:x-mp.coth(x),1)
    points,weights=mp.gauss_quadrature(order,'legendre')
    integrals=[m(0)]*2
    for node,weight in zip(points,weights):
        z=(1+node)*pi/4
        a=root*mp.sin(z)
        b=mp.sqrt(2*a*mp.coth(2*a)-a*a-1)
        A=a+1j*b
        D=2/(1-A*A)-2
        G=A*A/4
        S=mp.log(2)-mp.log(1-A*A)/2-A*A/2
        v=S.imag/pi
        b_a=(mp.coth(2*a)-2*a/mp.sinh(2*a)**2-a)/b
        jac=a/(2*pi)*(D*(1+1j*b_a)).imag*root*mp.cos(z)
        A1=a/(2*D)
        a1,b1=A1.real,A1.imag
        D1=4*A*A1/(1-A*A)**2-m(1)/2
        A2=(a1/2-D1*A1)/D
        a2,b2=A2.real,A2.imag
        D2=4*((A1**2+A*A2)/(1-A*A)**2+4*(A*A1)**2/(1-A*A)**3)
        A3=(a2/2-2*D1*A2-D2*A1)/D
        b3=A3.imag
        G1=-m(1)/16+A*A1/2
        G2=m(1)/32+(A1**2+A*A2)/2
        H=mp.arg(G)
        H1=(G1/G).imag
        H2=(G2/G-(G1/G)**2).imag
        Y=H/a
        Y1=(H1-a1*Y)/a
        Y2=(H2-a2*Y-2*a1*Y1)/a
        t0 = 1-A*A
        t1,t2,t3 = -2*A*A1,-2*(A1*A1+A*A2),-2*(3*A1*A2+A*A3)
        D3 = 2*(-6*t1**3/t0**4+6*t1*t2/t0**3-t3/t0**2)
        A4 = (A3.real/2-3*D1*A3-3*D2*A2-D3*A1)/D
        G3 = -m(6)/256+(3*A1*A2+A*A3)/2
        H3 = (G3/G-3*G1*G2/G**2+2*G1**3/G**3).imag
        Y3 = (H3-3*a1*Y2-3*a2*Y1-A3.real*Y)/a
        aa4 = (3*b2**2+4*b1*b3+b*A4.imag)/2
        bb2 = -b2*Y1-2*b1*Y2-b*Y3
        for j,(raw,K,Kp) in enumerate([(bb2,b20,b2p),(aa4,a40,a4p)]):
            integrals[j] += (raw-(K/mp.sqrt(v)+Kp)/v)*jac*weight*pi/4
    return [a-2*mp.sqrt(2)*K-Kp*mp.log(2) for a,K,Kp
            in zip(integrals,[b20,a40],[b2p,a4p])]


def small(n,jet,sq):
    # First derivatives of the velocity sums wrt the scaled perturbation.
    result = []
    for j in range(1,5):
        f = mp.factorial(j+1)
        result.append(f*(m(8)/5*jet[j+1]+3*(sq[j+1]-jet[j-1])/20))
    t = mp.sqrt(n)
    S = [2*n*t*a1p/3+2*t*b1p, n*a2p+mp.log(n)*b2p,
         2*t*a3p, mp.log(n)*a4p]
    return [4*(q-b) for q,b in zip(result,S)]


def limit(rows,rank,integrals):
    # Fit the summable cell remainders. Integer exponents start at 1,
    # half-integer exponents at 1/2.
    samples = rows[-rank:]
    D = [m(0),4*integrals[0]+m(1)/64,m(0),4*integrals[1]-m(3)/256]
    sums = [small(*item) for item in samples]
    for j in range(4):
        mat = mp.matrix([[1]+[(m(1)/r[0])**((1+(j%2))/2+h)
                             for h in range(rank-1)] for r in samples])
        D[j] += mp.lu_solve(mat, mp.matrix([r[j] for r in sums]))[0]
    return D


def averages(a):
    # Three arcsine averages of the value and derivatives.
    q = [m(1),x]
    for j in range(2,len(a)):
        q.append(((2*j-1)*x*q[-1]-(j-1)*(x*x+y*y)*q[-2])/j)
    first = mp.fsum(j*a[j]*q[j-1] for j in range(1,len(a)))
    second = mp.fsum(j*(j-1)*a[j]*(q[j-2]-1j*(q[j-1]-x*q[j-2])/y)
                    for j in range(2,len(a)))
    return first, second


def constants(rows,rank,integrals):
    deg = len(rows[0][1])
    a = coeff(rows,deg,rank)
    first,second = averages(a)
    D = limit(rows,rank,integrals)
    # Fix the affine term so that the divided logarithm has zero derivative.
    G = [0,-2*mp.re(1/z),e2,e3,e4]
    G.extend([mp.factorial(j)*(a[j]-2*mp.re(z**(-j))/j) for j in (5,6)])
    poly = [D[j-1]+3*j*(j+1)*G[j]/20-8*G[j+2]/5 for j in range(1,5)]
    J = functional([m(0),m(0)]+[p/mp.factorial(j) for j,p in enumerate(poly,2)])
    p = 3*z*z/20-m(8)/5
    q = 171*z**3/11200-96*z/175
    t = 99*z**4/112000-33*z*z/350+m(208)/375
    x1,y1,x2,y2,y3 = p.real,p.imag,q.real,q.imag,t.imag
    E0 = V*(y*y3+y1*y2)/2+V1*(x2*y*y+2*x1*y*y1+x*(y1*y1+2*y*y2))/4
    E0 += J-3*y*y*first/40
    M2 = V*(y1*y1+2*y*y2)/4+V1*(x1*y*y+2*x*y*y1+3j*y*y*y1/2)/4+y*y*second/4
    print("rank",rank,"D1,D2,D3,D4",*[mp.nstr(d,14) for d in D])
    print("E0",mp.nstr(E0,14),"M2",mp.nstr(M2,14),flush=True)
    return E0,M2


def main(N,deg):
    for order in (36,64):
        base = continuum(order)
        print("finite parts",order,*[mp.nstr(b,20) for b in base],flush=True)
    assert N>=64 and N%16==0
    u,w = [m(0)]*deg, [m(0)]*deg
    rows = []
    for k in range(N):
        p,q = jets(k,deg,deg+90)
        u,w = [a+b for a,b in zip(p,u)],[a+b for a,b in zip(q,w)]
        if (k+1)%(N//16)==0:
            rows.append((k+1,u,w))
    for rank in (6,9,12):
        constants(rows,rank,base)


if __name__=="__main__":
    main(*(map(int,sys.argv[1:]) if len(sys.argv)>1 else (96,128)))
