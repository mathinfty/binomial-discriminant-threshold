"""Diagnostic for the constant D of the integer threshold.

Python 3.11 and mpmath. Numeric checks only. The tail fit is not a bound.
Pass number of zeros, series cutoff and working decimal precision.
"""
from decimal import Decimal as D, localcontext
import sys, math
from mpmath import mp

mp.dps = 70
m = mp.mpf
x = m("6.894012135553886230791483146688794993095354316024799517")
y = m("7.404151820077266560143887874750704220451738056354792088")
z = mp.mpc(x,y)
v = m("0.00890879881739624480289475322151505812218685433465")
v1 = m("0.00481161554345680988773018517803974218380242296523")
# Finite parts E_2,E_3,E_4* from critical_pearcey.py at 112 zeros, order 10.
e2, e3, e4 = map(m, ["-0.0232066532618952870", "-0.0187013844639013308",
                     "-0.0162162095223238774"])


def start(k,prec):
    # Solve F(0,w)=0 using its even power series and Newton.
    d = prec + math.ceil(2.6*(k+1))+40
    with localcontext() as c, mp.workdps(d+10):
        c.prec = d
        q0 = 2*mp.pi*(k+m(2)/3)/(3*mp.sqrt(3))
        w = D(str(m(16)/3*(3*q0/4)**m("0.75")))
        coeff = [D(1), D(str(-mp.sqrt(3)*mp.gamma(m(".75"))/(4*mp.gamma(m(".25")))))]
        for j in range(17*(k+1)+3*prec+120):
            coeff.append(3*coeff[j]/(16*(2*j+4)*(2*j+3)*(2*j+2)))
        for _ in range(16):
            t = w*w
            f, f1, f2 = coeff[-1],D(0),D(0)
            for a in reversed(coeff[:-1]):
                f2 = t*f2+2*f1
                f1 = t*f1+f
                f = t*f+a
            fw, fww = 2*w*f1, 2*f1+4*t*f2
            if abs(f/fw) < D(10)**(-prec-4):
                break
            w -= f/fw
        else:
            raise ArithmeticError("Newton failed")
        assert (-1)**(k+1)*fw>0
        assert abs(4*(3*m(str(w))/16)**(m(4)/3)/3-q0)<m(".5")
        return w,fww/(2*fw)


def jets(k,degree,prec):
    # Derivatives of a real zero w_k(Z). Put p=w'; the heat equation
    # and the third-order field equation close this pair of ODEs.
    w0,p0 = start(k,prec)
    with localcontext() as c:
        c.prec = prec
        w, p, v2, trace = [w0], [p0], [], []
        for j in range(degree):
            v2.append(sum(p[i]*p[j-i] for i in range(j+1)))
            trace.append(sum(w[i]*w[j-i] for i in range(j+1)))
            w.append(p[j]/(j+1))
            b = -3*w[j]/64-2*sum(p[i]*v2[j-i] for i in range(j+1))
            if j:
                b -= 3*p[j-1]/32
            p.append(b/(j+1))
        return ([m(str(t)) for t in v2], [m(str(t)) for t in trace])


def extrapolate(rows,j,rank):
    # If a tail starts at N^(-a), a=(j-3)/2 for p^2 and (j-5)/2 for w^2,
    # fit successive inverse powers. N is the number of zeros included.
    def fit(index,a):
        samples = rows[-rank:]
        mat = mp.matrix([[1]+[(m(1)/r[0])**(a+h) for h in range(rank-1)]
                         for r in samples])
        return mp.lu_solve(mat, mp.matrix([r[index][j] for r in samples]))[0]
    return fit(1,m(j-3)/2), (fit(2,m(j-5)/2) if j>=6 else 0)


def coeff(rows,degree,rank):
    # log G after division by the two closest simple zeros, modulo affine.
    a = [m(0),m(0),e2/2,e3/6,e4/24]
    err = m(0)
    for j in range(4,degree):
        if j<=21:
            b,t = extrapolate(rows,j,rank)
            err = max(err,abs(t)*10**j)
        else:
            b = rows[-1][1][j]
        a.append(4*b/(j+1))
    print("rank",rank,"max scaled trace residual (6..21)",mp.nstr(err,7))
    return [q + (2*mp.re(z**(-i))/i if i>=2 else 0) for i,q in enumerate(a)]


def functional(a):
    # Exact arcsine moments of powers of x+iyu from a Legendre recurrence.
    p,cur = m(1),x
    s = 0
    for j in range(2,len(a)):
        p,cur = cur,((2*j-1)*x*cur-(j-1)*(x*x+y*y)*p)/j
        s += a[j]*j*(x*p-cur)/2
    return s


def mapped(a):
    # Map the whole strip |Im Z| < Y to a unit disk by t=tanh(pi Z/(4Y)).
    # Compute powers of Z(t) by (1-t^2) d(Z^k)/dt = k*(4Y/pi)*Z^(k-1).
    Y = m("9.24")
    f = 4*Y/mp.pi
    N = len(a)
    old = [m(1)]+[m(0)]*(N-1)
    b = [m(0)]*N
    for k in range(1,N):
        new = [m(0)]*N
        for j in range(k,N,2):
            new[j] = (k*f*old[j-1]+(j-2)*new[j-2])/j
            b[j] += new[j]*a[k]
        old = new
    total = 0
    for j in range(N):
        u = mp.cos(mp.pi*(j+m(".5"))/N)
        t = mp.tanh((x+1j*y*u)/f)
        slope = mp.polyval([k*b[k] for k in range(N-1,0,-1)],t)
        total += u*mp.im((1-t*t)*slope/f)
    return y*total/(2*N)


def displacement():
    p = 3*z*z/20-m(8)/5
    q = 171*z**3/11200-96*z/175
    return v*(p.imag**2+2*y*q.imag)/4+v1*(p.real*y*y+2*x*y*p.imag)/4-m("1.5")


def main(N,degree,prec):
    if N%16 or N<64 or degree<32 or prec<degree+40:
        raise ValueError("N multiple of 16, N>=64, degree>=32, prec>=degree+40")
    rows = []
    v2, trace = [m(0)]*degree,[m(0)]*degree
    for k in range(N):
        u,w = jets(k,degree,prec)
        v2 = [p+q for p,q in zip(v2,u)]
        trace = [p+q for p,q in zip(trace,w)]
        if (k+1)%(N//16)==0:
            print("zeros",k+1,"last velocity coefficient times 10^j",
                  mp.nstr(u[-1]*10**(degree-1),6),flush=True)
            rows.append((k+1,v2,trace))
    for rank in (6,9,12):
        a = coeff(rows,degree,rank)
        for cut in [degree//2,degree*3//4,degree]:
            b = a[:cut+1]
            value,other = displacement()+functional(b),displacement()+mapped(b)
            print("degree",cut,"Taylor",mp.nstr(value,19),
                  "strip map",mp.nstr(other,19),flush=True)


if __name__ == "__main__":
    main(*(map(int,sys.argv[1:]) if len(sys.argv)>1 else (96,128,230)))
