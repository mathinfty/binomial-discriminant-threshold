"""Numerical diagnostics for the two-point contour and Airy threshold.

Run with Python 3.10+ and mpmath. All contour comparisons use an independent
Hermite recurrence, Gaussian moment determinants, or Chebyshev collocation.
These diagnostics are separate from the proof and are not interval bounds.
"""

from mpmath import mp as q

q.dps = 55
Z = q.airyaizero(1)
AP = q.airyai(Z,1)


def amp(r,x):
    return (2*q.pi)**q.mpf(".25") * q.exp(r*x*x/4) / q.root(r,12)


def adjacent(r,x,all_values=False):
    # Characteristic polynomials by the Jacobi recurrence, outside the
    # coefficient contours used in the proof.
    a,b = q.mpf(1),q.sqrt(r)*x
    arr = [a,b] if all_values else None
    c = q.sqrt(r)*x
    for j in range(1,r+1):
        a,b = b,(c*b-q.sqrt(j)*a)/q.sqrt(j+1)
        if all_values:
            arr.append(b)
    return arr if all_values else (a,b)


def moments():
    worst = q.mpf(0)
    for r in (1,2,3,7,12,20):
        mom = [q.mpf(1),q.mpf(0)]
        for k in range(2,2*r+1):
            mom.append(mom[k-2]*(k-1)/r)
        C = r**r*q.sqrt(r)/(q.factorial(r)*q.sqrt(r+1))
        H = q.det(q.matrix([[mom[i+j] for i in range(r)] for j in range(r)]))
        for z in (q.mpc("1.31","0.12"),q.mpf(".93"),q.mpc("2.07",".01")):
            y = [abs(z)**2*mom[i]+(z-q.conj(z))*mom[i+1]-mom[i+2]
                 for i in range(2*r-1)]
            h = q.det(q.matrix([[y[i+j] for i in range(r)] for j in range(r)]))/H
            a,b = adjacent(r,z)
            pred = q.re(q.conj(a)*b)/q.re(z)
            worst = max(worst,abs(C*h/pred-1))
    print("independent Gaussian Hankel sign and normalization, max relative error",
          q.nstr(worst,6))
    assert worst < q.mpf("1e-33")


def airy_shift(r,k):
    s = q.mpf(k) + q.mpf(".5")
    h = q.mpf(1)/q.root(r,3)
    b = s-h*Z*Z/20-h*h*Z*s/6
    # Newton uses the derivative of the monic characteristic polynomial.
    for step in range(5):
        x = 2+Z*h*h+b/r
        y,w = adjacent(r,x)
        if k==0:
            wprev = (q.sqrt(r)*x*y-q.sqrt(r+1)*w)/q.sqrt(r)
            b -= y/wprev
        else:
            b -= q.sqrt(q.mpf(r)/(r+1))*w/y
    abs_error = abs((b-s)+h*Z*Z/20+h*h*Z*s/6)
    # Inverting the radius must yield a common correction independent of k.
    x = 2+Z*h*h+b/r
    mass = r*(x/2)**2
    rst = mass-Z*q.root(mass,3)-s+2*Z**2/(15*q.root(mass,3))
    return abs_error*r, abs(rst-r)*r


def bounded_regimes(r):
    h = 1/q.root(r,3)
    first_error,shift_error,earlier = [q.mpf(0)]*3
    for z in [Z, q.mpc("-.5","-.1"), q.mpc("-1.5",".9"), q.mpf(".3")]:
        x = 2+z*h*h
        y = adjacent(r,x)
        first_error = max(first_error,*[abs(v/amp(r,x)-q.airyai(z)
                                             +h*(k+q.mpf(".5"))*q.airyai(z,1))
                                       for k,v in enumerate(y)])
    crit = []
    for b in (q.mpf(1),q.mpf("1.85"),q.mpc("1.1",".83"),
              q.mpc("1.51",".23"),q.mpc("1.8","-.37")):
        x = 2+Z*h*h+b/r
        y = adjacent(r,x,True)
        values = [v/(h*amp(r,x)*AP) for v in y[-2:]]
        shift_error = max(shift_error,*[abs(v-(b-k-q.mpf(".5")))
                                     for k,v in enumerate(values)])
        earlier = max(earlier,
                      max(abs(v)/(1+abs(j-r)) for j,v in enumerate(y))/abs(h*amp(r,x)*AP))
        prod = q.re(values[1]*q.conj(values[0]))
        crit.append(prod)
        assert (prod<0)==(b==1)
    return max(first_error/h**2,shift_error/h),earlier,crit[0]


def exterior(r):
    worst = q.mpf(0)
    for z in (q.mpc("-.001","1"),q.mpc(".2","-1.4"),q.mpc("1",".15")):
        x = 2+z/q.root(r,3)
        y = adjacent(r,x,True)
        w = x/2+q.sqrt(x*x/4-1)
        for k in (r,r+1):
            X = x*q.sqrt(q.mpf(r)/k)
            w = X/2+q.sqrt(X*X/4-1)
            pred = (2*q.pi*k)**(-q.mpf(".25"))/q.sqrt(1-w**-2)
            pred *= q.exp(k*(q.log(w)+(1+w**-2)/2))
            worst = max(worst,abs(y[k]/pred-1))
        assert max(abs(v) for v in y[:-1])<2*abs(y[-2])
    return worst


def turning():
    print("Airy first zero",q.nstr(Z,24))
    print("r  O(1) root residual*r  O(1) inverse residual*r  scaled Airy error"
          "  degree ratio  b=1 product  exterior error")
    for r in (64,512,4096):
        v1,v2 = map(max,zip(airy_shift(r,0),airy_shift(r,1)))
        e,q0,prod = bounded_regimes(r)
        sout = exterior(r)
        print(r,*(q.nstr(x,7) for x in [v1,v2,e,q0,prod,sout]))
        assert v1<10 and v2<10 and e<10 and q0<10 and sout<q.mpf(".1")


if __name__=='__main__':
    moments()
    turning()


def transport_check():
    # Independent collocation of the contour equation. Invert its linear
    # part on U_j, quadrature by distinct Gauss-Chebyshev nodes for the
    # empirical semicircle integral and the outer cosine projections.
    L = 19
    N = L+1
    K = 2*L+3
    ang = [q.pi*(2*j+1)/(2*N) for j in range(N)]
    us = [2*q.cos(a) for a in ang]
    vs = [2*q.cos(q.pi*j/K) for j in range(1,K)]
    weights = [2*q.sin(q.pi*j/K)**2/K for j in range(1,K)]
    ci = [[q.cos((j+1)*a)/N for a in ang] for j in range(L)]
    duv = [[1/(u-v) for v in vs] for u in us]
    y = q.mpf("2.03")

    def basis(x):
        b = [q.mpf(1),x]
        for j in range(L-2):
            b.append(x*b[-1]-b[-2])
        return b
    bu,bv = list(map(basis,us)),list(map(basis,vs))
    phi = q.mpf("0.027")
    tau = q.mpf("-0.011")
    eta = q.mpf("0.006")

    def g(z):
        return z**2*(q.mpf(".5")+z*(phi/6+z*(tau/24+eta*z/120)))
    def gp(z):
        return z*(1+z*(phi/2+z*(tau/6+eta*z/24)))
    def gpp(z):
        return 1+z*(phi+z*(tau/2+eta*z/6))

    def solve(rho):
        gamma = q.sqrt(rho)
        a,t,G = y/gamma,0,[q.mpf(0)]*L
        for step in range(35):
            gs = [q.fdot(G,w) for w in bv]
            residual = []
            for i,u in enumerate(us):
                p = q.fdot(G,bu[i])
                f = u+p
                h = q.j*gamma*f
                W = (g(t+h)-g(t)-h*gp(t))/rho
                D = [(p-v)*c for v,c in zip(gs,duv[i])]
                H = 2*q.fdot(weights,[q.log(1+d)-d for d in D])
                residual.append(W+(f*f-p*p)/2+H)
            Gnew = [q.fdot(row,residual) for row in ci]
            b = q.fdot(Gnew,basis(a))
            at,tt = y/gamma-q.re(b),gamma*q.im(b)
            err = abs(a-at)+abs(t-tt)+sum(abs(x-z) for x,z in zip(G,Gnew))
            a,t,G = at,tt,Gnew
            if err<q.mpf("1e-32"):break
        assert err < q.mpf("1e-20")
        return a,t

    h = [u/2 for u in us]
    rho = q.re(-q.j*y*q.fsum(u*gp(q.j*y*u) for u in h)/(2*N))
    Q = q.fsum((1+u)*gpp(q.j*y*u) for u in h)/N
    at,tt = solve(rho)
    dh = q.mpf("0.000002")
    ct = -rho*(solve(rho+dh)[0]-solve(rho-dh)[0])/(2*dh)
    c_pred = q.root(4*rho/y**2,3)/q.re(q.root(Q,3))
    print("collocation edge |a(rho)-2|",q.nstr(abs(at-2),6),
          "tilt",q.nstr(tt,10),"mass",q.nstr(rho,14))
    print("edge derivative test, direct -rho*a'",q.nstr(ct,16),
          "predicted",q.nstr(c_pred,16),"abs. error",q.nstr(abs(ct-c_pred),6))
    assert abs(at-2)<q.mpf("1e-15")
    assert abs(ct-c_pred)<q.mpf("1e-9")


if __name__=="__main__":
    transport_check()
