"""Independent finite-degree checks of the two optimized signed contacts.
The synthetic test differentiates the *undeformed* real-line integrals.
It uses exact Gaussian paths at a Hermite zero, no transport quadrature.
Requires mpmath. Run with Python 3.10+.
"""
import mpmath as m
m.mp.dps=45
zeta=m.airyaizero(1)
Lstar=3*zeta**3/175-m.mpf(9)/560

def rawzero(r,k):
    # Newton with probability-weighted Hermite functions, using their ratio.
    h=m.root(r,3)**(-1)
    a=k+m.mpf('.5')
    b=a-zeta**2*h/20-a*zeta*h*h/6
    for _ in range(4):
        x=2+zeta*h*h+b/r
        # ratios for monic polynomials for gaussian weight exp(-r t^2/2)
        ratio=x
        for j in range(1,r+k):
            ratio=x-m.mpf(j)/r/ratio
        b-=r*ratio/(r+k)
    x=2+zeta*h*h+b/r
    h0=r*(x/2)**2
    base=h0-zeta*m.root(h0,3)-a+2*zeta**2/(15*m.root(h0,3))
    lam=h0*(r-base)
    beta3=r*(b-a+zeta**2*h/20+a*zeta*h*h/6)
    expected=11*zeta**3/1400+m.mpf(9)/560-a*a/4
    return x,lam,beta3,expected

def J(r,v):
    result={}
    for j,c in v.items():
        result[j+1]=result.get(j+1,0)+c*m.sqrt(m.mpf(j+1)/r)
        result[j-1]=result.get(j-1,0)+c*m.sqrt(m.mpf(j)/r)
    return result

def add(*pairs):
    z={}
    for a,v in pairs:
        for j,c in v.items(): z[j]=z.get(j,0)+a*c
    return z

def op(r,v,pol):
    res={}
    for a in reversed(pol):
        res=add((1,J(r,res)),(a,v))
    return res

def neg(v,j):
    return {h:x for h,x in v.items() if h<j}

def exact_contact(r,k,x,d,y,B):
    # At the undeformed tilt put
    #   phi=e^{i delta P + delta^2 R} exp(-r u^2/2) [x^2-u^2].
    # y is the residual linear phase at the tuned point.
    # B is a coefficient for the monomial u^4 (or general even polynomial below).
    P=[0,m.j*(d*r*(x*x+2)+y),0,-m.j*d*r]
    R=[0,0,0,0,B*r]
    roots={r: m.mpf(k), r+1: m.mpf(1-k)}
    for j in range(r,r-9,-1):
        roots[j-1]=(x*roots[j]-m.sqrt(m.mpf(j+1)/r)*roots[j+1])/m.sqrt(m.mpf(j)/r)
    def evalq(j):
        v={j:1}
        first=op(r,v,P)
        v1=neg(add((-1,first)),j)
        v2=neg(add((-1,op(r,v,R)),(-m.mpf('.5'),op(r,first,P)),(-1,op(r,v1,P))),j)
        return [sum(roots[h]*a for h,a in u.items()) for u in [v,v1,v2]]
    a=evalq(r); b=evalq(r+1)
    signed=a[2]*b[0]+a[0]*b[2]-a[1]*b[1]
    s=2*k-1
    dev=m.re(signed)/(s*m.sqrt(r*(r+1)))
    shape=-d*d*x*(x*x-4)/2-B*(x**3+2*x)
    value=s*r*(dev-shape)
    target=(y-(2+s)*d)**2+s*(k+m.mpf('.5'))*(4*d*d-4*B)
    return value,target

print('Universal 1/H term',m.nstr(Lstar,20))
for r in [64,256,1024,4096,16384]:
    for k in [0,1]:
        x,lam,b3,b3pred=rawzero(r,k)
        print('r',r,'k',k,'inversion',m.nstr(lam,10),'beta3 residual',m.nstr(b3-b3pred,6))
        test=[]
        for d,y,B in [(1,1,0),(1,3,0),(1,-1,0),(0,0,1),(1,2,1)]:
            val,tgt=exact_contact(r,k,x,d,y,B)
            test.append(val-tgt)
        print('raw even shifts minus limiting values',*[m.nstr(t,6) for t in test])
        if r==16384:
            assert abs(lam-Lstar)<m.mpf('.05')
            assert max(map(abs,test))<m.mpf('.25')
