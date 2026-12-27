"""Independent exact checks for the first finite deformation and its effect on rounding.
Run with Python 3 plus SymPy, with no outside files or network access.
"""
import sympy as S
from math import factorial

r3 = S.sqrt(3)
z, x, y, h, e = S.symbols("z x y h e", real=True)
A, B, q = S.symbols("A B q", real=True)
b = A + S.I * B
F = (2*b**3/3-z*b/2+2*q*b**5/5).expand().as_real_imag()[0]
G = (b**4/4-z*b**2/8+q*b**6/6).expand().as_real_imag()[1] - r3/8
a0 = r3/(2*S.sqrt(h))
b0 = h*S.sqrt(h)/2
where = {A:a0, B:b0, z:1/h-h**3, q:0}
reduce = lambda p: S.factor(p.subs(where))
assert reduce(F)==reduce(G)==0
det = S.diff(F,A)*S.diff(G,B)-S.diff(G,A)*S.diff(F,B)
a1 = S.factor(reduce(S.diff(G,q)*S.diff(F,B)-S.diff(F,q)*S.diff(G,B))/reduce(det))
b1 = S.factor(reduce(S.diff(F,q)*S.diff(G,A)-S.diff(G,q)*S.diff(F,A))/reduce(det))
assert S.simplify(a1-3*r3*(h**4-1)*(5*h**4+3)/(80*h**S.Rational(3,2)*(3*h**4+1)))==0
assert S.simplify(b1-S.sqrt(h)*(15*h**8-70*h**4-9)/(80*(3*h**4+1)))==0
print("First saddle correction", a1, b1)
real = S.factor(a0**2-b0**2-(1/h-h**3)/4)
imag = 2*a0*b0
phi_1 = S.factor(((2*a0*b1+2*a1*b0)*real -
                 (2*a0*a1-2*b0*b1+(1/h-h**3)**2/16)*imag)/(real**2+imag**2))
assert S.simplify(phi_1+r3*h*(15*h**8+18*h**4-1)/(10*(3*h**4+1)**2))==0
# Compute arbitrary z values by Taylor series in h-1 without implicit differentiation of the proposed correction.
H = S.Integer(1)
cut=lambda f:S.series(f,z,0,5).removeO().expand()
for j in range(1,5):
    H -= cut(H**4+z*H-1).coeff(z,j)*z**j/4
def series(p):
    v=S.symbols("v")
    pp=S.series(p.subs(h,v+1),v,0,5).removeO()
    return cut(pp.subs(v,H-1))
def Dz(p):
    return S.diff(p,z)
phi_0=S.atan(r3*h**2)
L0=series(phi_0/a0)
L1=series(phi_1/a0-phi_0*a1/a0**2)
A4prime=S.factor(factorial(4)*series(b0*b1/2).coeff(z,4))
B2prime=S.factor(-factorial(2)*(series(b1)*Dz(L0)+series(b0)*Dz(L1)).expand().coeff(z,2))
print("A4'(0)/c*, B2'(0)/c*",A4prime,B2prime)
assert A4prime==-S.Rational(9,256) and B2prime==S.Rational(3,640)
# Bounded-field perturbation, reduced at a zero by integration by parts.
w=S.symbols("w", real=True)
M1,M2=S.symbols("M1 M2")
M=[S.Integer(0),M1,M2]
for j in range(4):
    M.append(S.Rational(3,16)*(j*M[j-1]+z*M[j+1]+S.I*w*M[j]))
u=3*z**2/20-S.Rational(8,5)
assert S.expand(2*M[2]-32*M[6]/15+u*M2/2+3*z*w*S.I*M1/20)==0
print("Field deformation passes first-order root test.")
# Direct derivation of finite Fisher expansion by cubic Stirling and the field ODE.
stir=(1-4*e*y**2)**(-S.Rational(1,2))*(1-e**2/4-4*e**3*y**2/3)
log_entropy=-sum(S.Rational(4**j,2*j*(2*j-1))*y**(2*j)*e**(j-2) for j in range(3,6))
stir=S.series(stir*S.exp(log_entropy),e,0,4).removeO().expand()
print("Cubic Stirling integrand",stir.coeff(e,3))
# F^(j)/F' evaluated at a zero, recursively.
f=[S.Integer(0),S.Integer(1)]
for j in range(13):
    f.append(S.Rational(3,64)*((2*j+1)*f[j]+2*z*f[j+1]))
u_list=[]
for k in range(1,4):
    dr=sum((e**(j+1)*v for j,v in enumerate(u_list)),S.Integer(0))
    expr=S.Integer(0)
    for j in range(k+1):
        for a in range(k-j+1):
            expr+=dr**a/factorial(a)*e**j*sum(S.Integer(2)**m*f[m+a]*stir.coeff(e,j).coeff(y,2*m) for m in range(3*j+1))
    u_list.append(S.factor(-expr.expand().coeff(e,k)))
    print("Fisher displacement",k,u_list[-1])
assert S.expand(u_list[0]-u)==0
assert S.expand(u_list[1]-171*z**3/11200+96*z/175)==0
assert S.expand(u_list[2]-99*z**4/112000+33*z**2/350-S.Rational(208,375))==0
# Logarithmic term of the degree-dependent order.
xr,yi=S.expand(u.subs(z,x+S.I*y)).as_real_imag()
c=r3/(4096*S.pi)
R=4*r3/(8*S.pi)*(B2prime*z+A4prime*z**3/6)
C=c*(3*x**2*y**2-3*y**4/4+8*y**2)
t = S.symbols("t",real=True)
poly=(y**2*(1-t**2)/2*R.subs(z,x+S.I*y*t)).expand()
L=S.factor(S.diff(C,x)*xr+S.diff(C,y)*yi+sum(poly.coeff(t,2*j)*S.binomial(2*j,j)/4**j for j in range(3)))
assert S.simplify(L-3*c*x*y**2*(3*y**2-2*x**2-16)/20)==0
print("Normalized rate",S.factor(R/c))
print("Coefficient E",L)
print("Approximate E",L.subs({x:4*S.Float("2.985194821693937")/r3,y:4*S.Float("3.206091784831850")/r3}).evalf())

# More saddle coefficients used by correction.py, in units of powers of c*.
Ap = series(b0*b1/2)
Bp = -(series(b1)*Dz(L0)+series(b0)*Dz(L1)).expand()
assert [S.simplify(factorial(i)*Ap.coeff(z,i)) for i in range(1,4)] == [
    S.Rational(3,160), S.Rational(3,128), -S.Rational(3,160)]
assert S.simplify(Bp.coeff(z,1)+S.Rational(1,160)-r3*S.pi/240)==0
assert S.simplify(24*series(b0**2/4).coeff(z,4)-S.Rational(45,4096))==0
assert S.simplify(-2*(series(b0)*Dz(L0)).expand().coeff(z,2)+
                  S.Rational(9,256)+r3*S.pi/384)==0

# Airy equation for Y_4 and the degree-six inversion.
a,Z = S.symbols("alpha zeta")
P = -3*z**3/560 + a*a/4 - S.Rational(9,560)
Q = z**5/800 - P.diff(z)/2
assert S.simplify(P+2*z*P.diff(z)+Q.diff(z,2)-a**2/4+z**3/80)==0
assert S.simplify(P.diff(z,2)+2*Q.diff(z)-z**4/80)==0
Q0 = 1-Z*e**2-a*e**3+2*Z*Z*e**4/15+(3*Z**3/175-S.Rational(9,560))*e**6
g = e*Q0**(-S.Rational(1,3))
edge = 2+Z*g**2+a*g**3-Z**2*g**4/20-a*Z*g**5/6
edge += (11*Z**3/1400+S.Rational(9,560)-a*a/4)*g**6
assert S.simplify(S.series(edge-2*Q0**(-S.Rational(1,2)),e,0,7).removeO())==0
# Signed expectation on the Chebyshev series.
r = 1-z**2
A,O,E = 2*z**2/r**3,z*(1+z**2)/r**3,z**2/r**2
signed = 2*z*(A*A-O*O+2*t*A*E)-t*z*A*((1-z)**-2+(1+z)**-2)
assert S.factor(signed + 2*(1+2*t)*z**3/r**4)==0
print("Saddle coefficients, Airy equation, inversion and signed kernel passed.")
