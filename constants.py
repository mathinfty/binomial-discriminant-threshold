"""Rigorous enclosures for the constants governing the first loss of positivity.

Requires python-flint 0.9.0. The check around the quartic zero is local.
The identification as the first collision uses the strip theorem cited in
the paper.
"""
from flint import arb, acb, ctx
ctx.prec = 320
N = 512


def check(ok):
    if not ok:
        raise ArithmeticError("numerical enclosure failed")


def H(v):
    x = 2*v.sqrt()
    return (x/x.tanh()-1)/v-1


def root():
    a, b = arb(1), arb(2)
    check(H(a) > 0 > H(b))
    for _ in range(245):
        x = (a+b)/2
        if H(x) > 0:
            a = x
        else:
            check(H(x) < 0)
            b = x
    return a.union(b)


def variance():
    R = root()
    # Cosine quadrature for the uniform measure on [0,1].
    # On the shifted N-grid the terms within each orbit of reflection
    # and of translation by pi are equal.
    A, B = arb(0), arb(0)
    for j in range(N//4):
        t = (2*j+1)*arb.pi()/N
        w = 1+2*sum((2*k*t).cos()/(1-4*k*k) for k in range(1, N//4))
        v = R*t.sin()**2
        g = (H(v)/(R-v)).sqrt()
        x = 2*v.sqrt()
        slope = v/x.sinh()**2
        A += 4*w/N * t.cos()**2*t.sin()**2*g
        B += 4*w/N * slope/g
    error = 10**5 * (-arb(N)/4).exp()
    check(error < arb("1e-50"))
    A += arb("0 +/- 1e-50")
    B += arb("0 +/- 1e-50")
    V = arb(1)/32 - R**2*R.sqrt()*A/(2*arb.pi())
    W = -arb(1)/64 + R.sqrt()*B/(4*arb.pi())
    print("R =", R, "\nV =", V, "\nV' =", W)
    return V, W


def series():
    f = [arb(1), arb(3).sqrt()/4*arb("0.75").gamma()/arb("0.25").gamma()]
    for k in range(240):
        f.append(3*(2*k+1)*f[k]/(64*(k+2)*(k+1)))
    # At |z| <= 11 the ratios in each parity subsequence
    # for both the function and its derivative are below 1/10.
    for k in (240, 241):
        check(f[k]*11**k * k < arb("1e-85"))
    return f[:240]


def value(f, z):
    check(abs(z) < 11)
    a, b = acb(0), acb(0)
    for p in reversed(f):
        b = z*b+a
        a = z*a+p
    err = arb("0 +/- 1e-84")
    return a+acb(err, err), b+acb(err, err)


def collision():
    f = series()
    c = acb("6.894", "7.404")
    for _ in range(8):
        a, b = value(f, c)
        c = (c-a/b).mid()
    e = arb("0 +/- 1e-55")
    z = c+acb(e, e)
    a, b = value(f, c)
    D = b.mid()
    check(abs(a/D) < arb("1e-56"))
    check(abs(1-value(f, z)[1]/D) < arb("0.5"))
    check(0 < z.imag and z.imag*arb(3).sqrt()/4 < arb("3.27"))
    print("critical zero =", z)
    return z


def main():
    v, w = variance()
    z = collision()
    x, y = z.real, z.imag
    a = v*y**2/4
    b = x*y**2/4*(w+3*v/5)
    c = arb(3).sqrt()/(4096*arb.pi()) * y**2*(3*x**2-3*y**2/4+8)
    check(arb("0.12209834880199364354275166584") < a <
          arb("0.12209834880199364354275166585"))
    check(arb("0.95967380035161122845199867719") < b <
          arb("0.95967380035161122845199867720"))
    check(arb("0.80775774297929160205324058282") < c <
          arb("0.80775774297929160205324058283"))
    E = (3*arb(3).sqrt()*x*y**2/(81920*arb.pi()))*(3*y**2-2*x**2-16)
    check(arb("0.40755286492856") < E < arb("0.40755286492857"))
    print("exception coefficient E =", E)
    yd = 4*arb("4.005701315943402 +/- 1e-14")/arb(3).sqrt()
    A2 = v*yd**2/4
    print("second height coefficient =", A2)
    print("linear =", a, "\nsquare root =", b, "\nlogarithmic =", c)


if __name__ == "__main__":
    main()
