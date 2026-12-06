# Run: python3 conformal_moments_check.py (needs sympy).
# Exact check: the log (evolution) part of the skewed pseudo-ITD kernel, expanded in nu,
# must have the conformal (Gegenbauer) moments xi^n C_n^{3/2}(x/xi) as eigenfunctions with the
# LO non-singlet anomalous dimensions  gamma_n = 3/2 + 1/((n+1)(n+2)) - 2 H_{n+1}.
import sympy as sp
x, xi, u = sp.symbols('x xi u', positive=True)
def T(n, box=True):
    # action on x^n of  int du { 2u/(1-u) [ ((ux+(1-u)xi)^n + (ux-(1-u)xi)^n)/2 - x^n ]
    #                          + [ ((ux+(1-u)xi)^(n+1) - (ux-(1-u)xi)^(n+1))/(2 xi (n+1)) - (1-u) x^n ] }
    a, b = u*x + (1-u)*xi, u*x - (1-u)*xi
    v = sp.cancel(sp.expand(2*u*((a**n + b**n)/2 - x**n))/(1-u))
    bx = sp.expand((a**(n+1) - b**(n+1))/(2*xi*(n+1)) - (1-u)*x**n) if box else 0
    return sp.expand(sp.integrate(sp.expand(v + bx), (u, 0, 1)))
ok = True
for n in range(0, 8):
    C = sp.expand(xi**n * sp.gegenbauer(n, sp.Rational(3, 2), x/xi))
    P = sp.Poly(C, x)
    img = sp.expand(sum(c * T(k) for (k,), c in P.terms()))
    gam = sp.Rational(3, 2) + sp.Rational(1, (n+1)*(n+2)) - 2*sp.harmonic(n+1)
    r = sp.simplify(img - gam*C)
    # transversity: no box term; eigenvalue 3/2 - 2 H_{n+1} + 1/2 (full-plus normalisation: 2[u/(1-u)]_+)
    imgT = sp.expand(sum(c * T(k, False) for (k,), c in P.terms()))
    gamT = 2 - 2*sp.harmonic(n+1)
    rT = sp.simplify(imgT - gamT*C)
    print(n, 'gamma_n =', gam, 'residual =', r, '| transversity', gamT, 'residual =', rT)
    ok &= (r == 0 and rT == 0)
print('ALL OK' if ok else 'FAILED')
