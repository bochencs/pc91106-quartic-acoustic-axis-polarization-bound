"""Exact symbolic checks of the derivative formulas in ENVELOPE.md."""

import sympy as sp

m, q, p, v = sp.symbols('m q p v')
u = m**3
k = 1+2*u
pp = 12*(u*u-u-q*m**4)/k**2
assert sp.cancel(pp.diff(m)-4*(3*u+(1-u)*pp)/(m*k)) == 0
R = m*(6*u*(1-2*pp-pp**2/3)+3*pp-pp**2)/(6*k**3*(1+pp)**3)
G = k*k*p**3+(28*u*u+12*u-10)*p*p+(140*u*u-100*u+5)*p+20*u*(1-7*u)
E = k*p*p+(20*u-8)*p+3-30*u
H = k*p*p+(28*u-13)*p+10-70*u
J = (k*k*p**3+(44*u*u+12*u-23)*p*p
     +(364*u*u-324*u+35)*p-700*u*u+180*u-5)
L = (k**3*p**4+(64*u**3+68*u*u-28*u-23)*p**3
     +(272*u**3+76*u*u-392*u+35)*p*p
     +(1792*u**3-2212*u*u+380*u-5)*p
     -2520*u**3+840*u*u-30*u)

for name, formula in [
    ('m',G/(2*k**4*(1+p)**4)),
    ('q',-2*m**5*E/(k**5*(1+p)**4)),
    ('mq',6*m**4*J/(k**6*(1+p)**5)),
    ('mm',-2*L/(m*k**5*(1+p)**5)),
    ('qq',-48*m**9*H/(k**7*(1+p)**5))]:
    derivative = R
    for letter in name:
        derivative = sp.factor(derivative.diff(m if letter=='m' else q))
    actual = derivative.subs(q,m**2-1/m-p*k*k/(12*m**4))
    assert sp.cancel(actual-formula)==0
    print('verified',name)
value = m**4/k**3
for formula in (2*m**5*(2-5*u)/k**5,20*m**6*(u-1)*(7*u-1)/k**7):
    value = sp.factor(value.diff(m)*m**2/k)
    assert sp.cancel(value-formula)==0
print('verified both endpoint derivatives')
