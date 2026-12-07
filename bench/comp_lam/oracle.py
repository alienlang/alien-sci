"""Independent Decimal Gauss-Legendre references for the Alien fatigue oracles."""
from decimal import Decimal as D, getcontext
from math import cos, pi

getcontext().prec = 78


def shape(x, ct):
    """ASTM geometrical function, evaluated directly with decimal coefficients."""
    u = 1 - x
    if ct:
        return (2 + x) * (D('.886') + D('4.64')*x - D('13.32')*x**2
                          + D('14.72')*x**3 - D('5.6')*x**4) / (u*u.sqrt())
    return (3*x.sqrt() * (D('1.99') - x*u*(D('2.15') - D('3.93')*x + D('2.7')*x**2))
            / ((2 + 4*x)*u*u.sqrt()))


def legendre(x, n):
    a, b = D(1), x
    for i in range(1, n):
        a, b = b, ((2*i+1)*x*b-i*a)/(i+1)
    return b, n*(a-x*b)/(1-x*x)


def integrate(n, fn):
    """Generate the independent rule with Newton-refined nodes and analytic weights."""
    lo, hi = D('.25'), D('.6')
    mid, half = (lo+hi)/2, (hi-lo)/2
    total = D(0)
    for i in range(n//2):
        x = D(cos(pi*(i+.75)/(n+.5)))
        for _ in range(32):
            p, dp = legendre(x, n)
            z = x - p/dp
            if abs(z-x) < D('1e-75'):
                break
            x = z
        else:
            raise ArithmeticError('Legendre root did not converge')
        weight = 2/((1-x*x)*dp*dp)
        total += weight*(fn(mid-half*x)+fn(mid+half*x))
    return half*total


def density(a, ct, forman):
    k = 2*shape(a, ct)
    one_minus_r = D('.8')
    denominator = D('1e-8')*(one_minus_r*k)**D('2.7')
    return (one_minus_r*(40-k) if forman else 1)/denominator


if __name__ == '__main__':
    for model, law, ct, forman in (('CT', 'Forman', True, True), ('SENB', 'Paris', False, False)):
        v = integrate(64, lambda x: density(x, ct, forman))
        w = integrate(96, lambda x: density(x, ct, forman))
        if abs(v-w) > abs(w)*D('1e-65'):
            raise ArithmeticError('Independent quadratures disagree at 65 digits')
        print(model, law, w)
