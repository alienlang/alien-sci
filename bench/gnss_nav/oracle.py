"""Independent high-precision oracles for the broadcast-navigation test fixture.

Uses Decimal only. Ephemeris velocities and clock drift come from a symmetric
numerical derivative, not the analytic derivative used in the library.
"""
from decimal import Decimal as D, localcontext

PI = D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117')


def sin(x):
    x %= 2 * PI
    if x > PI:
        x -= 2 * PI
    if x < -PI:
        x += 2 * PI
    term = total = x
    for k in range(1, 75):
        term *= -x * x / (D(2 * k) * (2 * k + 1))
        total += term
    return total


def cos(x):
    return sin(PI / 2 + x)


def state(t):
    a = D('5153.7954775') ** 2
    e = D('0.0123456789')
    tk = t - 604784
    if tk < -302400:
        tk += 604800
    tc = t - 604768
    if tc < -302400:
        tc += 604800
    m = D('-1.2') + ((D('3.986005e14') / a**3).sqrt() + D('4.5e-9')) * tk
    ea = m
    for _ in range(12):
        ea -= (ea - e * sin(ea) - m) / (1 - e * cos(ea))
    # True anomaly as a unit complex number, then evaluate sin/cos of argument of latitude.
    den = 1 - e * cos(ea)
    v = (cos(ea) - e) / den, (1 - e * e).sqrt() * sin(ea) / den
    w = D('0.91')
    cp, sp = v[0] * cos(w) - v[1] * sin(w), v[1] * cos(w) + v[0] * sin(w)
    c2, s2 = cp * cp - sp * sp, 2 * cp * sp
    du = D('1.4e-6') * c2 - D('5.5e-6') * s2
    radius = a * den + D('114.875') * c2 - D('70.5') * s2
    inc = D('0.97') + D('3.0e-10') * tk + D('3.0e-7') * c2 - D('1.6e-7') * s2
    earth = D('7.2921151467e-5')
    node = D('2.1') + (D('-8.3e-9') - earth) * tk - earth * 604784
    x = radius * (cp * cos(du) - sp * sin(du))
    y = radius * (sp * cos(du) + cp * sin(du))
    xyz = (x * cos(node) - y * cos(inc) * sin(node), x * sin(node) + y * cos(inc) * cos(node), y * sin(inc))
    bias = D('1.23e-4') + D('3.1e-12') * tc - D('6e-20') * tc**2 - D('4.442807633e-10') * e * a.sqrt() * sin(ea)
    return (*xyz, bias, ea)


def print_reference():
    with localcontext() as ctx:
        ctx.prec = 104
        t = D('93.25')
        h = D('1e-32')
        center, forward, back = state(t), state(t + h), state(t - h)
        rate = tuple((a - b) / (2 * h) for a, b in zip(forward, back))
        order = (*center[:3], *rate[:3], center[3], rate[3], D('-1.8e-9'), center[4])
        print('Ephemeris:', *(format(x, '.60g') for x in order))
        s = D('0.31')
        zhd = D('.0022768') * D('1013.25') / (1 - D('.00266') * cos(D('1.2')))
        zwd = D('.002277') * D('12.2') * (D(1255) / D('292.0') + D('.05'))
        print('Troposphere:', zhd, zwd, (zhd + zwd) / sin(s))
        angle = D('7.2921151467e-5') * D('0.08')
        x, y, z = D(21228931), D(13734833), D(9872872)
        rho = ((cos(angle) * x + sin(angle) * y - 6378137)**2 + (cos(angle) * y - sin(angle) * x - 1810)**2 + (z + 10)**2).sqrt()
        print('Sagnac:', rho)
        # Klobuchar daytime with an equatorial receiver at azimuth pi/2.
        el = D('.31')
        psi = D('.0137') / (el / PI + D('.11')) - D('.022')
        phi = D('.064') * cos(PI * (psi - D('1.617')))
        a = D('1.21e-8') - D('3e-9') * phi + D('2.1e-8') * phi**2 + D('4e-8') * phi**3
        b = D('9.1e4') - D('1e4') * phi + D('1e4') * phi**2 - D('1e4') * phi**3
        q = 2 * PI * (D(50140) + 43200 * psi - 50400) / b
        print('Klobuchar:', D(299792458) * (1 + 16 * (D('.53') - el / PI)**3) * (D('5e-9') + a * (1 - q*q / 2 + q**4 / 24)))
        k = D('9.8321849378') / D('9.7803253359') * (1 - D('0.0066943799901413165')).sqrt() - 1
        print('Somigliana k:', k)


if __name__ == '__main__':
    print_reference()
