"""Extend the Gaussian tail estimate in bad.py to every k >= 92."""
from bad import arb, two, sq, phi0, Phi, Q, max_lower, rank_upper
if not __debug__:
    raise RuntimeError('Run with assertions enabled')


def estimate(n):
    k = n+1
    M = arb('3.7') * arb(k).log().sqrt()
    r = arb(1)/n
    a = 1 / arb(n*n-1).sqrt()
    K = (1-r*r)**(-n/two)
    beta = arb(1)/(6*n)
    d0 = max_lower(k)/(sq*n)
    J = ((arb(3)/k).sqrt() / d0**2).log() * 2
    d = 2*a*d0*(-a*a*J/(4*beta)).exp()
    t = r/(1+r) + a*a/2 + beta
    R = 1-2*t
    assert d0 > 0 and J > 0 and R > 0 and R < 1 and M>4*sq
    p = 2*Phi(-M*(R*k/n).sqrt())
    v = Phi(-(M-4*sq)*R.sqrt())
    far = (arb('1.25') + v)*p + Q(n, 3*n*R)*2/k
    near = (2*Phi(-(M-1/sq)*(2*R*k/(n-1)).sqrt())
            + (n-1)*p/2*rank_upper(n-2)
            + Q(n-1, (3*n-1)*R)*rank_upper(n-1))
    return n*n*k*K*R**(-n/two)/d * (far + 4*phi0*t.exp()*near)


def constants():
    assert max_lower(92) > arb('2.25')
    n = arb(200)
    k = n+1
    R = 1-7/(3*n)
    assert R > arb('.988')
    assert (n/(2*(n*n-1))).exp() < arb('1.01')
    assert (7/(6*R)).exp() < arb('3.3')
    assert (arb('4.5')*n*n.log()/(n*n-1)) < arb('.12')
    assert 2*sq*arb('-.12').exp() > arb('2.5')
    assert 4*phi0*(7/(6*n)).exp() < arb('1.7')
    assert (2*phi0*(arb('6.845')*7*k.log()/(3*n)).exp()
            / (arb('3.7')*(R*k.log()).sqrt())) < arb('.15')
    assert R*(arb('3.7')-1/(2*k.log()).sqrt())**2 > 10
    assert R*3 > arb('2.9')
    assert (n-1)*(arb('1.9')-arb('2.9').log())/2 > 10*k.log()
    assert (two*arb(1).exp()).sqrt() < arb('2.34')
    assert 2*(arb('.15')*(2+arb('1.7')*arb('1.17'))+
              arb('4.4')*k**arb('-3.155')) < arb('1.21')
    assert arb('1.21')*k**arb('-1.845') < arb('.0001')
    k = arb(92)
    assert (k-1)*(2-arb(3).log())/2 > 9*k.log()
    assert 2*phi0/(arb('3.7')*k.log().sqrt()) + k**arb('-3.2') < arb('.11')
    assert sq*arb(105)**(arb(1)/8)*arb('.11')**(arb(7)/8) < arb('.37')
    assert 4*phi0*arb(6).sqrt()*(arb(6)/5)**(arb(5)/2) < arb('6.17')


if __name__ == '__main__':
    constants()
    vals = [estimate(n) for n in range(91,200)]
    assert all(v < arb('.0001') for v in vals)
    print('91 <= n <= 199, maximum upper endpoint',max(v.upper() for v in vals))
    print('n >= 200, analytic constants verified.')
