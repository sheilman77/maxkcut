"""Check the bad-tail coefficient by directed interval arithmetic."""
from flint import arb, ctx

ctx.prec = 160
two = arb(2)
sq = two.sqrt()
phi0 = 1 / (2 * arb.pi()).sqrt()


def Phi(x):
    return (-x / sq).erfc() / 2


def Q(d, x):
    return (x/2).gamma_upper(d/two, regularized=1)


N = 256
maxgrid = [(Phi(i/arb(N)), Phi(-i/arb(N))) for i in range(1, 6*N+1)]
cdf = [Phi(i/arb(N)) for i in range(-8*N, 8*N+1)]
rankgrid = [(cdf[i+8*N] - cdf[i+8*N-1], Phi((i/arb(N)+1) / sq))
            for i in range(1-8*N, 8*N+1)]


def max_lower(k):
    return sum(1 - p**k - q**k for p,q in maxgrid) / N


def rank_upper(m):
    return 2*Phi(-8) + sum(p*q**m for p,q in rankgrid)


def check(n, M):
    k = n+1
    r = arb(1)/n
    a = 1 / arb(n*n-1).sqrt()
    K = (1-r*r)**(-n/two)
    beta = arb(1)/500
    d0 = max_lower(k)/(sq*n)
    J = ((arb(3)/k).sqrt() / d0**2).log() * 2
    d = 2*a*d0*(-a*a*J/(4*beta)).exp()
    t = r/(1+r) + a*a/2 + beta
    R = 1-2*t
    assert d0 > 0 and J > 0 and R > 0 and R < 1
    p = 2*Phi(-M*(R*k/n).sqrt())
    v = Phi(-(M-3*sq)*R.sqrt())
    far = (1 + arb(1)/3 + v)*p + Q(n, 3*n*R)*2/k
    near = (2*Phi(-(M-1/sq)*(2*R*k/(n-1)).sqrt())
            + (n-1)*p/2*rank_upper(n-2)
            + Q(n-1, (3*n-1)*R)*rank_upper(n-1))
    return k*K*R**(-n/two)/d * (far + 4*phi0*t.exp()*near)


if __name__ == '__main__':
    for n in range(50,91):
        assert max_lower(n+1) > 2
        assert 2*(n+1)*Phi(arb("-7.5"))+Q(n,arb(3*n)) < arb("1.3e-11")
    for M, limit in [('7', '8e-6'), ('7.5','2e-6')]:
        scores = [check(n,arb(M)) for n in range(50,91)]
        print('M',M, 'maximum upper endpoint', max(v.upper() for v in scores))
        assert all(v < arb(limit) for v in scores)
