from flint import arb as A
from fb7 import extra as previous
def s2(L,e,v,lam):
    p=A(6)/7
    y=(L-A('1.4')*e**2).max(0)
    return (y.sqrt()-v/(1-lam)).max(0)**2/(1+A('1.0142')*e/p+A('.4')*(e/p)**2)
def extra(s,L,H,e):
    m=s2(L,e,s.v,s.lam)
    gain=A('.10673')*m.min(A('.3025'))
    return [(a,b,c,u,d-gain,f,g,j)for a,b,c,u,d,f,g,j in previous(s,L,H,e) or s.profiles[:1]]
