from flint import arb as A
def extra(s,L,H,e):
    out=[]
    m=max(A(0),L-s.r*e*e)
    y=((m.sqrt()-e*e/(s.k*s.p*s.p))/(1+A('.613')*e/s.p)).max(0)**2
    h=A('.45')
    gain=A('.169')*y.min(h*h)
    for a,b,c,u,d,f,g,j in s.profiles[:1]:
        out.append((a,b,c,u,d-gain,f,g,j))
    return out
