from moments import *
def generate(r0,filename,imax=95,n=1024):
    ctx.prec=192
    r=a(r0)
    d=r/(1-r*r).sqrt()
    A=a('.19')
    assert (energy(2)/6).sqrt()/(2*alph)<A
    h=a(36)/n
    x=[h*i for i in range(1,n+1)]
    tail=lambda v:(1+v)*(-v).exp()
    weight=[tail(q-h)-tail(q)for q in x]
    assert all(v>0 for v in weight)
    B=[(-d*d*q-4*A*d*(q/3).sqrt()).exp()for q in x]
    C=[(-d*d*q).exp()for q in x]
    vals=[]
    for j in range(1,imax+1):
        m=a(Q(j,100))
        q=2*alph/pi.sqrt()*(m*tail(a(36))+sum(w*((m-b).max(0)/4+(m-c).max(0)/2)for w,b,c in zip(weight,B,C)))
        s=int((q*10**12).upper().ceil().unique_fmpz())
        assert q<a(Q(s,10**12))
        vals.append('%d %d %d\n'%(j,s,10**12))
    open(filename,'w').writelines(vals)
