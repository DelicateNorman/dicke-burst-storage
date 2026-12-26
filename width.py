"""Floating-point checks of Sections 12-14 and 20. No asymptotic certification."""
from mpmath import mp


def compare(n, phase, gap):
    L = mp.findroot(lambda y: (1-mp.exp(-y))*mp.exp(-y/mp.expm1(y))-.5, 1.5)
    right = -mp.log(L/mp.expm1(L))
    param = 1-mp.exp(-L)
    K = mp.ellipk(param)
    gamma = mp.pi*mp.ellipk(1-param)/K
    a = (n-1)*2*gamma
    vu = [(i+mp.mpf(".5")+phase)/n for i in range(n)]
    z = []
    weights = []
    for v in vu:
        q = K*(1-v)
        dn = mp.ellipfun("dn",q,param)
        x = right+2*mp.log(dn)+(gap if v > .5 else 0)
        dx = 2*K*param*mp.ellipfun("sn",q,param)*mp.ellipfun("cn",q,param)/dn
        z.append(x)
        weights.append(mp.exp(-x-mp.exp(-x))*dx/n)
    # Closed integrals for normalized pulses, using t=exp(x) as integration variable.
    def entry(i,j,cut):
        A,B=mp.exp(a+z[i]),mp.exp(a+z[j])
        if i==j:
            return mp.mpf(1)
        return mp.sqrt((cut+A)*(cut+B))*mp.log((cut+B)/(cut+A))/(B-A)
    G=mp.matrix(n)
    worst=mp.mpf(0)
    for i in range(n):
        for j in range(n):
            G[i,j]=entry(i,j,1)
            worst=max(worst,abs(G[i,j]-entry(i,j,0)))
    inv=G**-1
    assert max(abs(x) for x in G*inv-mp.eye(n)) < mp.mpf("1e-32")
    ratio=mp.exp(2*(n-1)*gamma)/sum(inv[i,i]/weights[i] for i in range(n))
    factors=[mp.fprod(abs(mp.tanh((x-y)/4)) for y in z if y!=x) for x in z]
    offsets=[1/mp.sqrt(inv[i,i])/factors[i] for i in range(n)]
    assert min(offsets)>.85 and max(offsets)<1.45
    assert worst<mp.exp(-a) and ratio>0
    print("weighted trace bound",n,float(phase),gap,mp.nstr(ratio,10),mp.nstr(min(offsets),10))
    if not gap and not phase:
        def distance(x):
            return mp.fprod(abs(mp.tanh((x-y)/4)) for y in z)
        assert distance(right+2/a)>distance(right)
        print("exterior gain",n,mp.nstr(distance(right+2/a)/distance(right),10))


if __name__=="__main__":
    mp.dps=105
    for n in (6,12,24):
        for t in (-.25,0,.25):
            for g in (0,.15):
                compare(n,t,g)
