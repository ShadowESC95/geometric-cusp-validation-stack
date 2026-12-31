"""Where the tori and the rows of the remainder meet the boundary (GATE_6_CHAIN, Lemma K6).

Each row is sampled from its own coordinates, with every improper coordinate log-uniform over 12 to 18 decades. A
section that falls below 1e-9 marks a divisor. Control: with the circle of the radial coordinate replaced by a real
segment, the row must meet a divisor that the lemma excludes. A sampling test; the lemma rests on its proof.
Not covered: the chains of kind (b), Lemma M's sweep, and joins with |x| < 0.01, which the listed chain does not reach."""
import numpy as np
import pytest

from geocusp import chain_radii as cr

pi=np.pi
def radii(T): return next({k:float(v) for k,v in cr.radii(**s).items()} for lo,hi,s in cr.RANGE if float(lo)<=T<=float(hi))
class P:                                                              # random parameters of one row
    def __init__(s,n,seed): s.g=np.random.default_rng(seed); s.n=n
    def u(s,a=0.,b=1.): return s.g.uniform(a,b,s.n)
    def lo(s,m): return m*10**(-12*s.u())       # log-uniform in (1e-12 m, m)
    def hi(s,m): return m*10**(18*s.u())
    def mix(s,m): return np.where(s.u()<.5,s.lo(m),m*s.u())
    def ph(s): return np.exp(2j*pi*s.u())
def rad(p,R,real): return (p.lo(R)+0j) if real else R*p.ph()
def H(p):
    a=np.where(p.u()<.5,p.lo(pi),pi*p.u())*np.where(p.u()<.5,1,-1); return .3+.7*np.exp(1j*a),.7*(-np.expm1(1j*a))
def ELL(p):
    a=np.where(p.u()<.5,p.lo(pi),pi*p.u())*np.where(p.u()<.5,1,-1); return np.exp(1j*a),-np.expm1(1j*a)
def arcjoin(p,r):                                                     # (y, x, 1-x) on arcs B and joins J
    x,m=H(p); y=r*np.exp(-1j*p.u()*np.angle(m)); s=1.4*p.mix(1.); f=np.arccos(np.clip(s/1.4,-1,1))*p.u(-1,1)
    x2,m2=1-s*np.exp(-1j*f),s*np.exp(-1j*f); y2=r*np.exp(1j*f); k=p.u()<.5; ok=k|(abs(x2)>=.01)
    return np.where(k,y,y2),np.where(k,x,x2),np.where(k,m,m2),ok
def near(b,y,x,m): return y*(x+b*m),b,b*(1-b)*m*y                    # alpha, beta, rho (centre 0)
def corner1(b,Y,x,m): return b*Y*(1-b*m),1-b,b*b*(1-b)*m*Y
def finish(T,al,be,rho,cos,sin,t,x3=None):                            # sections at centre 0
    ka=np.sqrt(rho+0j)*cos; return sections(T,al,be,rho,ka,rho*sin**2,t,x3)
def sections(T,al,be,rho,ka,sg,t,x3=None,x4=None):
    c=2*np.sqrt(T*(1+T)); X2=-(al*be+rho); X1=-(be*(al+1)+rho); X3=((1-be)*al-rho) if x3 is None else x3
    X4=-(T*(1-be)+al*(T+be)+rho-c*ka) if x4 is None else x4
    mu=sg*t; nu=np.sqrt(abs(sg)*(1-t)); N=np.maximum.reduce([np.ones_like(t),abs(X2),abs(al),abs(be),abs(ka),nu,np.sqrt(abs(mu))])
    return dict(T1=abs(X1)/N,T2=abs(X2)/N,T3=abs(X3)/N,T4=abs(X4)/N,Tinf=1/N,Y=abs(mu)/N**2,lin=np.maximum.reduce([abs(al),abs(ka),nu,np.sqrt(abs(mu))])/N)
def corner2(T,b,Y,x,m,cos,sin,t):                                     # centre k b; x03^2 = b^2 x Y, x04^2 = -(T+1-b) b Y
    k=np.sqrt(T/(T+1)); C=2*np.sqrt(T*(1+T)); P2=(T+1-b)*m*Y/(T+1); q=np.sqrt(P2+0j); v1=k+q*cos; rr=v1*v1+P2*sin**2
    a=(-T-b*rr+C*v1)/(T+1-b)+Y; return sections(T,b*a,1-b,b*b*rr,b*v1,b*b*P2*sin**2,t,x3=b*b*x*Y,x4=-(T+1-b)*b*Y)
def row(name,T,n,seed,real=False):
    p=P(n,seed); r=radii(T); R,Rb,RY,Rt,Ry,c1,Ym,A1,A3,nu1,Rx,r0=(r[k] for k in ("R","Rb","RY","Rt","Ry","c1","Ymax","A1","A3","nu1","Rx","r0"))
    th=np.where(p.u()<.3,p.lo(pi),2*pi*p.u()); cos,sin=np.cos(th),np.sin(th); t=np.where(p.u()<.3,p.lo(1.),p.u()); ok=np.ones(n,bool); x,m=ELL(p)
    F=lambda al,be,rho,x3=None:(finish(T,al,be,rho,cos,sin,t,x3),ok)
    if name=="N0": b=rad(p,R,real); return F(*near(b,Rt*p.ph(),x,m))
    if name=="N1": b=rad(p,R,real); y=Rt*(1+p.u()*(1/(1-b)-1)); return F(*near(b,y,x,m))
    if name=="N2": b=rad(p,R,real); y,x,m,ok=arcjoin(p,1.); return F(*near(b,y*Rt/(1-b),x,m))
    if name in("N3","N4"):
        lips=p.u()<.7; u=np.where(lips,np.where(p.u()<.5,p.hi(1.),p.u(r0,3)),r0*p.ph())
        if name=="N3": b=rad(p,R,real); nu=p.mix(nu1); ok=abs(u+nu)>=Rt; return F((u+b*nu)/(1-b),b,b*nu,u)
        rho=rad(p,R*nu1,real); be=p.mix(1/nu1)*rho; return F((u+rho)/(1-be),be,rho,u)
    if name=="M0": be=p.u(R,1-Rb); y=rad(p,Ry,real); return F(*near(be,y,x,m))
    if name=="M1": be=p.u(R,1-Rb); y,x,m,ok=arcjoin(p,Ry); return F(*near(be,y,x,m))
    if name in("M2","X0b","X0beta"):
        rc=Rx*Rx*RY/5 if name=="M2" else RY/50; lips=p.u()<.7
        u=np.where(lips,np.where(p.u()<.5,p.hi(rc),rc+3*p.u()),rc*p.ph()); d=np.where(p.u()<.5,p.lo(1.),p.hi(1e-3))
        if name=="X0beta": be=p.mix(R); w=np.where(p.u()<.5,p.hi(R*nu1),R*nu1+3*p.u()); d=w/be
        else: be=p.u(R,1-Rb) if name=="M2" else 1-p.mix(Rb)
        b=1-be if name!="X0b" else None
        if b is None: b=p.mix(Rb); be=1-b
        rho=b*be*d; al=be*d+u; C=2*np.sqrt(T*(T+1)); rh=T*b+(T+1)*be*d-C*np.sqrt(be*b*d)*cos
        ok=(abs(d+u)>=.75*Ry)&(np.where(lips,(rh/(T+be)+u.real),.75*rh/(T+be))>=.7*b*RY)
        if name=="X0b": Pp=d/b; ok&=(d>=Rx)|(lips&(u.real+be*d>=np.maximum(Rx,np.where(Pp<=A1,A3*b,A3*d))))
        X4=-(rh+(T+be)*u); ka=np.sqrt(rho)*cos; return sections(T,al,be,rho,ka,rho*sin**2,t,x3=b*u,x4=X4),ok
    if name=="F0": b=rad(p,Rb,real); return F(*corner1(b,RY*p.ph(),x,m),)
    if name=="F1": b=rad(p,Rb,real); y,x,m,ok=arcjoin(p,RY); return F(*corner1(b,y,x,m))
    if name=="F3b":
        b=rad(p,Rx,real); Pp=p.mix(A1); lips=p.u()<.7; U=np.where(lips,A3*p.u(),r0*(1+Pp)*p.ph()); k=np.sqrt(T/(T+1)); c=(np.sqrt(Pp)*cos-k)**2+Pp*sin**2
        ok=(abs(U+Pp)>=RY)&(c>=c1)&(~lips|((U.real>=r0*(1+Pp))&(U.real<=A3-Pp))); return F(b*(U+(1-b)*Pp),1-b,b*b*(1-b)*Pp,b*b*U)
    if name=="F3l":
        l=rad(p,Rx,real); q=p.mix(1/A1); lips=p.u()<.7; V=np.where(lips,r0*(1+q)+(A3-1)*p.u(),r0*(1+q)*p.ph()); return F(l*(V+1-q*l),1-q*l,q*l*l*(1-q*l),q*l*l*V)
    if name=="F3a":
        a=rad(p,Rx,real); bb=p.mix(1/A3); k=p.u()<.5; ta=np.where(k,A1*bb*p.mix(1.),np.where(bb<1/(A1*A3),A1*bb+(1/A3-A1*bb)*p.u(),0)); ok=ta>0; ta=np.maximum(ta,1e-300)
        return F(a,1-bb*a,(1-bb*a)*ta*bb*a*a,bb*a*a*(1-(1-bb*a)*ta))
    if name=="F4":
        b=rad(p,Rx,real); c=p.mix(c1); g=p.u(); hx,hm=H(p); w=p.u(); lm=c/RY*(RY/Ym)**w; ang=np.arccos(np.clip(lm/1.4,-1,1))*np.where(p.u()<.5,1,-1)
        m=np.where(g<.5,lm*np.exp(1j*ang),np.where(g<.75,c/Ym*np.exp(1j*pi*p.u(-1,1)),c/(Ym+(A3-1-Ym)*p.u()))); ok=lm<=1.4
        return corner2(T,b,c/m,1-m,m,cos,sin,t),ok
    if name=="F5": b=rad(p,Rb,real); return corner2(T,b,RY*p.ph(),x,m,cos,sin,t),ok
    if name=="F5b": b=rad(p,Rb,real); x,m=H(p); return corner2(T,b,RY*np.exp(-1j*p.u()*np.angle(m)),x,m,cos,sin,t),ok
    if name=="E0": b=1-p.mix(1-Rb); return corner2(T,b,rad(p,RY,real),x,m,cos,sin,t),ok
    if name=="E1": b=1-p.mix(1-Rb); y,x,m,ok=arcjoin(p,RY); return corner2(T,b,y,x,m,cos,sin,t),ok
ROWS="N0 N1 N2 N3 N4 M0 M1 M2 X0b X0beta F0 F1 F3b F3l F3a F4 F5 F5b E0 E1".split(); RAD="N0 N1 N2 N3 N4 M0 F0 F1 F3b F3l F3a F4 F5 F5b E0".split()
t3={"F3l","F3a","M2","X0b","X0beta"}; t12={"N4","X0b","X0beta"}; ti={"N3","N4","M2","X0b","X0beta"}

NEED = {"N3": ["inf"], "N4": ["inf", "P0"], "F3l": ["L3"], "F3a": ["L3"], "M2": ["inf", "P1"],
        "X0b": ["L3", "inf", "P1"], "X0beta": ["inf", "P1", "P0"]}


def contacts(name, T, real=False, n=60000):
    s, ok = row(name, T, n, 1000 * ROWS.index(name) + int(100 * T) + real, real)
    z = {k: (v < 1e-9) & ok for k, v in s.items()}
    far = s["Tinf"] > 1e-3
    forbidden = (z["T4"] | ((z["T1"] | z["T2"]) & (far | (name not in t12))) | (z["T3"] & (name not in t3))
                 | (z["Tinf"] & ((name not in ti) | (s["lin"] < 1e-3))))
    reached = {"L3": z["T3"] & far, "inf": z["Tinf"] & ~z["T3"] & ~z["T1"], "P1": z["Tinf"] & z["T3"],
               "P0": z["Tinf"] & z["T1"] & z["T2"]}
    return int(ok.sum()), int(forbidden.sum()), {k: int(v.sum()) for k, v in reached.items()}


@pytest.mark.parametrize("T", [0.25, 0.6, 1.7, 4.0])
def test_ends_of_the_rows(T):
    for name in ROWS:
        points, forbidden, reached = contacts(name, T)
        assert points > 20000 and forbidden == 0, name
        assert all(reached[e] > 0 for e in NEED.get(name, [])), (name, reached)


@pytest.mark.parametrize("name", RAD)
def test_real_segments_meet_the_excluded_divisors(name):
    assert contacts(name, 1.7, real=True)[1] > 0
