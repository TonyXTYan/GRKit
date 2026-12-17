import mpmath as mp, random, json
mp.mp.dps=40
random.seed(7)
out={"rf":[],"rj":[],"jac":[],"F":[],"pic":[],"piw":[],"rfc":[]}
for _ in range(40):
    x,y,z=[10**random.uniform(-6,3) for _ in range(3)]
    if random.random()<0.2: x=0.0
    out["rf"].append([x,y,z,float(mp.elliprf(x,y,z))])
for _ in range(40):
    x,y,z,p=[10**random.uniform(-6,3) for _ in range(4)]
    if random.random()<0.2: x=0.0
    out["rj"].append([x,y,z,p,float(mp.elliprj(x,y,z,p))])
for _ in range(60):
    m = random.choice([random.random(), 1-10**random.uniform(-14,-1), 10**random.uniform(-14,-1), 0.0])
    mc = float(1-mp.mpf(m)) if m<0.5 else 10**0  # recompute below
    mm=mp.mpf(m); mcm=1-mm
    u=random.uniform(-40,40)
    sn,cn,dn=[float(mp.ellipfun(k,u,m=mm)) for k in ('sn','cn','dn')]
    out["jac"].append([float(mm),float(mcm),u,sn,cn,dn])
    ph=random.uniform(-20,20)
    out["F"].append([float(mm),float(mcm),ph,float(mp.ellipf(ph,mm))])
    n=-10**random.uniform(-6,6) if random.random()<0.7 else random.uniform(-1,0.9)
    out["pic"].append([float(mm),float(mcm),n,float(mp.ellippi(n,mm))])
    # pi_w: ∫0^w dw/(1-n sn^2) = Pi(n; am(w)|m) continuous in amplitude
    w=random.uniform(-15,15)
    am = mp.findroot(lambda p: mp.ellipf(p,mm)-w, w) if mm<0.999 else None
    if am is not None:
        out["piw"].append([float(mm),float(mcm),n,w,float(mp.quad(lambda t: 1/(1-n*mp.ellipfun('sn',t,m=mm)**2),mp.linspace(0,w,40)))])
for _ in range(40):
    zs=[mp.mpc(random.uniform(-5,5),random.uniform(-5,5)) for _ in range(3)]
    # keep away from cut: ensure real parts positive mostly
    zs=[z if z.real>0 else mp.mpc(-z.real,z.imag) for z in zs]
    v=mp.elliprf(*zs)
    out["rfc"].append([[float(z.real),float(z.imag)] for z in zs]+[[float(v.real),float(v.imag)]])
json.dump(out,open("ell_ref.json","w"))
print({k:len(v) for k,v in out.items()})
import mpmath as mp, random
mp.mp.dps=40
random.seed(11)
L=[]
for _ in range(80):
    m = random.choice([random.random(), 1-10**random.uniform(-12,-1), 10**random.uniform(-14,-1), 0.0])
    mm=mp.mpf(m); mcm=1-mm
    nc = mp.mpf(10)**random.uniform(-16,0) if random.random()<0.7 else mp.mpf(random.random())
    n = 1-nc
    pic = mp.ellippi(n, mm)
    w = random.uniform(-30,30)
    K = mp.ellipk(mm)
    j = mp.nint(w/(2*K)); wr = w-2*K*j
    phi = mp.asin(mp.ellipfun('sn',wr,m=mm))
    piw = 2*j*pic + mp.ellippi(n,phi,mm)
    L.append("pin "+" ".join(repr(float(x)) for x in [mm,mcm,n,nc,pic,w,piw]))
open("/home/claude/grkit/crates/grkit-render/tests/kerr_ell_ref.txt","a").write("\n".join(L)+"\n")
