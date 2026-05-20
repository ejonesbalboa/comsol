#!/usr/bin/env python3
"""Per-component amplitude and phase comparison with C/A and C/M errors."""
import numpy as np, cmath, math, os

MU0=4*math.pi*1e-7; PI=math.pi
SD=math.sqrt(1000/(PI*20000*MU0))
ROTM=np.array([[0,0,1],[0,-1,0],[1,0,0]],dtype=float)
HH=0.25*PI-0.15
WD=os.path.expanduser("~/coil_sim")
GF={c:os.path.join(WD,"grid_%s.txt"%c.lower()) for c in ["X","Z","Y"]}
MOM={"X":10*15*PI*.163**2,"Z":10*15*PI*.1575**2,"Y":6*15*PI*.1685**2}
CO=["X","Z","Y"]; AX={"X":0,"Z":1,"Y":2}

def ana_dipole(pos,ci):
    r=np.array(pos,dtype=float); rn=np.linalg.norm(r); rh=r/rn
    m=np.zeros(3); m[ci]=1.0
    return (MU0/(4*PI))*(3*np.dot(m,rh)*rh-m)/rn**3

def scB_model(rrx):
    rr=[rrx[0],rrx[1],0]; rm=math.sqrt(sum(r**2 for r in rr)); rd=[r/rm for r in rr]
    rom=math.sqrt(rr[0]**2+rr[1]**2)
    rod=[rr[0]/rom,rr[1]/rom,0] if rom>1e-15 else [0,0,0]
    al=complex(SD,-SD); H=complex(2*rrx[2],0)+al
    rim=cmath.sqrt(rom**2+abs(rr[2]+H)**2)
    rid=[rom/rim*rod[k]+(rr[2]+H)/rim*[0,0,1][k] for k in range(3)]
    S=[[complex(0)]*3 for _ in range(3)]
    for i in range(3):
        m=[0,0,0]; m[i]=1.0; md=sum(m[k]*rd[k] for k in range(3))
        ft=[(3*md*rd[k]-m[k])/rm**3 for k in range(3)]
        mi=sum(complex(m[k])*rid[k] for k in range(3))
        st=[(3*mi*rid[k]-complex(m[k]))/abs(rim)**3 for k in range(3)]
        td=m[0]+m[1]-m[2]; mu=MU0/(4*PI)
        for j in range(3): S[j][i]=mu*(complex(ft[j])+td*st[j])
    return S

def parse_complex_comsol(s):
    s=s.strip()
    if s in("NaN","nan"): return complex(float('nan'),0)
    if s.endswith('i') or s.endswith('j'):
        s=s[:-1]
        t=s.replace('E-','E~').replace('e-','e~').replace('E+','E^').replace('e+','e^')
        last_plus=t.rfind('+'); last_minus=t.rfind('-')
        sp=max(last_plus,last_minus)
        if sp<=0:
            imag_str=s.replace('E~','E-').replace('e~','e-').replace('E^','E+').replace('e^','e+')
            return complex(0, float(imag_str))
        real_str=s[:sp]; imag_str=s[sp:]
        return complex(float(real_str), float(imag_str))
    return complex(float(s), 0)

def load_g(fp):
    rows=[]
    with open(fp) as f:
        for l in f:
            l=l.strip()
            if not l or l[0]=='%': continue
            p=l.split()
            if len(p)<6: continue
            try: x,y,z=float(p[0]),float(p[1]),float(p[2])
            except: continue
            bx=parse_complex_comsol(p[3])
            by=parse_complex_comsol(p[4])
            bz=parse_complex_comsol(p[5])
            if not math.isnan(bx.real):
                rows.append([x,y,z,bx,by,bz])
    return rows

def find_p(data,x,y,z):
    best_d=1e30; best=None
    for row in data:
        d=(row[0]-x)**2+(row[1]-y)**2+(row[2]-z)**2
        if d<best_d: best_d=d; best=row
    return np.array([best[3],best[4],best[5]])

def bfm(t):
    fm=[[complex(0)]*3 for _ in range(3)]
    for c,coil in enumerate(CO):
        d=t[coil]
        for r in range(3): fm[r][c]=d["amp"][r]*cmath.exp(1j*d["phase_deg"][r]*PI/180)
    return fm

def cal(rrx,fm):
    def op(rrx,fm,so=None,po=None):
        S=scB_model(rrx); mf=so or[1,1,1]; pf=po or[PI]*3
        tc=[[mf[r]*cmath.exp(1j*(pf[r]+HH))]*3 for r in range(3)]
        tt=[[tc[j][i] for j in range(3)] for i in range(3)]
        rb=[[sum(ROTM[i][k]*fm[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        bb=[[rb[i][j]*tt[i][j] for j in range(3)] for i in range(3)]
        sda=[abs(S[i][i]) for i in range(3)]
        bn=[math.sqrt(abs(sum(bb[k][j]*bb[k][j] for k in range(3)))) for j in range(3)]
        ss=[sda[j]/bn[j] if bn[j]>0 else 0 for j in range(3)]
        ph=[[cmath.phase(bb[i][j]) for j in range(3)] for i in range(3)]
        return S,tc,bb,ss,ph
    _,_,_,ss,ph=op(rrx,fm)
    sn=[float(s) for s in ss]; pn=[PI-ph[i][i] for i in range(3)]
    for _ in range(5):
        S,tc,bb,_,ph=op(rrx,fm,sn,pn)
        done=True
        for i in range(3):
            if(S[i][i].real>0)!=(bb[i][i].real>0): pn[i]-=PI; done=False
        if done: break
    S,tc,bb,_,_=op(rrx,fm,sn,pn)
    return tc

MEAS={
    (0,6,0):{"X":{"amp":[7.057867e-11,-6.499070e-11,-4.855507e-10],"phase_deg":[41.980018,-315.353319,-28.994531]},
             "Z":{"amp":[9.404663e-11,-9.527853e-10,9.326572e-11],"phase_deg":[-4.321267,-351.717950,-35.993853]},
             "Y":{"amp":[-4.836414e-10,-5.146329e-11,3.624247e-11],"phase_deg":[-352.773025,-302.861366,26.781701]}},
    (3,5,1):{"X":{"amp":[1.712582e-10,-6.898374e-10,-2.008616e-10],"phase_deg":[12.536203,-2.819506,-3.903077]},
             "Z":{"amp":[2.068218e-10,-7.534061e-10,6.746328e-10],"phase_deg":[-24.163431,-0.303646,-5.343527]},
             "Y":{"amp":[-5.190387e-10,-2.170823e-10,1.348340e-10],"phase_deg":[-10.633461,-7.167239,-0.614816]}},
    (2,8,1):{"X":{"amp":[4.731928e-11,-1.427511e-10,-1.487961e-10],"phase_deg":[27.577112,-356.983148,-5.765223]},
             "Z":{"amp":[8.871085e-11,-3.375464e-10,1.739395e-10],"phase_deg":[-13.800056,-358.649518,-7.292926]},
             "Y":{"amp":[-1.804984e-10,-7.249897e-11,3.275204e-11],"phase_deg":[-353.281167,-343.738208,21.257350]}},
}

def wrap180(d):
    while d>180: d-=360
    while d<-180: d+=360
    return d

print("Loading COMSOL grids (complex)...")
grids={c:load_g(fp) for c,fp in GF.items() if os.path.exists(fp)}
for c in grids: print("  %s: %d points" % (c, len(grids[c])))

tc=cal([0,6,0],bfm(MEAS[(0,6,0)]))
tt=[[tc[j][i] for j in range(3)] for i in range(3)]
CN=["X-coil","Z-coil","Y-coil"]

for pk,md in MEAS.items():
    pos=list(pk); xm,ym,zm=[v*1000 for v in pos]
    fm=bfm(md)
    rb=[[sum(ROTM[i][k]*fm[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    bb=[[rb[i][j]*tt[i][j] for j in range(3)] for i in range(3)]

    print("\n=== (%d, %d, %d)  r=%.2fm ===" % (pos[0],pos[1],pos[2],math.sqrt(sum(p**2 for p in pos))))

    print("\n  AMPLITUDE (T/Am2):")
    print("  %-10s %-4s %12s %12s %12s   %8s %8s" %
          ("","","COMSOL","Analytical","Measured","C/A err","C/M err"))
    for j in range(3):
        C_c = find_p(grids[CO[j]],xm,ym,zm) / MOM[CO[j]]
        A = ana_dipole(pos, AX[CO[j]])
        M = np.array([bb[i][j] for i in range(3)])
        for i in range(3):
            ca = "%.1f%%" % (100*abs(abs(C_c[i])-abs(A[i]))/abs(A[i])) if abs(A[i])>1e-15 else "-"
            cm = "%.1f%%" % (100*abs(abs(C_c[i])-abs(M[i]))/abs(M[i])) if abs(M[i])>1e-15 else "-"
            print("  %-10s B%-3d %12.3e %12.3e %12.3e   %8s %8s" %
                  (CN[j] if i==0 else "", i, abs(C_c[i]), abs(A[i]), abs(M[i]), ca, cm))

    print("\n  PHASE (degrees):")
    print("  %-10s %-4s %10s %10s %10s   %8s %8s" %
          ("","","COMSOL","Analyt.","Measured","C-A diff","C-M diff"))
    for j in range(3):
        C_c = find_p(grids[CO[j]],xm,ym,zm) / MOM[CO[j]]
        A = ana_dipole(pos, AX[CO[j]])
        M = np.array([bb[i][j] for i in range(3)])
        for i in range(3):
            c_ph = math.degrees(cmath.phase(C_c[i])) if abs(C_c[i])>1e-15 else 0
            a_ph = 0 if A[i]>=0 else 180
            if abs(A[i])<1e-15: a_ph = 0
            m_ph = math.degrees(cmath.phase(M[i])) if abs(M[i])>1e-15 else 0
            if abs(C_c[i])>1e-15 and abs(A[i])>1e-15:
                ca_d = "%+.1f" % wrap180(c_ph - a_ph)
            else:
                ca_d = "-"
            if abs(C_c[i])>1e-15 and abs(M[i])>1e-15:
                cm_d = "%+.1f" % wrap180(c_ph - m_ph)
            else:
                cm_d = "-"
            print("  %-10s B%-3d %10.1f %10.1f %10.1f   %8s %8s" %
                  (CN[j] if i==0 else "", i, c_ph, a_ph, m_ph, ca_d, cm_d))
