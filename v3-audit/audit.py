"""IYPT 2027 #15, V3. Python 3.9+, no dependencies, no network.
Run python audit.py [V2 directory or materials.zip]. Model values only.
"""
import math as m
import csv,sys,zipfile,io
from pathlib import Path
assert __debug__, 'Do not disable assertions'
out=Path(__file__).resolve().parent
C,G,U,T0,W,I,S,L=1400.,5.,.6,22.,.320,.060,.016,334000.
M=W+I
D=3800*M
rows=[]
def record(key,value,unit):
    rows.append([key,format(value,'.12g'),unit])
    print(key,format(value,'.8g'),unit)
def w(d):
    return (.000557*d**3-.0442*d*d+1.78*d)/100
def dep(x):
    d=0
    for _ in range(10):
        d-=(w(d)-x)*100/(1.78-.0884*d+.001671*d*d)
    assert 0<=d<=21.1 and abs(w(d)-x)<1e-12
    return d
B0=-dep(S/W);Be=-dep(S/M)
def advance(t,z,h,rhs):
    def inc(z,v,a):return [x+a*y for x,y in zip(z,v)]
    a=rhs(t,z);b=rhs(t+h/2,inc(z,a,h/2));c=rhs(t+h/2,inc(z,b,h/2));d=rhs(t+h,inc(z,c,h))
    return [x+h*(p+2*q+2*r+s)/6 for x,p,q,r,s in zip(z,a,b,c,d)]
def melting(n):
    # Independent variable = kg melted. dH/dm = L+D*dB/dm.
    def rhs(x,z):
        b=-dep(S/(W+x))
        slope=S/(W+x)**2*100/(1.78+.0884*b+.001671*b*b)
        p=G*(z[1]-b);q=U*(T0-b)
        dtdm=(L+D*slope)/(p+q)
        return dtdm,-p*dtdm/C,q*dtdm
    z=[0.,T0,0.]
    for j in range(n):z=advance(j*I/n,z,I/n,rhs)
    t,T,Q=z
    assert abs(C*(T0-T)+Q-L*I-D*(Be-B0))<1e-5
    return t,T,Q
# Exact solution after melting; bath and beverage exchange heat with room.
def after(dt,T):
    p=G/C+(G+U)/D
    r,s=[(p+i*m.sqrt(p*p-4*G*U/(C*D)))/2 for i in (-1,1)]
    a=(s*(T-T0)-G*(T-Be)/C)/(s-r);b=T-T0-a
    temp=T0+a*m.exp(-r*dt)+b*m.exp(-s*dt)
    slope=-a*r*m.exp(-r*dt)-b*s*m.exp(-s*dt)
    return temp,temp+C/G*slope
def root(fn,a,b):
    assert fn(a)*fn(b)<0
    for _ in range(55):
        c=(a+b)/2
        if fn(c)*fn(a)>0:a=c
        else:b=c
    return (a+b)/2
te,Te,Qe=melting(512)
assert abs(te-melting(64)[0])<1e-5
t5=te+root(lambda t:after(t,Te)[0]-5,0,320)
tm=te+root(lambda t:after(t,Te)[0]-after(t,Te)[1],0,600)
assert after(t5+5-te,Te)[0]<5 and abs(t5-435.3402)<.01
for key,v,u in [('B_start',B0,'degC'),('B_melt_end',Be,'degC'),('w_final',100*S/M,'%'),('melt_end',te,'s'),('T_melt_end',Te,'degC'),('t5',t5,'s'),('tmin',tm,'s'),('Tmin',after(tm-te,Te)[0],'degC'),('T900',after(900-te,Te)[0],'degC'),('drink_heat_at_melt_end',C*(T0-Te),'J'),('room_at_melt_end',Qe,'J'),('ice_latent',I*L,'J'),('bath_sensible',D*(Be-B0),'J'),('initial_power',G*(T0-B0),'W'),('mean_power_to_5',C*17/t5,'W'),('room_to_5',I*L+D*(after(t5-te,Te)[1]-B0)-17*C,'J'),('B_at_5',after(t5-te,Te)[1],'degC'),('B_35ppt_Bodnar',-dep(.035),'degC')]:record(key,v,u)
# Independent geometric area illustration. Lid dry, bottom wet.
R=.033;h=.000330/(m.pi*R*R)
A=m.pi*R*(R+2*h);A2=A-2*m.pi*R*.02
for k,v,u in [('height',h*1000,'mm'),('wet_area',A,'m2'),('area_UA_per_m2',G/A,'W/(m2 K)'),('time_ratio_fixed_bath',A/A2,'1')]:record(k,v,u)
# Identifiability test in a prescribed bath. All values simulated.
f=.65;K=5.
def simulate(k,g):
    def rhs(t,z):
        x,y=z
        J=k*(x-y)
        return -J/(f*C),(J-g*y)/((1-f)*C)
    z=[22.,22.];curve=[z]
    for j in range(3600):
        z=advance(j/4,z,.25,rhs);curve.append(z)
    return curve
a,b=simulate(K,G),simulate(f*G,K/f)
dx=max(abs(u[0]-v[0]) for u,v in zip(a,b))
assert dx<1e-10
record('max_core_gap',dx,'K')
for key,v in [('Y60_first',a[240][1]),('Y60_second',b[240][1]),('X60_both',a[240][0])]:record(key,v,'degC')
record('outer_gap_60',abs(a[240][1]-b[240][1]),'K')
# Reinterpret SINTEF summary times, no fitting of invented curves.
for b in (-21.1,-16.):
    k=m.log((21-b)/(5-b))/150
    e=m.exp(-600*k)
    bc=(5-21*e)/(1-e)
    assert abs(bc+(21-bc)*e-5)<1e-10
    record('control_equivalent_for_'+str(b),bc,'degC')
    record('same_G_for_'+str(b),k*C,'W/K')
# Independent data-integrity audit of V2 output (optional).
if len(sys.argv)>1:
    file=Path(sys.argv[1])
    if file.is_dir():raw=(file/'curves.csv').read_bytes()
    else:
        with zipfile.ZipFile(file) as z:raw=z.read('curves.csv')
    curves=[r for r in csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))) if r['case']=='salt']
    assert len(curves)==1801
    mass=energy=err=0.
    for r in curves:
        t,T,B,i,q=[float(r[k]) for k in ('s','T_C','bath_C','ice_g','leak_J')];i/=1000.
        if i>0:mass=max(mass,abs(w(-B)*(M-i)-S))
        energy=max(energy,abs(C*(T0-T)+q-(I-i)*L-D*(B-B0)))
        if t>=te:err=max(err,abs(T-after(t-te,Te)[0]))
    assert mass<1e-10 and energy<1e-5 and err<.001
    print('V2 cross-check: max salt residual kg, heat residual J, post-melt error K',mass,energy,err)
with (out/'results.csv').open('w',encoding='utf-8-sig',newline='') as h:
    writer=csv.writer(h);writer.writerow(['quantity','value','unit']);writer.writerows(rows)

