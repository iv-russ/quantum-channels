"""One-wave, budgeted escape-radius experiment; reuses first-card dynamics."""
import argparse, csv, hashlib, json, math, platform, subprocess, sys, time
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm_frechet
from scipy.optimize import minimize, minimize_scalar, brentq
import mpmath as mp
sys.path.insert(0,str(Path(__file__).resolve().parent))
import zero_control as z

ROOT = Path(__file__).resolve().parent
GAMMAS = ['0.00001','0.0001','0.001','0.01','0.1']
RUN = 'run-f75a6435ec5d40a6ac8ed143428651c2'
BOARD, CARD = 'board-zero-control', 'c-dd24ad13'
SERVER = r'C:\Program Files\ResearcherOS\resources\server\researchos-server.exe'
ENGINE = r'C:\Program Files\ResearcherOS\resources\server\_internal'

def save(name, value):
    (ROOT/name).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def project(operation, args):
    req = json.dumps(dict(run_id=RUN,operation=operation,args=args))
    p = subprocess.run([SERVER,'--research-tools'],input=req,encoding='utf-8',capture_output=True,cwd=ENGINE)
    if p.returncode: raise RuntimeError(p.stderr or p.stdout)
    result=json.loads(p.stdout)
    if 'error' in result: raise RuntimeError(str(result))
    return result

def update_live(note):
    r=project('read_report',dict(board_id=BOARD,card_id=CARD))
    content=r['content']
    lines=content.splitlines()
    lines=[('live_note: '+note) if s.startswith('live_note:') else s for s in lines]
    project('write_report',dict(board_id=BOARD,card_id=CARD,content='\n'.join(lines)+'\n'))

def complete(index):
    r=project('read_report',dict(board_id=BOARD,card_id=CARD))
    tasks=[s[6:] for s in r['content'].splitlines() if s.startswith('- [ ] ') or s.startswith('- [x] ')]
    project('complete_subtask',dict(board_id=BOARD,card_id=CARD,task=tasks[index]))
    r=project('read_report',dict(board_id=BOARD,card_id=CARD))
    assert '- [x] '+tasks[index] in r['content']

class BudgetStop(Exception): pass

class Evaluator:
    def __init__(self):
        self.path=ROOT/'evaluations.jsonl'
        self.records=[json.loads(s) for s in self.path.read_text(encoding='utf-8').splitlines()] if self.path.exists() else []
        self.count=len(self.records)
        self.cache={}
        self.local_stop=1200
        self.best=None
    def reserve(self):
        if self.count>=min(1200,self.local_stop): raise BudgetStop()
        self.count+=1
    def log(self,g,u,kind,delta,extra=None):
        rec=dict(index=self.count,gamma=str(g),u=[str(a) for a in u],kind=kind,delta=str(delta),utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))
        if extra: rec.update(extra)
        with self.path.open('a',encoding='utf-8') as f: f.write(json.dumps(rec,ensure_ascii=False)+'\n')
        self.records.append(rec)
    def double(self,u,g,purpose='search'):
        u=np.asarray(u,dtype=float)
        key=(str(g),u.tobytes())
        if key in self.cache:return self.cache[key]
        self.reserve()
        state=z.RHO0.astype(complex).copy()
        deriv=np.zeros((4,9),complex)
        states=[]
        for j,a in enumerate(u):
            mat=(z.L0+float(g)*z.D+a*z.L1)/4
            prop,dprop=expm_frechet(mat,z.L1/4)
            deriv=(prop@deriv.T).T
            deriv[j]+=dprop@state
            state=prop@state
            states.append(state.copy())
        delta=float((state[8]-state[0]).real)
        grad=(deriv[:,8]-deriv[:,0]).real
        result=(delta,grad,np.asarray(states))
        self.cache[key]=result
        self.log(g,[repr(a.item()) for a in u],'float64_'+purpose,repr(delta))
        if delta>0 and max(abs(u))<=12:
            norm=np.linalg.norm(u)/2
            if self.best is None or norm<self.best[0]:self.best=(norm,u.copy(),delta)
        return result
    def precise(self,ustr,g,digits):
        self.reserve()
        with mp.workdps(120):
            val,states=z.high_precision([mp.mpf(s) for s in ustr],g,4,digits,trajectory=True)
        self.log(g,ustr,'decimal_'+str(digits),val)
        return val,states
    def certificate(self,ustr,g):
        self.reserve()
        mp.mp.dps=120
        mp.iv.dps=80
        ctx=mp.iv
        state=list(map(ctx.mpf,z.REAL_INITIAL))
        tails=[]
        for s in ustr:
            rows=z.scaled_rows(ctx.mpf(s),ctx.mpf(g),ctx.mpf(1)/4)
            q=max(1,max(int(mp.ceil(mp.mpf(sum(abs(v) for _,v in row).b))) for row in rows))
            terms=180
            assert q<terms+2
            norm=max(abs(v) for v in state)
            tail=ctx.mpf(q)**(terms+1)/ctx.factorial(terms+1)/(1-ctx.mpf(q)/(terms+2))*norm
            state=z.taylor_action(rows,state,terms)
            state=[v+ctx.mpf([-1,1])*tail.b for v in state]
            tails.append(dict(q=q,terms=terms,tail_upper=str(tail.b)))
        interval=state[2]-state[0]
        bounds=z.interval_strings(interval)
        self.log(g,ustr,'interval80_taylor180',bounds,dict(tails=tails))
        return dict(lower=bounds[0],upper=bounds[1],tails=tails,arithmetic='mpmath interval 80 decimal digits; outward rounded 45-digit endpoints')

def quartic(v):
    h=.25
    def integ(w):return np.expm1(1j*w*h)/(1j*w)
    i1,im2,i3=map(integ,[1,-2,3])
    total=0j
    for j,a in enumerate(v):
        total+=a*a*np.exp(1j*j*h)*(i1-im2)/(3j)
        for k,b in enumerate(v[:j]):
            total+=a*b*np.exp(-2j*j*h+3j*k*h)*im2*i3
    return abs(total)**2

def initial_directions(g):
    c=-2*np.cos(.75)
    raw=np.array([[1,0],[c,1],[1,c],[0,1]],float)
    basis=np.linalg.qr(raw)[0]
    with mp.workdps(100):H=np.array([[float(mp.mpf(a)) for a in row] for row in z.hessian(g,4,90)])
    def direction(theta):return 2*basis@np.array([np.cos(theta),np.sin(theta)])
    def ratio(theta):
        v=direction(theta)
        return -(v@H@v)/2/quartic(v)
    angles=np.arange(128)*np.pi/128
    best=min(angles,key=ratio)
    opt=minimize_scalar(ratio,bounds=(best-np.pi/128,best+np.pi/128),method='bounded',options={'xatol':1e-13})
    witness=raw[:,0];witness=2*witness/np.linalg.norm(witness)
    return direction(opt.x),witness,H,dict(theta=float(opt.x),predicted_radius=math.sqrt(ratio(opt.x)))

def positive_root(ev,v,g,prediction):
    v=2*np.asarray(v)/np.linalg.norm(v)
    upper=max(prediction*1.25,1e-5)
    maxradius=12/max(abs(v))
    upper=min(upper,maxradius)
    def f(r):return ev.double(r*v,g,'ray')[0]
    fu=f(upper)
    for _ in range(12):
        if fu>0:break
        upper=min(upper*1.6,maxradius)
        fu=f(upper)
    if fu<=0:raise ValueError('No positive ray bracket within amplitude cap')
    lower=upper*.5
    for _ in range(30):
        if f(lower)<0:break
        lower*=.5
    else: raise ValueError('No negative ray bracket')
    root=brentq(f,lower,upper,xtol=1e-12,rtol=1e-10,maxiter=45)
    return root*v*(1+1e-5),root

def plot_publish(rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    gs=[float(r['gamma']) for r in rows];rs=[r['norm_l2'] for r in rows]
    ax[0].loglog(gs,rs,'o-',label='Certified upper bound')
    if len(gs)>1:ax[0].loglog(gs,rs[0]*np.sqrt(np.array(gs)/gs[0]),'--',label='sqrt(gamma), anchored at first point')
    ax[0].set(xlabel='Dephasing intensity gamma',ylabel='L2 norm',title='Escape-radius upper bound')
    ax[0].legend(fontsize=7)
    ax[1].semilogx(gs,[r['ratio'] for r in rows],'o-')
    ax[1].set(xlabel='Dephasing intensity gamma',ylabel='L2 norm / sqrt(gamma)',title='Scaling coefficient')
    for a in ax:a.grid(alpha=.25)
    fig.savefig(ROOT/'radius_scaling.png',dpi=180)
    plt.close(fig)
    return project('publish_image',dict(board_id=BOARD,card_id=CARD,source_path=str(ROOT/'radius_scaling.png'),caption=f'Подтверждённые верхние оценки радиуса: {len(rows)} из 5 интенсивностей; источник summary.csv.',section='### 4.1 Результаты'))

def prepare(ev):
    assert ev.count==0,'Preparation already evaluated; do not repeat'
    config=dict(gamma=GAMMAS,N=4,T=1,amplitude_cap=12,max_evaluations=1200,per_gamma=230,reserve=50,optimizer='SLSQP, analytic Frechet gradient',maxiter_per_start=70,ftol=1e-11,normalized_positive_margin=1e-8,radial_safety_factor=1.00001,angle_grid=128,seed=20261214,interval_digits=80,interval_terms=180)
    save('config.json',config)
    manifest=dict(started_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),python=sys.executable,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),commands=['python -X utf8 escape_radius.py prepare']+['python -X utf8 escape_radius.py '+str(i) for i in range(5)],sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in ['zero_control.py','model.md','escape_radius.py','config.json']})
    save('manifest.json',manifest)
    checks=[]
    for g in GAMMAS:
        value,grad,states=ev.double(np.zeros(4),g,'baseline')
        phys=z.physical_metrics(states)
        checks.append(dict(gamma=g,delta=value,**phys))
        assert abs(value)<=1e-12 and phys['trace_error']<=1e-12 and phys['hermiticity_error']<=1e-12 and phys['min_state_eigenvalue']>=-1e-12
    value,grad,states=ev.double([0,0,0,2*np.sqrt(2)*np.pi],'0.1','reference')
    assert abs(1+value-1.96410208)<1e-7
    checks.append(dict(gamma='0.1',reference_J=1+value,**z.physical_metrics(states)))
    save('preparation_checks.json',checks)
    complete(0)
    update_live(f'Подготовка проверена; использовано {ev.count}/1200 вычислений. Начинается поиск. Блокеров нет.')
    print(json.dumps(dict(prepared=True,evaluations=ev.count)))

def run_gamma(ev,index):
    g=GAMMAS[index]; gf=float(g); sg=math.sqrt(gf)
    controls=json.loads((ROOT/'controls.json').read_text(encoding='utf-8')) if (ROOT/'controls.json').exists() else []
    assert all(r['gamma']!=g for r in controls),'Already finished: do not repeat'
    assert len(controls)==index,'Run gamma in configured order'
    begin=ev.count
    v,w,H,info=initial_directions(g)
    starts=[v,w]
    if controls:starts[1]=np.array([float(a) for a in controls[-1]['amplitudes']])
    attempts=[]
    ev.local_stop=min(1200,begin+205)
    candidates=[]
    for j,d in enumerate(starts):
        try:
            d=2*d/np.linalg.norm(d)
            pred=math.sqrt(max(1e-12,-d@H@d/2/quartic(d)))
            initial,root=positive_root(ev,d,g,pred)
            candidates.append(initial)
            def con(x):return ev.double(sg*x,g)[0]/gf**2-1e-8
            def jac(x):return ev.double(sg*x,g)[1]*sg/gf**2
            result=minimize(lambda x:np.dot(x,x)/4,initial/sg,jac=lambda x:x/2,method='SLSQP',bounds=[(-12/sg,12/sg)]*4,constraints=[dict(type='ineq',fun=con,jac=jac)],options=dict(ftol=1e-11,maxiter=70))
            attempts.append(dict(start=j,success=bool(result.success),message=str(result.message),iterations=int(result.nit),fun=float(result.fun)))
            if ev.double(result.x*sg,g)[0]>0:candidates.append(result.x*sg)
        except BudgetStop:
            attempts.append(dict(start=j,stopped='per-gamma search budget'))
            break
    if ev.best is not None:candidates.append(ev.best[1])
    assert candidates,'No feasible candidates'
    best=min(candidates,key=lambda u:np.linalg.norm(u))
    ev.local_stop=min(1200,begin+230)
    try:best,root=positive_root(ev,best,g,np.linalg.norm(best)/2)
    except BudgetStop:
        best=ev.best[1]
        root=None
    # Reserve room for final double, two precision passes and interval pass.
    ev.local_stop=min(1200,begin+240)
    ustr=[repr(float(a)) for a in best]
    d64,grad,states=ev.double(best,g,'final_physical')
    phys=z.physical_metrics(states)
    assert phys['trace_error']<=1e-12 and phys['hermiticity_error']<=1e-12 and phys['min_state_eigenvalue']>=-1e-12
    d60,states60=ev.precise(ustr,g,60)
    d90,states90=ev.precise(ustr,g,90)
    cert=ev.certificate(ustr,g)
    with mp.workdps(100):
        difference=abs(mp.mpf(d60)-mp.mpf(d90))
        assert mp.mpf(d90)>max(mp.mpf('1e-30'),10*difference)
        assert mp.mpf(cert['lower'])>0
        norm=mp.sqrt(sum(mp.mpf(a)**2 for a in ustr)/4)
        normstr=mp.nstr(norm,70)
    row=dict(gamma=g,amplitudes=ustr,norm_l2=float(normstr),norm_l2_decimal=normstr,delta=d90,delta60=d60,delta64=d64,precision_difference=mp.nstr(difference,8),ratio=float(normstr)/sg,certificate=cert,physical=phys,search=info,attempts=attempts,ray_root=root,evaluations_this_gamma=ev.count-begin,evaluations_total=ev.count)
    controls.append(row)
    save('controls.json',controls)
    save('certificates.json',[dict(gamma=r['gamma'],amplitudes=r['amplitudes'],certificate=r['certificate']) for r in controls])
    save('final_trajectories_gamma_'+str(index)+'.json',dict(gamma=g,amplitudes=ustr,real_coordinates=states90))
    with (ROOT/'summary.csv').open('w',encoding='utf-8',newline='') as f:
        fields=['gamma','norm_l2','delta','ratio','evaluations_this_gamma','evaluations_total']
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        writer.writerows({k:r[k] for k in fields} for r in controls)
    if len(controls)==5:complete(1)
    pub=plot_publish(controls)
    update_live(f'Подтверждено {len(controls)}/5 интенсивностей. Последняя γ={g}, норма={float(normstr):.8g}; вычислений {ev.count}/1200. Блокеров нет.')
    print(json.dumps(row,ensure_ascii=False))
    print(json.dumps({'published':pub},ensure_ascii=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage');a=parser.parse_args()
    ev=Evaluator()
    if a.stage=='prepare':prepare(ev)
    else:run_gamma(ev,int(a.stage))
