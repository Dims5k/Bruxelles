"""Pilote et passants, à partir du corps MakeHuman (CC0) : habillage, pose, marche.
usage : corps.py dossier_makehuman dossier_sortie"""
import sys,json,gzip,struct,heapq
import numpy as np
D,OUT=sys.argv[1:3]
V0=[];UV=[];F=[];FT=[];grp=[];c=None
for l in open(D+'/base.obj'):
    if l.startswith('v '): V0.append([float(x) for x in l.split()[1:4]])
    elif l.startswith('vt '): UV.append([float(x) for x in l.split()[1:3]])
    elif l.startswith('g '): c=l[2:].strip()
    elif l.startswith('f ') and c=='body':
        q=[p.split('/') for p in l.split()[1:]]; F.append([int(p[0])-1 for p in q][:4]); FT.append([int(p[1])-1 for p in q][:4])
V0=np.array(V0);UV=np.array(UV);F=np.array([f if len(f)==4 else f+f[-1:] for f in F]);FT=np.array([f if len(f)==4 else f+f[-1:] for f in FT])
SK=json.load(open(D+'/default.mhskel'));W=json.load(open(D+'/default_weights.mhw'))['weights'];B=SK['bones'];noms=list(B);ib={b:i for i,b in enumerate(noms)}
ordre=[];
def visite(b):
    if b in ordre: return
    if B[b]['parent']: visite(B[b]['parent'])
    ordre.append(b)
for b in noms: visite(b)
WW=np.zeros((len(V0),len(noms)),np.float32)
for b,L in W.items():
    for i,w in L: WW[i,ib[b]]=w
WW/=WW.sum(1,keepdims=True)+1e-9
def cible(n,V,k=1.):
    for l in open(f'{D}/{n}.target'):
        if l[0]=='#' or not l.strip(): continue
        i,x,y,z=l.split(); V[int(i)]+=k*np.array([float(x),float(y),float(z)])
def homme(femme=False):
    V=V0.copy(); s='female' if femme else 'male'; cible(f'caucasian-{s}-young',V); cible(f'universal-{s}-young-averagemuscle-averageweight',V); return V
def rot(a,b):
    a=a/np.linalg.norm(a);b=b/np.linalg.norm(b);v=np.cross(a,b);k=float(a@b);K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]);return np.eye(3)+K+K@K/(1+k+1e-9)
def axe(u,t):
    u=np.array(u,float);u/=np.linalg.norm(u);K=np.array([[0,-u[2],u[1]],[u[2],0,-u[0]],[-u[1],u[0],0]]);return np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K@K
class Corps:
    def __init__(s,V,taille):
        y=V[:13380,1]; k=taille/np.ptp(y); s.V=(V-[0,y.min(),0])*k
        s.J={b:s.V[SK['joints'][B[b]['head']]].mean(0) for b in noms}; s.T={b:s.V[SK['joints'][B[b]['tail']]].mean(0) for b in noms}
    def pose(s,R,racine,Vx=None,Wx=None):
        """R : rotation monde imposée par os ; les autres suivent leur parent (ou une rotation relative ('rel',M))"""
        G={};P={}
        for b in ordre:
            p=B[b]['parent']
            if p is None: G[b]=R.get(b,np.eye(3)); P[b]=np.array(racine,float)
            else:
                P[b]=P[p]+G[p]@(s.J[b]-s.J[p]); r=R.get(b); G[b]=G[p] if r is None else (G[p]@r[1] if isinstance(r,tuple) else (r(P[b]) if callable(r) else r))
        s.P,s.G=P,G; GG=np.stack([G[b] for b in noms]); T=np.stack([P[b]-G[b]@s.J[b] for b in noms]); X=s.V if Vx is None else Vx; w=WW if Wx is None else Wx
        return np.einsum('vb,bij,vj->vi',w,GG,X,optimize=True)+w@T
def ik(P,C,l1,l2,pole):
    d=C-P;L=min(np.linalg.norm(d),(l1+l2)*.999);u=d/np.linalg.norm(d);a=(l1*l1-l2*l2+L*L)/(2*L);h=np.sqrt(max(0,l1*l1-a*a));p=pole-(pole@u)*u;p/=np.linalg.norm(p);return P+u*a+p*h
def lisser(V,T,n,k=.5,fixe=None):
    """lissage qui garde le volume"""
    E=np.unique(np.sort(np.concatenate([T[:,[i,(i+1)%T.shape[1]]] for i in range(T.shape[1])]),1),axis=0);E=E[E[:,0]!=E[:,1]];deg=np.bincount(E.ravel(),minlength=len(V))[:,None].clip(1)
    for i in range(n):
        for m in (k,-k*1.02):
            S=np.zeros_like(V);np.add.at(S,E[:,0],V[E[:,1]]);np.add.at(S,E[:,1],V[E[:,0]]);Q=V+m*(S/deg-V)
            if fixe is not None: Q[fixe]=V[fixe]
            V=Q
    return V
def normales(V,T):
    N=np.zeros_like(V);n=np.cross(V[T[:,1]]-V[T[:,0]],V[T[:,2]]-V[T[:,0]]);[np.add.at(N,T[:,i],n) for i in range(3)];return N/(np.linalg.norm(N,axis=1,keepdims=True)+1e-12)
def subdiv(V,Q,*A):
    E={};nv=[V];na=[[a] for a in A];k=len(V);mv=[];Q2=[]
    def mid(a,b):
        nonlocal k
        c=(min(a,b),max(a,b))
        if c not in E: E[c]=k;k+=1;mv.append((a,b,a,b))
        return E[c]
    for q in Q:
        a,b,c,d=q
        if c==d: Q2+= [[a,b,c,c]];continue
        e,f,g,h=mid(a,b),mid(b,c),mid(c,d),mid(d,a);m=k;k+=1;mv.append((a,b,c,d));Q2+=[[a,e,m,h],[e,b,f,m],[m,f,c,g],[h,m,g,d]]
    mv=np.array(mv);r=lambda X:np.concatenate([X,X[mv].mean(1)]);return r(V),np.array(Q2),[r(a) for a in A]
dom=lambda pref:sum(WW[:,ib[b]] for b in noms if any(b.startswith(p) for p in pref))
TETE=dom(['head','jaw','special','tongue','oris','levator','risor','temporalis','oculi','eye','orbic']);COU=dom(['neck']);MAIN=dom(['wrist','metacarpal','finger']);AVB=dom(['lowerarm']);BRAS=dom(['upperarm']);JAMBE=dom(['lowerleg']);CUISSE=dom(['upperleg']);PIED=dom(['foot','toe']);TORSE=dom(['spine','clavicle','shoulder','breast']);BASSIN=dom(['root','pelvis'])
def piece(C,masque,liss,ep,nsub=0,drape=None,bords=()):
    """isole des faces, lisse, épaissit ; rend V,Q,uv,W"""
    q=F[masque];t=FT[masque];ids,inv=np.unique(q,return_inverse=True);Q=inv.reshape(q.shape);V=C.V[ids];w=WW[ids];uv=np.zeros((len(ids),2));uv[Q]=UV[t]
    V=lisser(V,Q,liss) if liss else V
    if drape: V=tomber(V,w,*drape);V=lisser(V,Q,4)
    V=ourlet(V,Q,bords)
    N=normales(V,np.concatenate([Q[:,[0,1,2]],Q[:,[0,2,3]]]));V=V+N*(ep(V)[:,None] if callable(ep) else ep)
    for i in range(nsub): V,Q,(uv,w)=subdiv(V,Q,uv,w);V=lisser(V,Q,2,.35)
    return V,Q,uv,w
def tomber(V,w,y0,y1,force=1.):
    """le tissu ne suit pas chaque creux du corps : il tend d'une bosse à l'autre"""
    br=sum(w[:,ib[b]] for b in noms if b.startswith(('upperarm','lowerarm','wrist')))+.0;m=(br<.55)&(V[:,1]>y0)&(V[:,1]<y1);P=V[m];cz=np.interp(P[:,1],*(lambda h:(h,[np.mean([P[np.abs(P[:,1]-q)<.05][:,2].min(),P[np.abs(P[:,1]-q)<.05][:,2].max()]) for q in h]))(np.linspace(P[:,1].min(),P[:,1].max(),14)))
    th=np.arctan2(P[:,0],P[:,2]-cz);r=np.hypot(P[:,0],P[:,2]-cz);NT,NY=64,40;it=((th+np.pi)/(2*np.pi)*NT).astype(int)%NT;iy=((P[:,1]-P[:,1].min())/(np.ptp(P[:,1])+1e-9)*(NY-1)).round().astype(int);G=np.zeros((NT,NY));np.maximum.at(G,(it,iy),r)
    from scipy.ndimage import grey_dilation,gaussian_filter,grey_erosion,map_coordinates
    G=grey_erosion(grey_dilation(G,(17,5),mode='wrap'),(13,1),mode='wrap');G=gaussian_filter(G,(2.2,1.3),mode=('wrap','nearest'));r2=map_coordinates(G,[(th+np.pi)/(2*np.pi)*NT-.5,(P[:,1]-P[:,1].min())/(np.ptp(P[:,1])+1e-9)*(NY-1)],order=1,mode='grid-wrap');k=force*np.clip((.55-br[m])/.4,0,1)*np.clip((y1-.03-P[:,1])/.13,0,1);r3=r+(np.maximum(r2,r)-r)*k;o=V.copy();o[m,0]=np.sin(th)*r3;o[m,2]=cz+np.cos(th)*r3;return o
def ourlet(V,Q,test):
    """bord franc : les sommets du bord libre s'alignent"""
    c={}
    for q in Q:
        for i in range(4):
            a,b=q[i],q[(i+1)%4]
            if a!=b: e=(min(a,b),max(a,b));c[e]=c.get(e,0)+1
    b=np.zeros(len(V),bool)
    for e,k in c.items():
        if k==1: b[list(e)]=True
    for t in test: m=b&t(V);V[m,1]=V[m,1].mean() if m.any() else 0
    return V
def tri(Q): return np.array([t for a,b,c,d in Q for t in ((a,b,c),(a,c,d)) if len(set(t))==3])
def reduire(V,T,W_,mat,n,poids=None):
    """effondre les arêtes les moins utiles (quadriques) jusqu'à n triangles"""
    T=[list(t) for t in T];vt=[set() for _ in V]
    for i,t in enumerate(T): [vt[a].add(i) for a in t]
    Qd=np.zeros((len(V),4,4));
    for t in T:
        a,b,c=V[t];m=np.cross(b-a,c-a);l=np.linalg.norm(m)
        if l<1e-12: continue
        p=np.append(m/l,-(m/l)@a);K=np.outer(p,p)*l*(1 if poids is None else poids[t].mean())
        for a in t: Qd[a]+=K
    bord=np.zeros(len(V),bool);cnt={}
    for t in T:
        for i in range(3): e=tuple(sorted((t[i],t[(i+1)%3])));cnt[e]=cnt.get(e,0)+1
    for (a,b),k in cnt.items():
        if k==1 or mat[a]!=mat[b]: bord[a]=bord[b]=True
    V=V.copy();ver=np.zeros(len(V),int);viv=[True]*len(T);H=[]
    def cout(a,b):
        p=np.append((V[a]+V[b])/2 if bord[a]==bord[b] else (V[a] if bord[a] else V[b]),1);return float(p@(Qd[a]+Qd[b])@p)+1e-7*np.linalg.norm(V[a]-V[b])*(30 if bord[a] or bord[b] else 1),p[:3]
    for a,b in cnt: heapq.heappush(H,(cout(a,b)[0],a,b,0,0))
    reste=len(T)
    while reste>n and H:
        k,a,b,x,y=heapq.heappop(H)
        if ver[a]!=x or ver[b]!=y or mat[a]!=mat[b] or not vt[a] or not vt[b]: continue
        p=cout(a,b)[1];ok=True
        for i in (vt[a]|vt[b])-(vt[a]&vt[b]):
            t=T[i];o=[V[j] for j in t];q=[p if j in(a,b) else V[j] for j in t];n0=np.cross(o[1]-o[0],o[2]-o[0]);n1=np.cross(q[1]-q[0],q[2]-q[0])
            if n0@n1<.15*np.linalg.norm(n0)*np.linalg.norm(n1): ok=False;break
        if not ok: continue
        V[a]=p;Qd[a]+=Qd[b];W_[a]=(W_[a]+W_[b])/2;bord[a]|=bord[b]
        for i in list(vt[a]&vt[b]): viv[i]=False;reste-=1;[vt[j].discard(i) for j in T[i]]
        for i in list(vt[b]): T[i]=[a if j==b else j for j in T[i]];vt[a].add(i)
        vt[b]=set();ver[a]+=1;ver[b]+=1;vois={j for i in vt[a] for j in T[i]}-{a}
        for j in vois:
            e=(min(a,j),max(a,j));heapq.heappush(H,(cout(*e)[0],e[0],e[1],ver[e[0]],ver[e[1]]))
    T=np.array([t for t,v in zip(T,viv) if v]);ids,inv=np.unique(T,return_inverse=True);return V[ids],inv.reshape(T.shape),W_[ids],mat[ids]
def bruit3(p,s=0):
    r=0
    for k,(a,b,c,d) in enumerate([(31,17,23,1.),(47,-29,13,.7),(19,53,-37,.6),(71,41,59,.35)]): r=r+d*np.sin(p@np.array([a,b,c])+s+k*1.7+1.5*np.sin(p@np.array([c,a,-b])*.5+k))
    return r/2.6
CUIR,TOILE,PEAU,CAOU,CHEV=52,53,54,57,61
def ecrire(nom,V,T,N,uv,mat,col,extra=b''):
    b=np.zeros(len(V),np.dtype([('p','<i2',3),('m','u1'),('x','u1'),('n','i1',4),('u','<i2',2),('c','u1',4)]));b['p']=np.round(V*10000).clip(-32000,32000);b['n'][:,:3]=np.round(N*127);b['m']=mat;b['u']=np.round(uv*1024).clip(-32000,32000);b['c']=col
    d=struct.pack('<II',len(V),len(T)*3)+b.tobytes()+T.astype('<u2').tobytes()+extra;open(f'{OUT}/{nom}.bin','wb').write(gzip.compress(d,9));print(nom,len(V),'sommets',len(T),'triangles',len(gzip.compress(d,9))//1024,'Ko')
# ---------- le pilote ----------
def pilote():
    C=Corps(homme(),1.80);y=C.V[:,1];hy=C.J['upperleg01.L'][1];P=[];moy=lambda M:M[F].mean(1);fy=C.V[F].mean(1)[:,1];
    m_main=moy(MAIN)>.5;m_tete=moy(TETE)>.45;m_cou=(moy(COU)>.5)&~m_tete;bras=moy(AVB+BRAS);jam=moy(JAMBE+CUISSE+PIED);poig=lambda V:np.zeros(len(V))
    gy=C.J['lowerleg01.L'][1];botte=(moy(PIED+JAMBE)>.5)&(fy<gy*.55);haut=(~m_main)&(~m_tete)&(fy>hy+.035)|((bras>.5)&~m_main);bas=(fy>.15)&(~m_main)&(fy<hy+.10)&(bras<.4)
    # la taille du blouson serre, les manches flottent un peu
    pieces=[('blouson',haut&~m_cou,10,lambda V:.017+.010*np.exp(-((V[:,1]-hy-.12)/.06)**2)*0+.006*(np.abs(V[:,0])>.2),1,CUIR,(52,40,33)),('col',m_cou&(fy>0),4,.017,1,CUIR,(46,35,29)),('jean',bas,8,lambda V:.012+.014*(V[:,1]<gy*.6),1,TOILE,(47,53,64)),('gants',m_main,2,.0045,0,CUIR,(20,20,22)),('bottes',botte,26,lambda V:.013+.006*(V[:,1]<.05),1,CUIR,(30,24,21))]
    R={};pen=np.radians(27);rx=lambda t:axe([1,0,0],t);R['root']=rx(np.radians(8));R['spine05']=rx(pen*.75);R['spine04']=rx(pen);R['spine03']=rx(pen*1.12);R['spine02']=rx(pen*1.22);R['spine01']=rx(pen*1.25);R['neck01']=rx(np.radians(20));R['neck02']=rx(np.radians(12));R['neck03']=rx(np.radians(6));R['head']=rx(np.radians(2))
    hanche=np.array([0,.965,-.27]);
    for s,sx in(('L',1),('R',-1)):
        J=C.J;cib_g=np.array([sx*.365,1.035,.335]);cib_p=np.array([sx*.215,.40,-.20]);lb=np.linalg.norm(J['lowerarm01.'+s]-J['upperarm01.'+s]);la=np.linalg.norm(J['wrist.'+s]-J['lowerarm01.'+s]);lc=np.linalg.norm(J['lowerleg01.'+s]-J['upperleg01.'+s]);lj=np.linalg.norm(J['foot.'+s]-J['lowerleg01.'+s]);mem={}
        def bra(p,s=s,g=cib_g,lb=lb,la=la,sx=sx,mem=mem):
            co=ik(p,g+np.array([sx*.0,.035,-.085]),lb,la,np.array([sx*.50,-.95,-.25]));mem['c']=co;return rot(J['lowerarm01.'+s]-J['upperarm01.'+s],co-p)
        R['upperarm01.'+s]=bra;R['lowerarm01.'+s]=lambda p,s=s,g=cib_g,sx=sx:rot(J['wrist.'+s]-J['lowerarm01.'+s],g+np.array([0,.035,-.085])-p)
        # main : les doigts entourent la poignée
        d0=J['finger3-1.'+s]-J['wrist.'+s];ax=axe([0,1,0],0)
        R['wrist.'+s]=lambda p,d0=d0,sx=sx,s=s:base_main(C,s,sx)
        for f in range(2,6):
            for k,a in((1,1.05),(2,1.25),(3,.9)): R[f'finger{f}-{k}.{s}']=('rel',axe(axe_doigt(C,s),a))
        R[f'finger1-2.{s}']=('rel',axe(axe_doigt(C,s),.5));R[f'finger1-3.{s}']=('rel',axe(axe_doigt(C,s),.6))
        def cui(p,s=s,g=cib_p,lc=lc,lj=lj,sx=sx):
            ge=ik(p,g+np.array([0,.07,-.02]),lc,lj,np.array([sx*.20,.55,1.]));return rot(J['lowerleg01.'+s]-J['upperleg01.'+s],ge-p)
        R['upperleg01.'+s]=cui;R['lowerleg01.'+s]=lambda p,s=s,g=cib_p:rot(J['foot.'+s]-J['lowerleg01.'+s],g+np.array([0,.07,-.02])-p);R['foot.'+s]=axe([0,1,0],sx*.12)@rx(np.radians(14))
    Vs=[];Ts=[];Us=[];Ms=[];Cs=[];n=0
    for nom,mk,li,ep,ns,mat,col in pieces:
        V,Q,uv,w=piece(C,mk,li,ep,ns,(hy-.05,C.J['neck01'][1]-.02) if nom=='blouson' else None,{'blouson':[lambda V:V[:,1]<hy+.2],'jean':[lambda V:(V[:,1]<gy)&(V[:,0]>0),lambda V:(V[:,1]<gy)&(V[:,0]<0)]}.get(nom,()));X=C.pose(R,hanche,V,w);T=tri(Q);X=lisser(X,Q,3,.4)
        if nom in('blouson','jean','col'):
            N=normales(X,T);z=[C.P['lowerarm01.L'],C.P['lowerarm01.R'],C.P['lowerleg01.L'],C.P['lowerleg01.R']];pli=(.55 if nom=='blouson' else .30)+sum(np.exp(-(np.linalg.norm(X-q,axis=1)/.11)**2) for q in z)*1.1+1.3*np.exp(-((X[:,1]-1.04)/.08)**2)
            b=bruit3(V*np.array([.55,1.5,.55]),3);b=np.sign(b)*np.abs(b)**.7;X=X+N*(b*pli*(.0085 if nom!='jean' else .0070))[:,None]
        if nom=='blouson': # bas du blouson évasé par-dessus le jean
            pass
        Vs.append(X);Ts.append(T+n);n+=len(X);Us.append(uv*7);Ms.append(np.full(len(X),mat));c=np.tile(np.array(col+(0,),float),(len(X),1))
        if nom=='blouson': # coutures : épaules, milieu du dos, bas élastiqué
            c[(np.abs(V[:,1]-1.40)<.007)&(np.abs(V[:,0])<.17),:3]*=.45;c[V[:,1]<hy+.045,:3]*=.62;c[(np.abs(V[:,0])<.005)&(V[:,1]<1.40),:3]*=.55
        if nom=='bottes': c[V[:,1]<.022,:3]=(14,14,15)
        if nom=='jean': c[:,:3]*=(1+.16*np.clip(bruit3(V*.6,9),-1,1))[:,None];
        Cs.append(c)
    V=np.concatenate(Vs);T=np.concatenate(Ts);N=normales(V,T);global TESTE;TESTE=(V,T,N,np.concatenate(Cs));print('tete',C.P['head'],'poignets',C.P['wrist.L'],'hanche',C.P['upperleg01.L'],'genou',C.P['lowerleg01.L'],'pied',C.P['foot.L'],'dos',C.P['spine01']);ecrire('pilote',V,T,N,np.concatenate(Us),np.concatenate(Ms),np.concatenate(Cs).clip(0,255))
def axe_doigt(C,s):
    """axe de flexion : une rotation positive ferme la main vers la paume (tournée vers le sol au repos)"""
    a=C.J['finger5-1.'+s]-C.J['finger2-1.'+s];f=C.J['finger3-1.'+s]-C.J['wrist.'+s];a-=(a@f)/(f@f)*f;return a*(1 if np.cross(a,f)[1]<0 else -1)
def base_main(C,s,sx):
    """oriente la main : doigts vers l'avant et le bas, paume sur la poignée"""
    f=C.J['finger3-1.'+s]-C.J['wrist.'+s];f/=np.linalg.norm(f);l=C.J['finger2-1.'+s]-C.J['finger5-1.'+s];l-=(l@f)*f;l/=np.linalg.norm(l);A=np.stack([f,l,np.cross(f,l)],1);f2=np.array([-sx*.05,-.30,.95]);f2/=np.linalg.norm(f2);l2=np.array([-sx*1.,.0,-.12]);l2-=(l2@f2)*f2;l2/=np.linalg.norm(l2);return np.stack([f2,l2,np.cross(f2,l2)],1)@A.T
def jupe(V,w,hy):
    w=w.copy();k=np.clip((hy+.02-V[:,1])/.1,0,1)[:,None]*.62;r=np.zeros_like(w);r[:,ib['root']]=.5;r[:,ib['upperleg01.L']]=.25;r[:,ib['upperleg01.R']]=.25;br=sum(w[:,ib[b]] for b in noms if b.startswith(('upperarm','lowerarm','wrist')))[:,None];k=k*(br<.3);return w*(1-k)+r*k
# ---------- les passants ----------
NF=12
def passant(femme,n=2600):
    C=Corps(homme(femme),1.67 if femme else 1.79);fy=C.V[F].mean(1)[:,1];moy=lambda M:M[F].mean(1);hy=C.J['upperleg01.L'][1];bras=moy(AVB+BRAS);mt=moy(TETE)>.45;mm=moy(MAIN)>.5;mc=(moy(COU)>.5)&~mt;pied=(moy(PIED+JAMBE)>.5)&(fy<(.34 if femme else .15));haut=(fy>hy-(.16 if femme else .06))&~mt&~mm&~mc|((bras>.5)&~mm);bas=(fy>(.26 if femme else .075))&(~mm)&(fy<hy+.05)&(bras<.4)
    ty=C.J['head'];fz=C.V[F].mean(1);cr=mt&((fz[:,1]>ty[1]+.115)|(fz[:,2]<ty[2]-(.005 if not femme else -.02)))
    L=[(haut,12,lambda V:.020+.012*(V[:,1]<hy+.12),TOILE,(255,255,255,255)),(bas,9,.012,TOILE,(40,46,60,0) if not femme else (28,28,33,0)),(pied,22,.014 if not femme else .017,CUIR,(28,24,22,0)),(mm,1,.001,PEAU,(205,160,132,0)),(mc|(mt&~cr),0,.0,PEAU,(208,162,134,0)),(cr,4,(lambda V:.016+.03*np.clip((ty[1]+.06-V[:,1])/.15,0,1)) if femme else .009,CHEV,(52,36,26,0) if not femme else (74,50,32,0))]
    Vs=[];Ts=[];Ws=[];Ms=[];k=0
    for i,(mk,li,ep,mat,col) in enumerate(L): V,Q,uv,w=piece(C,mk,li,ep,0,(hy-.2,C.J['neck01'][1]-.02) if i==0 else None,{0:[lambda V:V[:,1]<hy+.1],1:[lambda V:(V[:,1]<.5)&(V[:,0]>0),lambda V:(V[:,1]<.5)&(V[:,0]<0)],2:[lambda V:V[:,0]>0,lambda V:V[:,0]<0]}.get(i,()));w=jupe(V,w,hy) if i==0 else w;Vs.append(V);Ts.append(tri(Q)+k);Ws.append(w);Ms.append(np.full(len(V),i));k+=len(V)
    oe=(C.J['eye.L']+C.J['eye.R'])/2;tout=np.concatenate(Vs);po=np.where((np.concatenate(Ms)==4)&(tout[:,2]>oe[2]-.05)&(np.abs(tout[:,1]-oe[1]+.02)<.12),14.,1.)
    V,T,w,m=reduire(np.concatenate(Vs),np.concatenate(Ts),np.concatenate(Ws),np.concatenate(Ms),n,po);w/=w.sum(1,keepdims=True);im=[];rx=lambda t:axe([1,0,0],t);J=C.J
    for f in range(NF+1):
        p=f/NF*2*np.pi;R={'root':axe([0,1,0],-.09*np.sin(p)),'spine03':axe([0,1,0],.10*np.sin(p))@rx(.05),'neck01':rx(.03)}
        for s,sx,q in(('L',1,p),('R',-1,p+np.pi)):
            a=-.40*np.sin(q)*(f<NF)+(.03*sx)*(f==NF);g=(.05 if f==NF else 1)*(.10+.95*max(0,np.sin(q-.0+np.pi/2+.35))**1.5*(1 if np.cos(q)>-.35 else .4));c0=rot(J['lowerleg01.'+s]-J['upperleg01.'+s],np.array([sx*.04,-1,.02]));R['upperleg01.'+s]=rx(a-g*.18)@c0;R['lowerleg01.'+s]=rx(a-g*.18+g)@rot(J['foot.'+s]-J['lowerleg01.'+s],np.array([0,-1,0.]));R['foot.'+s]=rx(a*.5+g*.55-.05)@axe([0,1,0],sx*.1)
            b=.34*np.sin(q)*(f<NF)+.04*(f==NF);R['upperarm01.'+s]=rx(b)@rot(J['lowerarm01.'+s]-J['upperarm01.'+s],np.array([sx*.16,-1,-.04]));R['lowerarm01.'+s]=rx(b-.28-.15*max(0,-np.sin(q))*(f<NF))@rot(J['wrist.'+s]-J['lowerarm01.'+s],np.array([sx*.03,-1,.0]))
            for d in range(2,6):
                for u in(1,2): R[f'finger{d}-{u}.{s}']=('rel',axe(axe_doigt(C,s),.35))
        X=C.pose(R,[0,1,0],V,w);X[:,1]-=X[:,1].min();im.append((X,normales(X,T)))
    col=np.array([L[i][4] for i in m]);mat=np.array([L[i][3] for i in m]);ex=b''.join(np.c_[np.round(X*10000),np.round(N*32000)].astype('<i2').tobytes() for X,N in im);uv=np.where((m==4)[:,None],np.stack([V[:,0]/.1,((V[:,1]-oe[1])/.1).clip(-4,3)+(20 if femme else 0)],1),[0.,-9.]);print('yeux',C.J['eye.L'],'bouche',C.J['oris05'],C.J['oris01'],'visage',C.J['jaw']);ecrire(('femme' if femme else 'homme')+('' if n>1500 else '2'),im[0][0],T,im[0][1],uv,mat,col,ex);return im,T,col
def assis(nom,hanche,pen,main_,pied,NF_=1,tete=True,n=1700,couleurs=None):
    """cycliste ou motard de la circulation"""
    C=Corps(homme(False),1.78);fy=C.V[F].mean(1)[:,1];moy=lambda M:M[F].mean(1);hy=C.J['upperleg01.L'][1];bras=moy(AVB+BRAS);mt=moy(TETE)>.45;mm=moy(MAIN)>.5;mc=(moy(COU)>.5)&~mt;pc=(moy(PIED+JAMBE)>.5)&(fy<.13);haut=((fy>hy)&~mt&~mm&~mc)|((bras>.5)&~mm);bas=(fy>.075)&(~mm)&(fy<hy+.05)&(bras<.4);fz=C.V[F].mean(1);ty=C.J['head'];cr=mt&((fz[:,1]>ty[1]+.115)|(fz[:,2]<ty[2]-.005));c=couleurs or{}
    L=[(haut,12,.022,c.get('h',TOILE),(255,255,255,255)),(bas,9,.012,TOILE,(38,42,54,0)),(pc,22,.014,CUIR,(28,24,22,0)),(mm,1,.004,c.get('g',PEAU),c.get('gc',(205,160,132,0))),(mc|(mt&~cr),0,.0,PEAU,(208,162,134,0)),(cr,4,.009,CHEV,(52,36,26,0))]
    if not tete: L=L[:4]
    Vs=[];Ts=[];Ws=[];Ms=[];k=0
    for i,(mk,li,ep,mat,col) in enumerate(L): V,Q,uv,w=piece(C,mk,li,ep,0,(hy-.05,C.J['neck01'][1]-.02) if i==0 else None);Vs.append(V);Ts.append(tri(Q)+k);Ws.append(w);Ms.append(np.full(len(V),i));k+=len(V)
    V,T,w,m=reduire(np.concatenate(Vs),np.concatenate(Ts),np.concatenate(Ws),np.concatenate(Ms),n);w/=w.sum(1,keepdims=True);rx=lambda t:axe([1,0,0],t);J=C.J;im=[]
    for f in range(NF_):
        p=np.radians(pen);R={'root':rx(p*.3),'spine05':rx(p*.7),'spine04':rx(p*.9),'spine03':rx(p),'spine02':rx(p*1.1),'spine01':rx(p*1.1),'neck01':rx(p*.6),'neck02':rx(p*.3),'neck03':rx(p*.1),'head':rx(0.02)}
        for s,sx in(('L',1),('R',-1)):
            g=np.array([sx*main_[0],main_[1],main_[2]]);q=pied(sx,f/NF_*2*np.pi);l=lambda a,b:np.linalg.norm(J[a+'.'+s]-J[b+'.'+s]);lb,la,lc,lj=l('lowerarm01','upperarm01'),l('wrist','lowerarm01'),l('lowerleg01','upperleg01'),l('foot','lowerleg01');po=g+np.array([0,.035,-.085])
            R['upperarm01.'+s]=lambda P,s=s,po=po,lb=lb,la=la,sx=sx:rot(J['lowerarm01.'+s]-J['upperarm01.'+s],ik(P,po,lb,la,np.array([sx*.5,-.95,-.2]))-P);R['lowerarm01.'+s]=lambda P,s=s,po=po:rot(J['wrist.'+s]-J['lowerarm01.'+s],po-P);R['wrist.'+s]=lambda P,s=s,sx=sx:base_main(C,s,sx)
            for d in range(2,6):
                for u,a in((1,1.),(2,1.2)): R[f'finger{d}-{u}.{s}']=('rel',axe(axe_doigt(C,s),a))
            ch=q+np.array([0,.09,-.06]);R['upperleg01.'+s]=lambda P,s=s,ch=ch,lc=lc,lj=lj,sx=sx:rot(J['lowerleg01.'+s]-J['upperleg01.'+s],ik(P,ch,lc,lj,np.array([sx*.12,.5,1.]))-P);R['lowerleg01.'+s]=lambda P,s=s,ch=ch:rot(J['foot.'+s]-J['lowerleg01.'+s],ch-P);R['foot.'+s]=rx(.12)
        X=C.pose(R,hanche,V,w);im.append((X,normales(X,T)))
    ex=b''.join(np.c_[np.round(X*10000),np.round(N*32000)].astype('<i2').tobytes() for X,N in im) if NF_>1 else b'';print(nom,'tete',C.P['head']);ecrire(nom,im[0][0],T,im[0][1],np.zeros((len(V),2)),np.array([L[i][3] for i in m]),np.array([L[i][4] for i in m]),ex);return im,T,np.array([L[i][4] for i in m])
def circulation():
    a=assis('cycliste',[0,1.02,-.20],24,(.27,1.06,.40),lambda sx,p:np.array([sx*.11,.30+.165*np.cos(p+(0 if sx>0 else np.pi)),.06+.165*np.sin(p+(0 if sx>0 else np.pi))]),12)
    b=assis('motard',[0,.965,-.27],27,(.365,1.035,.335),lambda sx,p:np.array([sx*.2,.40,-.16]),1,False,1700,dict(h=CUIR,g=CUIR,gc=(24,24,26,0)));return a,b
if __name__=='__main__':
    if 'passants' not in sys.argv: pilote()
    passant(False,4300);passant(True,4300);passant(False,620);passant(True,620)
    if 'passants' not in sys.argv: circulation()
