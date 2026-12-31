"""Réseau STIB de toute la Région : lignes de surface, arrêts et rails, dans le repère du jeu.
usage : reseau.py net.json dossier_sortie   (net.json : github.com/Huntsama/brussels-live, MIT, tiré des données ouvertes STIB-MIVB)"""
import sys,os,json,gzip,re
import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from geo import lambert
D=json.load(open(sys.argv[1])); OUT=sys.argv[2]
# stations de tram souterraines : entre deux d'entre elles, la ligne n'est pas dans la rue
ST={'GARE DU NORD','ROGIER','DE BROUCKERE','BOURSE','ANNEESSENS','LEMONNIER','PORTE DE HAL','PARVIS ST-GILLES','HORTA','ALBERT','DIAMANT','GEORGES HENRI','MONTGOMERY','BOILEAU','SIMONIS'}
def loc(la,lo): x,y=lambert(np.array(la),np.array(lo)); return np.stack([x-148000,y-170000],1)
def pas(P,h):
    L=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))]; m=np.r_[True,np.diff(L)>1e-6]; P,L=P[m],L[m]; q=np.linspace(0,L[-1],max(2,int(L[-1]/h)+1)); return np.stack([np.interp(q,L,P[:,0]),np.interp(q,L,P[:,1])],1)
def doux(P,h,sg): P=pas(P,h); e=P[[0,-1]].copy(); P=gaussian_filter(P,(sg/h,0),mode='nearest'); P[0],P[-1]=e; return P
def alleger(P,tol):
    keep=np.zeros(len(P),bool); keep[[0,-1]]=True; pile=[(0,len(P)-1)]
    while pile:
        a,b=pile.pop()
        if b-a<2: continue
        d=P[b]-P[a]; l=np.hypot(*d)+1e-9; e=np.abs((P[a+1:b]-P[a])@np.array([-d[1],d[0]])/l); k=int(e.argmax())
        if e[k]>tol or b-a>30: k=k+a+1 if e[k]>tol else (a+b)//2; keep[k]=True; pile+=[(a,k),(k,b)]
    return P[keep]
nom=lambda s:' '.join(w if len(w)<2 else w[0]+w[1:].lower() for w in re.split(r'[ ]',s))
lignes=[]; serv={}; rails=[]; occ={}
for p in D['patterns']:
    m=D['lines'][p['line']]['mode']
    for s in p['stops']: serv.setdefault(s,set()).add((m,p['line']))
    if m not in('tram','bus'): continue
    P0=loc(*zip(*p['path'])); L0=np.r_[0,np.cumsum(np.hypot(*np.diff(P0,axis=0).T))]; at=np.array(p['at'],float)*L0[-1]/max(1,p['at'][-1]); N=[D['stops'][s][2] for s in p['stops']]
    # morceaux en surface
    bout=[];deb=0.
    if m=='tram':
        g=[n in ST and not(n=='GARE DU MIDI') for n in N]; deb=at[0] if not g[0] else None
        for k in range(len(N)-1):
            if g[k] and g[k+1]: deb=None
            elif g[k]: deb=(at[k]+at[k+1])/2
            elif g[k+1]:
                if deb is not None: bout.append((deb,(at[k]+at[k+1])/2))
                deb=None
        if deb is not None and not g[-1]: bout.append((deb,L0[-1]))
    else: bout=[(0.,L0[-1])]
    for a,b in bout:
        if b-a<250: continue
        q=np.r_[a,L0[(L0>a)&(L0<b)],b]; P=np.stack([np.interp(q,L0,P0[:,0]),np.interp(q,L0,P0[:,1])],1); P=doux(P,2.,2.2 if m=='tram' else 2.8); L=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))]
        S=[round(float((s-a)/(b-a)*L[-1])) for s in at if a<=s<=b]; Q=alleger(P,.05 if m=='tram' else .2)
        lignes.append([p['line'],m,nom(D['stops'][p['to']][2]),[int(round(v*10)) for w in Q for v in w],S])
        if m!='tram': continue
        # rails : une voie déjà posée ne l'est pas deux fois
        R=doux(P,1.5,1.); libre=[]
        for w in R:
            i,j=int(w[0]//2),int(w[1]//2); libre.append(not any(np.hypot(*(w-v))<1.35 for x in(-1,0,1) for y in(-1,0,1) for v in occ.get((i+x,j+y),())))
        k=0
        while k<len(R):
            if not libre[k]: k+=1; continue
            f=k
            while f<len(R) and libre[f]: f+=1
            if f-k>6: rails.append([int(round(v*10)) for w in alleger(R[max(0,k-1):f+1],.03) for v in w])
            k=f
        for w in R: occ.setdefault((int(w[0]//2),int(w[1]//2)),[]).append(w)
arrets=[]
for s,(la,lo,n,_) in D['stops'].items():
    if s not in serv: continue
    x,y=loc([la],[lo])[0]; L=sorted(serv[s],key=lambda q:(q[0],int(re.sub(r'\D','',q[1]) or 0))); ty=2 if any(q[0]=='tram' for q in L) else 1 if any(q[0]=='bus' for q in L) else 0
    if n in ST and all(q[0]!='bus' for q in L): continue
    arrets.append([round(float(x),1),round(float(y),1),nom(n),[q[1] for q in L if (q[0]!='metro' or ty==0)],ty])
z=gzip.compress(json.dumps(dict(lignes=lignes,arrets=arrets,rails=rails),ensure_ascii=False,separators=(',',':')).encode(),9,mtime=0); open(OUT+'/reseau.bin','wb').write(z)
print('lignes',len(lignes),'points',sum(len(l[3])//2 for l in lignes),'arrêts',len(arrets),'rails km',sum(np.hypot(*np.diff(np.array(r).reshape(-1,2)/10,axis=0).T).sum() for r in rails)/1000,'pièces',len(rails),'Ko',len(z)/1e3)
