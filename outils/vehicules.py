"""Véhicules de Michael van Bonn (3dcity.live, CC BY 4.0) convertis pour le jeu : avant vers +z, roues séparées, trois niveaux de détail.
usage : vehicules.py dossier_glb dossier_makehuman dossier_sortie"""
import sys,os,json,struct,gzip
import numpy as np
SRC,MH,OUT=sys.argv[1:4]; sys.argv=['x',MH,OUT]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from corps import reduire,normales
CT={5121:('u1',1),5123:('<u2',2),5125:('<u4',4),5126:('<f4',4)};NC={'SCALAR':1,'VEC2':2,'VEC3':3,'VEC4':4}
def lire(f):
    b=open(f,'rb').read();n=struct.unpack('<I',b[12:16])[0];g=json.loads(b[20:20+n]);B=b[28+n:]
    def acc(i):
        a=g['accessors'][i];v=g['bufferViews'][a['bufferView']];t,s=CT[a['componentType']];c=NC[a['type']];o=v.get('byteOffset',0)+a.get('byteOffset',0);st=v.get('byteStride',s*c)
        return np.frombuffer(B,t,a['count']*c,o).reshape(-1,c) if st==s*c else np.stack([np.frombuffer(B,t,c,o+k*st) for k in range(a['count'])])
    L=[];par={c:i for i,x in enumerate(g['nodes']) for c in x.get('children',[])}
    def M(i):
        x=g['nodes'][i];R=np.eye(4)
        if 'matrix' in x: R=np.array(x['matrix'],float).reshape(4,4).T
        else:
            X,Y,Z,W=x.get('rotation',[0,0,0,1]);R[:3,:3]=np.array([[1-2*(Y*Y+Z*Z),2*(X*Y-Z*W),2*(X*Z+Y*W)],[2*(X*Y+Z*W),1-2*(X*X+Z*Z),2*(Y*Z-X*W)],[2*(X*Z-Y*W),2*(Y*Z+X*W),1-2*(X*X+Y*Y)]])*np.array(x.get('scale',[1,1,1]));R[:3,3]=x.get('translation',[0,0,0])
        return M(par[i])@R if i in par else R
    for i,x in enumerate(g['nodes']):
        if 'mesh' not in x: continue
        m=M(i)
        for p in g['meshes'][x['mesh']]['primitives']:
            V=acc(p['attributes']['POSITION']).astype(float)@m[:3,:3].T+m[:3,3];N=acc(p['attributes']['NORMAL']).astype(float)@np.linalg.inv(m[:3,:3]);N/=np.linalg.norm(N,axis=1,keepdims=True)+1e-9;L.append([g['materials'][p['material']]['name'],V,N,acc(p['indices']).reshape(-1,3).astype(int)])
    return L
T0=(255,255,255,255);GRIS=(203,205,206,0);BRUN=(112,82,52,0);NOIR=(20,20,23,0)
MAT=dict(paint=(56,T0),glass=(59,(10,12,15,0)),screen=(59,(8,10,12,0)),gloss=(56,(12,12,14,0)),black=(57,NOIR),dark=(57,(24,24,27,0)),well=(57,(10,10,11,0)),under=(57,(30,30,32,0)),grey=(57,(92,95,99,0)),lamp=(45,(255,244,222,0)),light=(45,(255,244,222,0)),red=(45,(200,18,12,0)),tail=(45,(200,18,12,0)),amber=(59,(210,96,12,0)),plate=(63,(255,255,255,0)),rim=(58,(176,180,184,0)),tyre=(57,(22,22,24,0)),hub=(58,(96,99,102,0)),chrome=(55,(235,238,240,0)),steel=(58,(150,153,158,0)),copper=(58,(190,120,80,0)),rail=(56,(214,150,20,0)),bellows=(57,(28,28,31,0)),yellow=(45,(255,196,40,0)),blue=(56,(20,70,190,0)),white=(56,(236,238,238,0)),roof=(56,(150,154,158,0)),upper=(56,GRIS),lower=(56,BRUN),band=(56,GRIS))
def preparer(L,bus=False,police=False,tram=False,rang=0):
    P=[]
    for n,V,N,T in L:
        l,c=MAT[n]
        if bus and n=='paint': c=BRUN
        if bus and n in('white',): l,c=MAT['plate']
        if bus and n=='amber': l=45;c=(230,120,20,0)
        if (bus or tram) and n in('glass',): l=65
        uv=np.zeros((len(V),2))
        if l==63: # plaque : avant et arrière
            z=V[:,2];a,b=z.min(),z.max();u=(z-a)/(b-a+1e-9);av=V[:,0]>0;u=np.where(av,1-u,u);y=V[:,1];yy=np.zeros(len(V))
            for m in(av,~av):
                if m.any(): yy[m]=(y[m]-y[m].min())/(np.ptp(y[m])+1e-9)
            uv=np.stack([u,(yy*.96+.02+rang)/4],1)
        P.append([n,V,N,T,l,c,uv])
    return P
def roues(P):
    """centres des roues, puis numéro de roue de chaque sommet"""
    V=np.concatenate([p[1] for p in P if p[0]=='tyre'] or [np.zeros((0,3))]);C=[]
    if not len(V): return C
    x=np.sort(V[:,0]);cut=np.nonzero(np.diff(x)>.25)[0];b=np.r_[x[0],np.repeat(x[cut],1)]
    for g in np.split(x,cut+1): r=(g[-1]-g[0])/2;C.append((r,(g[0]+g[-1])/2,r)) # hauteur, avance, rayon
    return C
def assembler(P,C,x0=0.,pan=1.):
    Vs=[];Ns=[];Ts=[];Us=[];Ms=[];Cs=[];Ws=[];k=0
    for n,V,N,T,l,c,uv in P:
        w=np.zeros(len(V),int)
        if n in('tyre','rim','hub','chrome') and C:
            for i,(h,x,r) in enumerate(C): w[(np.hypot(V[:,0]-x,V[:,1]-h)<r*1.02)&(np.abs(V[:,2])>.5)]=i+1
        if pan!=1: V=V.copy();m=V[:,1]>3.5;V[m,1]=3.5+(V[m,1]-3.5)*pan
        Vs.append(np.stack([-V[:,2],V[:,1],V[:,0]-x0],1));Ns.append(np.stack([-N[:,2],N[:,1],N[:,0]],1));Ts.append(T+k);Us.append(uv);Ms.append(np.full(len(V),l));Cs.append(np.tile(c,(len(V),1)));Ws.append(w);k+=len(V)
    return [np.concatenate(q) for q in(Vs,Ns,Ts,Us,Ms,Cs,Ws)]
def alleger(P,quoi,k):
    """réduit certaines pièces en soudant leurs sommets"""
    R=[]
    for p in P:
        n,V,N,T,l,c,uv=p
        if n in quoi and len(T)>60:
            q,inv=np.unique(np.round(V,4),axis=0,return_inverse=True);T2=inv.reshape(-1)[T];T2=T2[(T2[:,0]!=T2[:,1])&(T2[:,1]!=T2[:,2])&(T2[:,0]!=T2[:,2])];V2,T2,_,_=reduire(q,T2,np.zeros((len(q),1)),np.zeros(len(q)),max(24,int(len(T2)*k)));N2=normales(V2,T2)
            # arêtes vives : on redouble les sommets par facette quand l'angle est franc
            f=np.cross(V2[T2[:,1]]-V2[T2[:,0]],V2[T2[:,2]]-V2[T2[:,0]]);f/=np.linalg.norm(f,axis=1,keepdims=True)+1e-12;Vn=V2[T2].reshape(-1,3);Nn=N2[T2].reshape(-1,3);ff=np.repeat(f,3,0);d=(Nn*ff).sum(1);Nn=np.where((d<.72)[:,None],ff,Nn);key=np.round(np.c_[Vn,Nn],3);u_,i1,i2=np.unique(key,axis=0,return_index=True,return_inverse=True);R.append([n,Vn[i1],Nn[i1],i2.reshape(-1,3),l,c,np.zeros((len(i1),2)) if l!=63 else uv[:len(i1)]])
        else: R.append(p)
    return R
def ecrire(nom,A,C,x0=0.,avant=0.):
    V,N,T,U,M,Co,W=A
    if len(T)*3>65535*3 or len(V)>65535: raise SystemExit(nom)
    b=np.zeros(len(V),np.dtype([('p','<i2',3),('m','u1'),('x','u1'),('n','i1',4),('u','<i2',2),('c','u1',4)]));b['p']=np.round(V*2500).clip(-32000,32000);b['n'][:,:3]=np.round(N*127);b['m']=M;b['x']=W;b['u']=np.round(U*1024).clip(-32000,32000);b['c']=Co
    t=struct.pack('<h',len(C))+b''.join(struct.pack('<hhh',round(h*100),round((x-x0)*100),int(x>avant)) for h,x,r in C)
    z=gzip.compress(struct.pack('<II',len(V),len(T)*3)+b.tobytes()+T.astype('<u2').tobytes()+(b'\0\0' if (len(T)*3)%2 else b'')*0+t,9);open(f'{OUT}/{nom}.bin','wb').write(z);return len(T),len(z)//1024
os.makedirs(OUT,exist_ok=True);ALL={};tot=0
for i,n in enumerate(['compact','hatchback-sports','sedan','estate','suv','mpv','taxi','police','van','delivery','garbage-truck']):
    r=[]
    for k,f in((0,n+'-max'),(1,n)):
        P=preparer(lire(f'{SRC}/{f}.glb'),rang=i%4);C=roues(P)
        if k==0: P=alleger(P,('tyre',),.30);P=alleger(P,('rim',),.45);P=alleger(P,('lamp','amber','plate2'),.5)
        A=assembler(P,C);r.append(ecrire(f'veh/{n}{k}',A,C));L=float(np.ptp(A[0][:,2]));la=float(np.ptp(A[0][:,0]))
    P=alleger(preparer(lire(f'{SRC}/{n}.glb'),rang=i%4),tuple(MAT),.24);r.append(ecrire(f'veh/{n}2',assembler(P,[]),[]));ALL[n]=[round(L,2),round(la,2)];tot+=sum(q[1] for q in r);print(n,r,C)
def morceau(P,a,b):
    R=[]
    for n,V,N,T,l,c,uv in P:
        m=V[T][:,:,0].mean(1);t=T[(m>=a)&(m<b)]
        if len(t): ids,inv=np.unique(t,return_inverse=True);R.append([n,V[ids],N[ids],inv.reshape(-1,3),l,c,uv[ids]])
    return R
r=[]
for k,f in((0,'-max'),(1,'')):
    P=preparer(lire(f'{SRC}/solo-bus{f}.glb'),bus=True);C=roues(P); P=alleger(P,('tyre','black','lamp','amber','red'),.4) if k==0 else P; r.append(ecrire(f'veh/bus{k}',assembler(P,C),C))
    P=preparer(lire(f'{SRC}/articulated-bus{f}.glb'),bus=True);C=roues(P);be=[p[1][:,0] for p in P if p[0]=='bellows'];xb=float(np.concatenate(be).mean()); P=alleger(P,('tyre','black','lamp','amber','red'),.4) if k==0 else P
    for nm,a,b in(('artA',xb,99),('artB',-99,xb)):
        Q=morceau(P,a,b);c=[q for q in C if a<q[1]<b];x0=(xb+(9.18 if a>-9 else -9.11))/2;r.append(ecrire(f'veh/{nm}{k}',assembler(Q,c,x0),c,x0,3))
    for nm in('tram-cab','tram-mid'):
        P=preparer(lire(f'{SRC}/{nm}{f}.glb'),tram=True);r.append(ecrire(f'veh/{nm}{k}',assembler(P,[],0.,1.95 if nm=='tram-mid' else 1.),[]))
    print('soufflet',xb)
print(r,'total',tot+sum(q[1] for q in r),'Ko');json.dump(dict(taille=ALL,xb=xb),open(OUT+'/veh/liste.json','w'))
