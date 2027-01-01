"""Transforme les fichiers UrbIS (CC0) de la Région en morceaux de ville légers pour le jeu.
usage : construire.py dossier_batiments_a dossier_batiments_b dossier_rues dossier_sortie"""
import sys,os,gzip,json,math,random,struct,glob
import numpy as np
from collections import defaultdict
from scipy.interpolate import griddata
from scipy.ndimage import distance_transform_edt,gaussian_filter
from PIL import Image,ImageDraw
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from shp import *
A,Bd,R,OUT=sys.argv[1:5]; os.makedirs(OUT,exist_ok=True)
X0,Y0,LX,LY,CH=148000,170000,2000,1000,128
O=np.array([X0,Y0]); random.seed(7)
S_=dict(brique=0,blanc=1,creme=2,annees60=3,verre=4,pierre=5,guilde=6,moderne=7,briquejaune=8,gothique=9)
GF=dict(bois=20,vitrine=21,cafe=22,maison=23,arcade=24,bureau=25,garage=26,volet=27)
TUILE,ARDOISE,PLAT,ASPH,PAVE,DALLE,HERBE,GRAVIER,COUR,PLACE,BORD=30,31,32,33,34,35,36,37,38,39,40
# ---------- relief ----------
n,F,o=dbf(R+'/ContourLines.dbf'); cel=defaultdict(lambda:[0,0,0,0])
for a,(i,t,b) in zip(o,shp(R+'/ContourLines.shp')):
    z=float(a['Z'])
    for r in poly(b):
        for (x,y) in r[::3]-O:
            if -60<x<LX+60 and -60<y<LY+60: c=cel[(int(x//4),int(y//4))]; c[0]+=x;c[1]+=y;c[2]+=z;c[3]+=1
P=np.array([[c[0]/c[3],c[1]/c[3],c[2]/c[3]] for c in cel.values()]); PAS=4; NX,NY=LX//PAS+1,LY//PAS+1
gx,gy=np.meshgrid(np.arange(NX)*PAS,np.arange(NY)*PAS); T=griddata(P[:,:2],P[:,2],(gx,gy),'linear'); m=np.isnan(T); T[m]=griddata(P[:,:2],P[:,2],(gx[m],gy[m]),'nearest'); 
# De vraies rues : jamais plus de 7 % de pente. Les marches brusques des courbes de niveau (murs, talus, escaliers) sont étalées, puis arrondies.
def adoucir(T,pente):
    T=gaussian_filter(T,3.); D=[(0,1,1.),(1,0,1.),(1,1,2**.5),(1,-1,2**.5)]
    def env(A):
        for _ in range(400):
            B_=A.copy()
            for dy,dx,l in D:
                for sy,sx in((dy,dx),(-dy,-dx)):
                    q=np.full_like(A,1e9); ys,xs=slice(max(0,sy),NY+min(0,sy)),slice(max(0,sx),NX+min(0,sx)); yo,xo=slice(max(0,-sy),NY+min(0,-sy)),slice(max(0,-sx),NX+min(0,-sx)); q[ys,xs]=A[yo,xo]+pente*PAS*l; A=np.minimum(A,q)
            if np.abs(A-B_).max()<1e-3: break
        return A
    return gaussian_filter((env(T)-env(-T))/2,4.5)
T=adoucir(T,.07); g_=np.hypot(*np.gradient(T,PAS))*100; print('pente max %.1f %%, 95e centile %.1f %%'%(g_.max(),np.percentile(g_,95)))
def sol(x,y):
    u=min(max(x/PAS,0),NX-1.001); v=min(max(y/PAS,0),NY-1.001); i,j=int(u),int(v); u-=i;v-=j
    return (T[j,i]*(1-u)+T[j,i+1]*u)*(1-v)+(T[j+1,i]*(1-u)+T[j+1,i+1]*u)*v
# ---------- Mont des Arts : le jardin est une dalle horizontale (même calcul que montArts dans terrain.js) ----------
MA_S,MA_E,MA_W=[38.64, 39.32, 39.97, 40.61, 41.22, 41.79, 42.31, 42.77, 43.2, 43.63, 44.07, 44.55, 45.06, 45.59, 46.13, 46.68, 47.26],[48.53, 48.58, 48.53, 48.39, 48.21, 48.0, 47.8, 47.59, 47.36, 47.11, 46.8, 46.46],[40.39, 40.36, 40.27, 40.12, 39.93, 39.71, 39.51, 39.35, 39.28, 39.26, 39.26, 39.19]
MA_O,MA_U,MA_V=np.array([1111.9,424.7]),np.array([.7312,-.6822]),np.array([.6822,.7312])
def ma_uv(x,y): a,b=x-1111.9,y-424.7; return a*.7312-b*.6822,a*.6822+b*.7312
def montarts(u,v):
    if u<=-1 or u>=141 or v<=-38.5 or v>=62: return None
    def lu(L,t): t=min(max(t,0),len(L)-1.001); i=int(t); return L[i]+(L[i+1]-L[i])*(t-i)
    S=lu(MA_S,(u+10)/10); a=abs(v); bo=lambda t:min(max(t,0),1)
    if 7<a<13 and 116.5<u<130.5: return 41.7+(u-116.5)*.35
    if u>121: t=46.6+(lu(MA_E,(v+40)/10)-46.6)*bo((u-130.5)/10.5); return t+(S-t)*bo((v-40)/11.5)
    if v>51.5: return S
    if v<-31.2 and 22<u<44: return 41.7+(u-22)*.264
    g=41.7
    if u<14: w=lu(MA_W,(v+40)/10); g=w+(g-w)*(u+1)/15
    if u<=48 and v>42: g+=(S-g)*(v-42)/9.5
    return g
for j in range(290//PAS,500//PAS+1):
    for i in range(1060//PAS,1270//PAS+1):
        h=montarts(*ma_uv(i*PAS,j*PAS))
        if h is not None: T[j,i]=h
sol0=sol
def sol(x,y):
    if 1060<x<1270 and 290<y<500:
        h=montarts(*ma_uv(x,y))
        if h is not None: return h
    return sol0(x,y)
# façades refaites à la main : galerie à arcades de la rue Mont des Arts
def refaite(m): u,v=ma_uv(m[0],m[1]); return -3.4<u<134.3 and 72.2<v<75.4
print('relief',T.min(),T.max(),len(P))
# ---------- outils ----------
def aire(r): x,y=r[:,0],r[:,1]; return .5*float(np.dot(x,np.roll(y,-1))-np.dot(y,np.roll(x,-1)))
def net(r):
    if len(r)>1 and np.allclose(r[0],r[-1]): r=r[:-1]
    k=[i for i in range(len(r)) if np.abs(r[i]-r[i-1]).max()>1e-3]; return r[k] if k else r[:1]
def fusion(rings):
    """un seul contour : les trous sont reliés au bord"""
    ext=rings[0] if aire(rings[0])>0 else rings[0][::-1]; pts=[tuple(p) for p in ext]
    for h in sorted([h if aire(h)<0 else h[::-1] for h in rings[1:] if len(h)>2],key=lambda h:-h[:,0].max()):
        h=[tuple(p) for p in h]; k=max(range(len(h)),key=lambda i:h[i][0]); mx,my=h[k]; best=None
        for i in range(len(pts)):
            (ax,ay),(bx,by)=pts[i],pts[(i+1)%len(pts)]
            if (ay>my)!=(by>my):
                x=ax+(my-ay)/(by-ay)*(bx-ax)
                if x>=mx-1e-9 and (best is None or x<best[0]): best=(x,i if ax>bx else (i+1)%len(pts))
        if best is None: continue
        X,j=best; q=pts[j]
        def dans(p,a,b,c): s=lambda u,v,w:(v[0]-u[0])*(w[1]-u[1])-(v[1]-u[1])*(w[0]-u[0]); d1,d2,d3=s(a,b,p),s(b,c,p),s(c,a,p); return not((d1<0 or d2<0 or d3<0) and (d1>0 or d2>0 or d3>0))
        c=[i for i in range(len(pts)) if pts[i][0]>mx and pts[i]!=q and dans(pts[i],(mx,my),(X,my),q)]
        if c: j=min(c,key=lambda i:(abs(math.atan2(pts[i][1]-my,pts[i][0]-mx)),pts[i][0]))
        pts=pts[:j+1]+h[k:]+h[:k+1]+pts[j:]
    return pts
def oreilles(rings): return tailler(fusion(rings))
def tailler(pts):
    """triangule un contour en 2D ; rend points, triangles"""
    V=list(range(len(pts))); tri=[]; g=0
    cr=lambda a,b,c:(pts[b][0]-pts[a][0])*(pts[c][1]-pts[a][1])-(pts[b][1]-pts[a][1])*(pts[c][0]-pts[a][0])
    while len(V)>3:
        ok=False; L=len(V)
        for i in range(L):
            a,b,c=V[i-1],V[i],V[(i+1)%L]; k=cr(a,b,c)
            if k<=1e-9:
                if abs(k)<=1e-9 and g: V.pop(i); ok=True; break
                continue
            pa,pb,pc=pts[a],pts[b],pts[c]; x0,x1=min(pa[0],pb[0],pc[0]),max(pa[0],pb[0],pc[0]); y0,y1=min(pa[1],pb[1],pc[1]),max(pa[1],pb[1],pc[1]); bad=False
            for q in V:
                p=pts[q]
                if p[0]<x0 or p[0]>x1 or p[1]<y0 or p[1]>y1 or p==pa or p==pb or p==pc: continue
                if cr2(pa,pb,p)>=0 and cr2(pb,pc,p)>=0 and cr2(pc,pa,p)>=0: bad=True; break
            if not bad: tri.append((a,b,c)); V.pop(i); ok=True; break
        if not ok:
            if g: break
            g=1
        elif g: g=0
    if len(V)==3: tri.append(tuple(V))
    return np.array(pts),tri
def cr2(a,b,p): return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])
def coupe(p,f,g):
    """garde la partie du polygone convexe où f>=0"""
    o=[]
    for i in range(len(p)):
        a,b=p[i-1],p[i]; fa,fb=f(a),f(b)
        if fa>=0:
            if fb>=0: o.append(b)
            else: t=fa/(fa-fb); o.append(a+(b-a)*t)
        elif fb>=0: t=fa/(fa-fb); o.append(a+(b-a)*t); o.append(b)
    return o
class Bout:
    def __init__(s): s.v=[];s.i=[];s.k={}
    def pt(s,*c):
        q=s.k.get(c)
        if q is None: q=s.k[c]=len(s.v); s.v.append(c)
        return q
B=defaultdict(Bout)
def marque(t):
    """note jusqu'où descend le mur posé, tous les 25 cm"""
    a=min(t,key=lambda p:(p[0],p[1])); b=max(t,key=lambda p:(p[0],p[1])); c=min(t,key=lambda p:p[1]); d=max(t,key=lambda p:p[1])
    if abs(d[1]-c[1])>abs(b[0]-a[0]): a,b=c,d
    L=math.hypot(b[0]-a[0],b[1]-a[1]); z=min(p[2] for p in t); k=max(1,int(L*3))
    if L>1e-6: ux,uy=(b[0]-a[0])/L,(b[1]-a[1])/L
    else: ux,uy=1,0
    S=[((p[0]-a[0])*ux+(p[1]-a[1])*uy,p[2]) for p in t]
    for i in range(k+1):
        h=min(max(L*i/k,1e-4),max(L-1e-4,0)); X,Y=a[0]+ux*h,a[1]+uy*h; x,y=int(X*2),int(Y*2)
        if not(1<=x<RX-1 and 1<=y<RY-1): continue
        zz=[]
        for q in range(3):
            (h0,z0),(h1,z1)=S[q-1],S[q]
            if abs(h1-h0)<1e-6:
                if abs(h-h0)<2e-3: zz+=[z0,z1]
            elif min(h0,h1)-1e-6<=h<=max(h0,h1)+1e-6: zz.append(z0+(z1-z0)*(h-h0)/(h1-h0))
        w=PB[y-1:y+2,x-1:x+2]; np.minimum(w,z,out=w)
        if zz:
            g=sol(X,Y); lo,hi=max(0,math.ceil(min(zz)-g-.35)),min(62,math.floor(max(zz)-g+.35))
            if hi>lo: COUV[y,x]|=np.uint64(((1<<hi)-1)^((1<<lo)-1))
def poser(tris,nor,uv,couche,teinte,drap=0):
    """tris : liste de triangles de points (x est, y nord, z haut)"""
    for t in tris:
        cx=sum(p[0] for p in t)/3; cy=sum(p[1] for p in t)/3; cl=(min(max(int(cx//CH),0),15),min(max(int(cy//CH),0),7)); ox,oy=cl[0]*CH,cl[1]*CH; b=B[cl]
        ids=[]
        for p in t:
            u,v=uv(p); N=nor(p) if callable(nor) else nor
            ids.append(b.pt(round((p[0]-ox)*50),round(p[2]*50)*1,round(-(p[1]-oy)*50),couche|(drap<<8),round(N[0]*127),round(N[2]*127),round(-N[1]*127),0,max(-32000,min(32000,round(u*256))),max(-32000,min(32000,round(v*256))),*teinte))
        if len(set(ids))==3: b.i+=ids
# ---------- carte des matières (0,5 m) ----------
RX,RY=LX*2,LY*2; ras=Image.new('L',(RX,RY),0); dr=ImageDraw.Draw(ras); px=lambda r:[(float(p[0])*2,float(p[1])*2) for p in r]
nB,_,oB=dbf(R+'/Blocks.dbf'); blocs=[(a,[net(r-O) for r in poly(b)]) for a,(i,t,b) in zip(oB,shp(R+'/Blocks.shp'))]
nS,_,oS=dbf(R+'/StreetSurfaces.dbf'); surf=[(a,[net(r-O) for r in poly(b)]) for a,(i,t,b) in zip(oS,shp(R+'/StreetSurfaces.shp')) if a['LVL']=='0' and a['TYPE'] not in('MT','MS','RT','RS','A','AC','G')]
CL={'SW':3,'S':2,'I':2,'C':2,'IC':2,'P':4,'M':8,'K':2}
ABRICOT=lambda a:a['TYPE']=='M' and a['STRNAMEFRE']=="Boulevard de l'Impératrice"
VERT=lambda a,r:200<sum(abs(aire(q)) for q in r[:1]) and not any(k in a['STRNAMEFRE'] for k in('Anspach','Lemonnier','Fontainas',"Boulevard de l'Impératrice"))
for a,r in blocs: dr.polygon(px(r[0]),{'CB':1,'GB':5,'RB':9}[a['TYPE']]); [dr.polygon(px(h),0) for h in r[1:]]
parc=np.array(ras)==5
for a,r in surf:
    c=np.mean(r[0],0); q=parc[min(max(int(c[1]*2),0),RY-1),min(max(int(c[0]*2),0),RX-1)]; a['parc']=bool(q)
    ordre=CL[a['TYPE']]
    if a['TYPE']=='M' and not VERT(a,r): ordre=4
    dr.polygon(px(r[0]),6 if q and ordre in(2,3) else ordre); [dr.polygon(px(h),1 if not q else 5) for h in r[1:] if len(h)>2]
bat=Image.new('L',(RX,RY),0); db=ImageDraw.Draw(bat); H=np.full((RY,RX),-1e3,np.float32)
sols={}
def charge(d):
    f=glob.glob(d+'/**/*BuildingFaces.dbf',recursive=True)[0]; n,_,o=dbf(f)
    for a,(i,t,b) in zip(o,shp(f[:-3]+'shp')): yield a['BUSOLID_ID'],a['TYPE'],[p-np.array([X0,Y0,0]) for y,p in patch(b)]
faces=defaultdict(list)
for d in (A,Bd):
    for s,t,p in charge(d): faces[s].append((t,p))
print('constructions',len(faces))
def plan(p):
    p=net(p); q=np.roll(p,-1,0); N=np.cross(p,q).sum(0); l=np.linalg.norm(N); return N/l if l>1e-6 else None
for s,L in faces.items():
    for t,p in L:
        if t=='GROUNDSURFACE': db.polygon(px(p[0]),1); [db.polygon(px(h),0) for h in p[1:] if len(h)>2]
        if t=='ROOFSURFACE':
            r=p[0]; N=plan(r)
            if N is None or abs(N[2])<.05: continue
            x0,y0=np.floor(r[:,:2].min(0)*2).astype(int)-1; x1,y1=np.ceil(r[:,:2].max(0)*2).astype(int)+2; x0,y0=max(x0,0),max(y0,0); x1,y1=min(x1,RX),min(y1,RY)
            if x1<=x0 or y1<=y0: continue
            mk=Image.new('1',(x1-x0,y1-y0)); ImageDraw.Draw(mk).polygon([(float(q[0])*2-x0,float(q[1])*2-y0) for q in r],1); mk=np.array(mk); yy,xx=np.mgrid[y0:y1,x0:x1]
            z=r[0][2]-(N[0]*((xx+.5)/2-r[0][0])+N[1]*((yy+.5)/2-r[0][1]))/N[2]; z=np.clip(z,r[:,2].min(),r[:,2].max()); w=H[y0:y1,x0:x1]; w[mk]=np.maximum(w[mk],z[mk])
bat=np.array(bat)>0; ras=np.array(ras)
yy_,xx_=np.mgrid[580:1000,2120:2540]; JU,JV=ma_uv(xx_/2+.25,yy_/2+.25); JAR=(JU>-1)&(JU<141)&(JV>-38.5)&(JV<62); ras[580:1000,2120:2540][JAR]=6
cls=ras.copy(); cls[bat]=7
def classe(x,y):
    i,j=int(x*2),int(y*2); return int(cls[j,i]) if 0<=i<RX and 0<=j<RY else 0
def haut(x,y):
    i,j=int(x*2),int(y*2); return float(H[j,i]) if 0<=i<RX and 0<=j<RY else -1e3
# ---------- le sol ----------
GP=np.array([860.,697.]); M=8
HALL=(np.array([1158.5,581.4]),np.array([-.638,-.770]),np.array([-.770,.638]),11.2,-26.,-.9) # milieu, axe u, axe z vers la place, demi-largeur, fond, seuil
def seuil(m): return abs((np.array(m[:2])-HALL[0])@HALL[1])<10.5 and -4<(np.array(m[:2])-HALL[0])@HALL[2]<2.5
def hors_hall(e):
    o,u,z,w,z0,z1=HALL; e=[np.array(q,float) for q in e]
    if np.hypot(*(np.mean(e,0)[:2]-o))>45: return [e]
    f=[lambda q:w-(q[:2]-o)@u,lambda q:w+(q[:2]-o)@u,lambda q:(q[:2]-o)@z-z0,lambda q:z1-(q[:2]-o)@z]; R=[]
    for g in f:
        if len(e)<3: break
        R.append(coupe(e,lambda q:-g(q),0)); e=coupe(e,g,0)
    return [k for k in R if len(k)>2]
def hors_jardin(e):
    c=ma_uv(*np.mean(np.array([q[:2] for q in e],float),0)); e=[np.array(q,float) for q in e]
    if not(-30<c[0]<170 and -70<c[1]<95): return [e]
    w=lambda q:ma_uv(q[0],q[1]); f=[lambda q:141-w(q)[0],lambda q:w(q)[0]+1,lambda q:w(q)[1]+38.5,lambda q:62-w(q)[1]]; R=[]
    for g in f:
        if len(e)<3: break
        R.append(coupe(e,lambda q:-g(q),0)); e=coupe(e,g,0)
    return [k for k in R if len(k)>2]
def hors(e): return [k for q in hors_hall(e) for k in hors_jardin(q)]
def drape(rings,couche,dz,teinte,ech=4):
    if len(rings[0])<3: return
    p=[np.array(q) for q in fusion(rings)]
    for f_ in(lambda w:w[0],lambda w:LX-w[0],lambda w:w[1],lambda w:LY-w[1]):
        if len(p)>2: p=coupe(p,f_,0)
    if len(p)<3: return
    q=np.array(p); a,b=np.floor(q.min(0)/M).astype(int),np.floor(q.max(0)/M).astype(int)
    for i in range(a[0],b[0]+1):
        c=coupe(coupe(p,lambda w:w[0]-i*M,0),lambda w:(i+1)*M-w[0],0)
        if len(c)<3: continue
        for j in range(a[1],b[1]+1):
            e=coupe(coupe(c,lambda w:w[1]-j*M,0),lambda w:(j+1)*M-w[1],0)
            if len(e)<3: continue
            for e in hors(e):
                e=net(np.array(e))
                if len(e)<3 or abs(aire(e))<.01: continue
                pt,tri=tailler([tuple(w) for w in (e if aire(e)>0 else e[::-1])]); v=[(w[0],w[1],sol(*w)+dz) for w in pt]; ox,oy=CH*min(max(i*M//CH,0),15),CH*min(max(j*M//CH,0),7)
                poser([tuple(v[k] for k in t) for t in tri],(0,0,1),lambda w:((w[0]-ox)/ech,(w[1]-oy)/ech),couche,teinte)
G=(255,255,255,255)
for i in range(0,LX//16):
    for j in range(0,LY//16+1):
        jh=min(j*16+16,LY); q=[(i*16,j*16),(i*16+16,j*16),(i*16+16,jh),(i*16,jh)]; G0=lambda w:(w[0]%CH/4,w[1]%CH/4)
        for e in hors(q):
            v=[(x,y,sol(x,y)-.35) for x,y in e]; poser([(v[0],v[k],v[k+1]) for k in range(1,len(v)-1)],(0,0,1),G0,ASPH,G)
for a,r in blocs: drape(r,{'CB':COUR,'GB':HERBE,'RB':GRAVIER}[a['TYPE']],0,G)
for a,r in surf:
    t=a['TYPE']; c=np.mean(r[0],0); dgp=np.hypot(*(c-GP)); nom=a['STRNAMEFRE']; v=random.randint(-7,7); g=(248+v,)*3+(255,)
    if a['parc'] and t in('S','I','SW'): drape(r,GRAVIER,.09,g)
    elif t=='SW': drape(r,DALLE,.13,g)
    elif t=='P': drape(r,PLACE if 'Grand-Place' in nom or 'Grand' in nom else DALLE,.02,g)
    elif ABRICOT(a): drape(r,GRAVIER,.06,(255,226,178,255))
    elif t=='M': drape(r,HERBE if VERT(a,r) else DALLE,.06,g)
    elif t in('C','IC'): drape(r,COUR,0,(196,196,200,255))
    else: drape(r,PAVE if (dgp<330 and a['HIERARCHY'] in('DR','T')) or 'Royale' in nom and 'Place' in nom or 'Sablon' in nom or 'Palais' in nom else ASPH,0,g)
    if t=='SW' and not a['parc']: # bordures en pierre bleue
        for q in r:
            for k in range(len(q)):
                p0,p1=q[k-1],q[k]; d=p1-p0; l=np.hypot(*d)
                if l<.05: continue
                n=np.array([d[1],-d[0]])/l; mm=(p0+p1)/2
                for n in (n,-n):
                    if classe(*(mm+n*.7))==2 and classe(*(mm-n*.7)) in(3,7):
                        s=max(1,int(l//8)+1)
                        for h in range(s):
                            u,w=p0+d*h/s,p0+d*(h+1)/s; zu,zw=sol(*u),sol(*w); V=[(*u,zu-.05),(*w,zw-.05),(*w,zw+.13),(*u,zu+.13)]; N=(n[0],n[1],0)
                            tr=[(V[0],V[1],V[2]),(V[0],V[2],V[3])]
                            if (n[0]*d[1]-n[1]*d[0])<0: tr=[t[::-1] for t in tr]
                            poser(tr,N,lambda w_:((w_[0]+w_[1])%64,w_[2]),BORD,(150,156,164,255))
                            uvb=lambda w_:((w_[0]+w_[1])%64,(w_[0]-w_[1])%64); a_,b_=u-n*.30,w-n*.30; poser([((*u,zu+.137),(*w,zw+.137),(*b_,sol(*b_)+.137)),((*u,zu+.137),(*b_,sol(*b_)+.137),(*a_,sol(*a_)+.137))],(0,0,1),uvb,BORD,(188,194,202,255),1)
                            a_,b_=u+n*.32,w+n*.32
                            if classe(*(mm+n*.4))==2: poser([((*u,zu+.012),(*w,zw+.012),(*b_,sol(*b_)+.012)),((*u,zu+.012),(*b_,sol(*b_)+.012),(*a_,sol(*a_)+.012))],(0,0,1),uvb,BORD,(96,96,98,255),1)
                        break
# grilles du parc de Bruxelles : barreaudage sur muret de pierre, ouvert aux coins et au milieu des côtés
GRILLES=[]
for a_,r_ in blocs:
    if a_['TYPE']!='GB' or abs(aire(r_[0]))<60000: continue
    P=[p for k,p in enumerate(r_[0])]; n_=len(P); C_=[]
    for k in range(n_):
        u,v=P[k]-P[k-1],P[(k+1)%n_]-P[k]
        if abs(u[0]*v[1]-u[1]*v[0])/max(1e-6,np.hypot(*u)*np.hypot(*v))>.25: C_.append(P[k])
    s_=1 if aire(np.array(C_))>0 else -1; print('parc fermé',np.mean(r_[0],0).round(),len(C_),'angles')
    for k in range(len(C_)):
        a,b=C_[k-1],C_[k]; l=np.hypot(*(b-a))
        if l<14: continue
        d=(b-a)/l; n=np.array([-d[1],d[0]])*s_; por=[l/2] if l<260 else [l*.27,l*.73]
        K=max(1,round((l-12)/2.5))
        for i in range(K):
            s0,s1=6+(l-12)*i/K,6+(l-12)*(i+1)/K; m=(s0+s1)/2
            if any(abs(m-q)<5 for q in por): continue
            A_,B_=a+d*s0+n*.55,a+d*s1+n*.55; GRILLES.append((A_,B_))
            for w in(.16,-.16):
                N=(n[0]*np.sign(w),n[1]*np.sign(w),0); V=[(*(A_+n*w),sol(*A_)-.1),(*(B_+n*w),sol(*B_)-.1),(*(B_+n*w),sol(*B_)+.55),(*(A_+n*w),sol(*A_)+.55)]; t2=[(V[0],V[1],V[2]),(V[0],V[2],V[3])]; poser(t2,N,lambda q:((q[0]+q[1])%64/2,q[2]%8),BORD,(206,202,192,255)); poser([t_[::-1] for t_ in t2],N,lambda q:((q[0]+q[1])%64/2,q[2]%8),BORD,(206,202,192,255))
            V=[(*(A_-n*.2),sol(*A_)+.55),(*(B_-n*.2),sol(*B_)+.55),(*(B_+n*.2),sol(*B_)+.55),(*(A_+n*.2),sol(*A_)+.55)]; t2=[(V[0],V[1],V[2]),(V[0],V[2],V[3])]; poser(t2+[t_[::-1] for t_ in t2],(0,0,1),lambda q:(q[0]%64/2,q[1]%64/2),BORD,(216,212,202,255))
            L_=s1-s0; V=[(*A_,sol(*A_)+.55),(*B_,sol(*B_)+.55),(*B_,sol(*B_)+2.3),(*A_,sol(*A_)+2.3)]; uv_=lambda q,A_=A_,d=d:(float((q[0]-A_[0])*d[0]+(q[1]-A_[1])*d[1])*1.15,0. if q[2]<sol(q[0],q[1])+1.2 else 1.); t2=[(V[0],V[1],V[2]),(V[0],V[2],V[3])]
            poser(t2,(n[0],n[1],0),uv_,46,(44,58,50,255)); poser([t_[::-1] for t_ in t2],(-n[0],-n[1],0),uv_,46,(44,58,50,255))
print('sol ok',sum(len(b.i)//3 for b in B.values()))
# ---------- les bâtiments ----------
cx=lambda r:np.mean(r[:,:2],0)
rues=[ (a['STRNAMEFRE'],np.mean(r[0],0)) for a,r in surf if a['TYPE']=='S']
SPE=[((905,655),'guilde',22),((818,692),'gothique',40),((1385,830),'gothique',45),((707,838),'pierre',35),((1580,150),'pierre',90),((1700,770),'pierre',70),((840,97),'annees60',30),((1162,287),'pierre',6)]
ORI=[0,0,0]; st2=[0,0]; PB=np.full((RY,RX),1e3,np.float32); COUV=np.zeros((RY,RX),np.uint64); RUE=[]; TOITS=[]; FAC=[]; rng=random.Random(5)
st=[0,0,0]; nbs=0; BATI={}; TERR=[]; POTS=[]
for s,L in faces.items():
    gs=[p[0] for t,p in L if t=='GROUNDSURFACE'] or [L[0][1][0]]; fp=max(gs,key=lambda r:abs(aire(r[:,:2]))); c=cx(fp); ar=sum(abs(aire(g[:,:2])) for g in gs)
    if not(-20<c[0]<LX+20 and -20<c[1]<LY+20): continue
    if str(s)[-6:] in('573638','617669','661533','754133','735553','518798','586297','588438','738269','576122','623930','755731','581401','753785','542509','755834','755726','586925','753937'): print('laissé au modèle fait main',s,c); continue
    if ar>500 and np.hypot(c[0]-1387,c[1]-826)<45: print('cathédrale laissée au modèle fait main',c,ar); continue
    rnd=random.Random(int(abs(c[0]*31+c[1]*17)*10)); zg=sol(*c); z1=max(p[0][:,2].max() for t,p in L); zb=min(g[:,2].min() for g in gs); h=z1-zg; toits=[p[0] for t,p in L if t=='ROOFSURFACE']
    plat=sum(abs(aire(r[:,:2])) for r in toits if np.ptp(r[:,2])<.25)/max(1,sum(abs(aire(r[:,:2])) for r in toits)); dgp=np.hypot(*(c-GP)); style=None
    for (q,n_,ray) in SPE:
        if np.hypot(*(c-np.array(q)))<ray and (ar>500 or h>50): style=n_
    if style is None and (ar<14 or (ar<60 and all(classe(*(c+np.array(q)*11)) in(2,3,4,6,5) for q in((1,0),(-1,0),(0,1),(0,-1))))): style='pierre'; monu=True
    else: monu=False
    if style is None:
        if dgp<95 and ar<900: style='guilde'
        elif np.hypot(*(c-(1345,205)))<115 and h>10: style='blanc'
        elif h>42: style=rnd.choice(['verre','verre','moderne'])
        elif ar>1100 and h>15: style=rnd.choice(['pierre','moderne','annees60','verre'] if plat>.5 else ['pierre','pierre','creme'])
        elif plat>.75 and h>19: style=rnd.choice(['annees60','annees60','moderne'])
        else: style=rnd.choices(['brique','blanc','creme','briquejaune','annees60'],[34,26,18,14,3 if plat>.8 else 0])[0]
    nbs+=1; si=S_[style]; f=rnd.uniform(.86,1.04); w=[rnd.uniform(-.05,.05) for _ in'xyz']; te=tuple(int(max(0,min(255,255*min(1,f+k)))) for k in w)+(255,)
    if style in('guilde','gothique'): te=tuple(int(min(255,q*min(1,f)**.7)) for q in(255,250,240))+(255,)
    if style=='creme': te=tuple(int(q*k) for q,k in zip(te[:3],rnd.choice([(1,.96,.86),(1,.93,.82),(.96,.97,.93),(1,.91,.86),(.94,.96,.98),(1,.98,.93)])))+(255,)
    rdc=None; te=te[:3]+(rnd.randint(1,255),); BATI[s]=([net(g) for g in gs],si,te)
    toit=PLAT if style in('verre','moderne','annees60') else (ARDOISE if style in('gothique','pierre') or rnd.random()<.42 else TUILE)
    for t,p in L:
        if t=='GROUNDSURFACE' or t=='OUTERFLOOR': continue
        p=[net(r) for r in p]; r=p[0]
        if len(r)<3: continue
        N=plan(r)
        if N is None: continue
        ORI[0 if N[2]>.1 else 1 if N[2]<-.1 else 2]+=1 if t=="ROOFSURFACE" else 0
        if t=="WALLSURFACE": N=-N
        if t in('ROOFSURFACE','OUTERCEILING') and abs(N[2])>.05:
            if (N[2]<0)==(t=='ROOFSURFACE'): N=-N
            pts,tri=oreilles([q[:,:2] for q in p]); z=lambda q:r[0][2]-(N[0]*(q[0]-r[0][0])+N[1]*(q[1]-r[0][1]))/N[2]
            lk=r[:,2].min()-1,r[:,2].max()+1; v=[(q[0],q[1],min(max(z(q),lk[0]),lk[1])) for q in pts]; pl=abs(N[2])>.985
            if t=='ROOFSURFACE': TOITS.append((r,N,si,te,style,pl))
            e=np.array([-N[1],N[0]]); e=e/np.hypot(*e) if not pl else np.array([1.,0]); up=np.array([-N[0],-N[1]]); up=up/np.hypot(*up) if not pl else np.array([0,1.]); k=1/max(.2,abs(N[2])); o0=r[0][:2]
            tr=[tuple(v[i] for i in q) for q in tri]
            if N[2]<0: tr=[q[::-1] for q in tr]
            poser(tr,N,lambda q:(float(np.dot(np.array(q[:2])-o0,e))/4,float(np.dot(np.array(q[:2])-o0,up))*k/4),PLAT if pl else toit,(te[0]*3//4+60,)*3+(255,) if pl else (int(200+55*f/1.04),)*3+(255,)); continue
        # murs
        nh=np.hypot(N[0],N[1])
        if nh<.3: continue
        m_=r[:,:2].min(0)*.5+r[:,:2].max(0)*.5; e_=N[:2]/nh; zt_=r[:,2].max(); ha=max(haut(*(m_+e_*.5)),haut(*(m_+e_*.9))); hb=max(haut(*(m_-e_*.5)),haut(*(m_-e_*.9)))
        if ha>zt_-1 and hb<ha-1 and hb<zt_-.5: N=-N; st2[0]+=1 # face à l'envers dans la source
        d=np.array([-N[1],N[0]])/nh; o0=r[0][:2]; U=(r[:,:2]-o0)@d; u0,u1=U.min(),U.max(); lar=u1-u0
        if lar<.05: continue
        milieu=o0+d*(u0+u1)/2; n2=N[:2]/nh; ztop=r[:,2].max(); st[0]+=1
        if refaite(milieu): continue
        ech=[o0+d*(u0+lar*k) for k in((.5,) if lar<1.5 else (.12,.5,.88))]; hv=[max(haut(*(q+n2*.75)),haut(*(q+n2*1.1))) for q in ech]
        if min(hv)>ztop-.35: st[1]+=1; continue
        voisin=min(hv); base=sol(*milieu); rue=max(1 if classe(*(milieu+n2*k)) in(2,3,4,6) else 0 for k in(1.,2.2)) and voisin<-500
        # le pied du mur descend jusqu'au trottoir
        r=r.copy()
        for q in r:
            if q[2]<zb+1.2: q[2]=min(q[2],sol(q[0],q[1])-.3)
        if voisin>-500 and voisin<ztop:
            cc=coupe([q for q in r],lambda q:q[2]-(voisin-.3),0) if len(p)==1 and len(r)<=6 else [q for q in r]
            if len(cc)>=3: r=np.array(cc)
        loc=lambda q:np.array([(q[0]-o0[0])*d[0]+(q[1]-o0[1])*d[1]-u0,q[2]]); mon=lambda q:(o0[0]+d[0]*(q[0]+u0),o0[1]+d[1]*(q[0]+u0),q[1])
        hauts=[q[2] for q in r if q[2]>r[:,2].min()+1]; ega=min(hauts) if hauts else ztop
        if ega<base+2: ega=ztop
        nor=(n2[0],n2[1],0); q2=[np.array([loc(w) for w in q]) for q in [r]+p[1:]]
        try: pts,tri=oreilles(q2)
        except Exception: continue
        tris=[[np.array(pts[i]) for i in t_] for t_ in tri]
        # sens : u croît vers la droite vu de dehors si d x n pointe... d=(-Ny,Nx) est à gauche de N : on regarde de dehors, donc u croît vers la droite
        def bande(z0,z1_,fuv,couche,teinte):
            o_=[]
            for tt in tris:
                e=tt
                if z0 is not None: e=coupe(e,lambda q:q[1]-z0,0)
                if z1_ is not None and len(e)>2: e=coupe(e,lambda q:z1_-q[1],0)
                if len(e)>2:
                    for k in range(1,len(e)-1): o_.append((e[0],e[k],e[k+1]))
            for tt in o_:
                b3=[mon(q) for q in tt]; marque(b3); poser([b3],nor,lambda w:fuv(loc(w)),couche,teinte)
        plain=si*2+1; mat=lambda q:(q[0]/4,(q[1]-base)/4)
        if monu or lar<1.3 or ega-base<2.4: bande(None,None,mat,plain,te); continue
        nb=max(1,round(lar/(2.6 if style in('brique','blanc','creme','briquejaune','guilde') else 3.2)))
        if not rue:
            et=max(1,round((ega-max(base,voisin if voisin>-500 else base))/(7 if style=='gothique' else 3.4))); z0=max(base,voisin if voisin>-500 else base); hh=(ega-z0)/et
            cache=style not in('gothique','pierre') and (voisin>-500 or rnd.random()<.25); L_=plain if cache or hh<2 else si*2; te2=tuple(int(k*.93) for k in te[:3])+(255,)
            if L_==plain: bande(None,None,mat,plain,te2)
            else: bande(None,z0,mat,plain,te2); bande(z0,ega,lambda q:(q[0]/lar*nb/2,(q[1]-z0)/hh/2),si*2,te2); bande(ega,None,mat,plain,te2)
            continue
        st[2]+=1; hg=min(4.3 if style not in('gothique',) else 6,(ega-base)); grand=ar>900 or h>30
        if rdc is None:
            if style=='gothique': rdc=GF['arcade']
            elif style=='guilde': rdc=rnd.choice([GF['cafe'],GF['cafe'],GF['bois'],GF['arcade']])
            elif style in('verre','moderne'): rdc=GF['bureau']
            elif style=='pierre': rdc=GF['arcade']
            elif dgp<330: rdc=rnd.choice([20,20,21,21,22,22,47,48,48,49,49,49,27,23])
            elif style=='annees60': rdc=rnd.choice([GF['vitrine'],GF['garage'],GF['bureau']])
            else: rdc=rnd.choice([GF['maison']]*5+[20,21,22,47,48,49,26])
        zr=base+hg; gb=max(1,round(lar/5.2)); lt=(rnd.randint(120,255),rnd.randint(110,235),rnd.randint(110,235),255) if rdc in(20,21,22,27,47,48,49) else te
        porte=str(s).endswith('755792') and abs((milieu-HALL[0])@HALL[1])<10.4 and abs((milieu-HALL[0])@HALL[2])<2.5
        if not porte: bande(None,base-.0,lambda q:(q[0]/lar*gb,.01),rdc,lt); bande(base,zr,lambda q:(q[0]/lar*gb,(q[1]-base)/hg*.985+.008),rdc,lt)
        if ega>zr+1:
            et=max(1,round((ega-zr)/3.45)) if style!='gothique' else max(1,round((ega-zr)/7)); hh=(ega-zr)/et; bande(zr,ega,lambda q:(q[0]/lar*nb/2,(q[1]-zr)/hh/2),si*2,te)
            if style in('brique','blanc','creme','briquejaune','pierre','guilde','annees60'): FAC.append([*[round(float(v),2) for v in(*(o0+d*u0),zr,math.atan2(n2[1],n2[0]),lar,hh)],nb,et,si,te[3],*te[:3],rdc,gb,round(hg,2)])
        else: bande(zr,ega,mat,plain,te)
        if ztop>ega+.05: bande(ega,None,mat,plain,te)
        # stores, balcons
        w=lambda u,z,e:(o0[0]+d[0]*(u+u0)+n2[0]*e,o0[1]+d[1]*(u+u0)+n2[1]*e,z)
        def dalle(u0_,u1_,z0_,z1_,e_,c_,t_):
            q=lambda u,z,e:w(u,z,e); nl,nr=(-d[0],-d[1],0),(d[0],d[1],0)
            for V,N_ in (([q(u0_,z0_,e_),q(u1_,z0_,e_),q(u1_,z1_,e_),q(u0_,z1_,e_)],nor),([q(u0_,z1_,e_),q(u1_,z1_,e_),q(u1_,z1_,0),q(u0_,z1_,0)],(0,0,1)),([q(u0_,z0_,0),q(u1_,z0_,0),q(u1_,z0_,e_),q(u0_,z0_,e_)],(0,0,-1)),([q(u0_,z0_,0),q(u0_,z0_,e_),q(u0_,z1_,e_),q(u0_,z1_,0)],nl),([q(u1_,z0_,e_),q(u1_,z0_,0),q(u1_,z1_,0),q(u1_,z1_,e_)],nr)): poser([(V[0],V[1],V[2]),(V[0],V[2],V[3])],N_,lambda p:((p[0]*d[0]+p[1]*d[1])%64/4,p[2]%16/4),c_,t_)
        if rdc in(20,22,49) and lar>3.2: # terrasse si le trottoir est assez large
            for k_ in range(int(min(lar,16)//2.3)):
                q=milieu+d*((k_+.5)*2.3-min(lar,16)//2.3*2.3/2)+n2*1.55
                if all(classe(*(q+n2*v))in(3,4) for v in(-.4,.8,1.9)) and all(classe(*(q+d*v))in(3,4) for v in(-1,1)): TERR.append([round(float(q[0]),1),round(float(q[1]),1),round(math.atan2(n2[1],n2[0]),2),rng.randrange(6),int(rng.random()<.45)])
        elif lar>3 and rng.random()<.30:
            q=o0+d*(u0+.5)+n2*.45
            if classe(*q)in(3,4): POTS.append([round(float(q[0]),1),round(float(q[1]),1)])
        if rdc in(20,22,49) and 3<lar<24 and hg>3.9 and rng.random()<.72:
            zc=zr-.75; tt=rng.choice([(170,40,44,255),(36,74,58,255),(38,58,96,255),(214,200,170,255),(60,60,64,255)]); a_=.25; b_=lar-.25; V=[w(a_,zc-.62,1.25),w(b_,zc-.62,1.25),w(b_,zc,.05),w(a_,zc,.05)]; uu=lambda p:(((p[0]-o0[0])*d[0]+(p[1]-o0[1])*d[1]-u0)/1.6,(p[2]-zc)/1.2)
            poser([(V[0],V[1],V[2]),(V[0],V[2],V[3])],(n2[0]*.45,n2[1]*.45,.89),uu,50,tt); V=[w(a_,zc-.86,1.25),w(b_,zc-.86,1.25),w(b_,zc-.6,1.25),w(a_,zc-.6,1.25)]; poser([(V[0],V[1],V[2]),(V[0],V[2],V[3])],nor,uu,50,tt)
        if style in('blanc','creme','brique') and ega>zr+3 and lar>4 and rng.random()<(.5 if style!='brique' else .22):
            hh_=(ega-zr)/max(1,round((ega-zr)/3.45)); bw=lar/nb; k_=nb//2; u_a,u_b=max(.2,bw*k_-.1),min(lar-.2,bw*(k_+1)+.1)
            for et_ in range(1 if rng.random()<.6 else 2):
                z_=zr+hh_*et_+.12; dalle(u_a,u_b,z_-.16,z_,.72,BORD,(214,210,202,255)); fr=lambda p:((p[0]*d[0]+p[1]*d[1]+(p[0]*n2[0]+p[1]*n2[1]))%64/1.,(p[2]-z_)/.95)
                for A_,B_,N_ in (((u_a,.7),(u_b,.7),nor),((u_a,0),(u_a,.7),(-d[0],-d[1],0)),((u_b,.7),(u_b,0),(d[0],d[1],0))): V=[w(A_[0],z_,A_[1]),w(B_[0],z_,B_[1]),w(B_[0],z_+.95,B_[1]),w(A_[0],z_+.95,A_[1])]; poser([(V[0],V[1],V[2]),(V[0],V[2],V[3])],N_,fr,46,(255,255,255,255))
        RUE.append((o0+d*u0,d,lar,n2,base,ega,rdc))
        def relief_(ua,ub,za,zb,e,te_,cotes=True):
            q=[(w(ua,za,e),w(ub,za,e),w(ub,zb,e),w(ua,zb,e),nor),(w(ua,zb,e),w(ub,zb,e),w(ub,zb,0),w(ua,zb,0),(0,0,1))]
            if cotes: q+=[(w(ua,za,0),w(ua,za,e),w(ua,zb,e),w(ua,zb,0),(-d[0],-d[1],0)),(w(ub,za,e),w(ub,za,0),w(ub,zb,0),w(ub,zb,e),(d[0],d[1],0))]
            for A_,B_,C_,D_,N_ in q: poser([(A_,B_,C_),(A_,C_,D_)],N_,lambda p:((p[0]*d[0]+p[1]*d[1])%64,p[2]%64),BORD,te_)
        if rdc in(23,24,26) and lar>2 and not porte: relief_(0,lar,base-.2,base+.62,.055,(112,118,127,255),False)
        if dgp<95 and style=='guilde': continue # Grand-Place : la photo de la façade est posée devant
        if lar>3.4 and ega-base>6 and style not in('verre','moderne') and rng.random()<.62: relief_(lar-.19,lar-.09,base,ega-.15,.115,(132,136,140,255))
        # corniche
        if lar>2.6 and ega-base>5 and style not in('verre','moderne','gothique') and ztop-ega<1.2:
            z1_,av=ega+.12,.42 if style in('blanc','creme','pierre') else .3; ct=(236,230,218,255) if style!='annees60' else (190,188,184,255); a_,b_=(0,z1_-.5),(lar,z1_-.5); w=lambda u,z,e:(o0[0]+d[0]*(u+u0)+n2[0]*e,o0[1]+d[1]*(u+u0)+n2[1]*e,z); uv=lambda q:(.1,.1)
            for (z_a,z_b,e1,e2) in((z1_-.55,z1_-.28,0,av*.55),(z1_-.28,z1_,av*.55,av)):
                poser([(w(0,z_a,e2),w(lar,z_a,e2),w(lar,z_b,e2)),(w(0,z_a,e2),w(lar,z_b,e2),w(0,z_b,e2))],nor,uv,BORD,ct); poser([(w(0,z_a,e1),w(lar,z_a,e1),w(lar,z_a,e2)),(w(0,z_a,e1),w(lar,z_a,e2),w(0,z_a,e2))],(0,0,-1),uv,BORD,ct)
            poser([(w(0,z1_,av),w(lar,z1_,av),w(lar,z1_,-.1)),(w(0,z1_,av),w(lar,z1_,-.1),w(0,z1_,-.1))],(0,0,1),uv,BORD,ct)
print("orientation toits",ORI,'murs retournés',st2[0])
# ---------- contrôle : tout bord de bâtiment à l'air libre doit avoir son mur ----------
trous=0; met=0
for s,(rings,si,te) in BATI.items():
    for r in rings:
        for k in range(len(r)):
            p0,p1=r[k-1][:2],r[k][:2]; d=p1-p0; l=np.hypot(*d)
            if l<.3: continue
            d=d/l; n_=np.array([d[1],-d[0]]); K=max(1,round(l/1.5))
            for i in range(K):
                a,b=p0+d*l*i/K,p0+d*l*(i+1)/K; m=(a+b)/2
                for n in (n_,-n_):
                    if haut(*(m+n*.8))>-500 or haut(*(m+n*1.3))>-500 or haut(*(m-n*.7))<-500: continue
                    x,y=int(m[0]*2),int(m[1]*2)
                    if not(1<x<RX-2 and 1<y<RY-2): continue
                    bas=float(PB[y,x]); g=sol(*m); top=min(bas+.05,haut(*(m-n*.7))); met+=1
                    if bas<g+.35 or top<g+.4 or seuil(m) or refaite(m): continue
                    trous+=1; V=[(*a,sol(*a)-.3),(*b,sol(*b)-.3),(*b,top),(*a,top)]; t2=[(V[0],V[1],V[2]),(V[0],V[2],V[3])]
                    o1=lambda w,a=a,d=d,g=g:(float(np.dot(np.array(w[:2])-a,d))/4,(w[2]-g)/4); poser(t2,(n[0],n[1],0),o1,si*2+1,te)
print('bords contrôlés',met,'trous bouchés',trous);print('batiments',nbs,'murs',st[0],'mitoyens retirés',st[1],'sur rue',st[2])
# ---------- contrôle sur toute la hauteur : sous chaque arête de toit, le mur doit descendre jusqu'au voisin ----------
def couvert(x,y): return int(np.bitwise_or.reduce(COUV[y-2:y+3,x-2:x+3],axis=None))
ctl=0;man=0;pan=0;reste=[]
for r,N,si,te,style,pl in TOITS:
    for k in range(len(r)):
        P0,P1=r[k-1],r[k]; D3=P1-P0; l=math.hypot(D3[0],D3[1])
        if l<.4: continue
        d=D3[:2]/l; n_=np.array([d[1],-d[0]]); K=max(1,round(l/1.2))
        for i in range(K):
            a,b=P0+D3*i/K,P0+D3*(i+1)/K; m=(a+b)/2; x,y=int(m[0]*2),int(m[1]*2)
            if not(3<x<RX-4 and 3<y<RY-4): continue
            for n in (n_,-n_):
                ho=max(haut(*(m[:2]+n*.55)),haut(*(m[:2]+n*1.0))); hi=max(haut(*(m[:2]-n*.55)),haut(*(m[:2]-n*1.0)))
                if hi<-500: continue
                g=sol(m[0],m[1]); ba=g if ho<-500 else ho
                if m[2]-ba<1.6 or refaite(m): continue
                lo,h2=max(0,math.ceil(ba-g+.55)),min(62,math.floor(min(m[2],hi+.6)-g-.55)); ctl+=1
                if seuil(m): lo=max(lo,6)
                if h2<=lo: continue
                c=couvert(x,y); q=lo
                while q<h2:
                    if c>>q&1: q+=1; continue
                    f=q
                    while f<h2 and not c>>f&1: f+=1
                    man+=f-q; za=ba-.35 if q==lo else g+q-.4; haut_=f==h2; e=-n*.02
                    V=[(a[0]+e[0],a[1]+e[1],za),(b[0]+e[0],b[1]+e[1],za),(b[0]+e[0],b[1]+e[1],b[2] if haut_ else g+f+.4),(a[0]+e[0],a[1]+e[1],a[2] if haut_ else g+f+.4)]
                    t2=[(V[0],V[1],V[2]),(V[0],V[2],V[3])]; [marque(t_) for t_ in t2]; poser(t2,(n[0],n[1],0),lambda w,a=a,d=d,g=g:(float((w[0]-a[0])*d[0]+(w[1]-a[1])*d[1])/4,(w[2]-g)/4),si*2+1,te); pan+=1; q=f
print('arêtes contrôlées',ctl,'mètres de mur manquants',man,'panneaux ajoutés',pan)
# ---------- lucarnes ----------
nl=0
for r,N,si,te,style,pl in TOITS:
    if pl or style not in('brique','blanc','creme','briquejaune','guilde','pierre'): continue
    pe=math.hypot(N[0],N[1])/max(abs(N[2]),1e-6); ar_=abs(aire(r[:,:2]))
    if not .65<pe<2.6 or ar_<18: continue
    zb_=r[:,2].min(); up=-np.array([N[0],N[1]]); up/=np.hypot(*up); best=None
    for k in range(len(r)):
        a,b=r[k-1],r[k]; l=math.hypot(*(b-a)[:2])
        if abs(a[2]-b[2])<.15 and a[2]<zb_+.4 and l>3.4 and (best is None or l>best[2]): best=(a,b,l)
    if best is None or r[:,2].max()-zb_<3.2 or rng.random()<.35: continue
    a,b,l=best; d=(b-a)[:2]/l; nb_=max(1,int(l//3.6)); cw=(236,232,224,255)
    for k in range(nb_):
        c=a[:2]+d*l*(k+.5)/nb_; s0=.9; fr=c+up*s0; zf=a[2]+s0*pe-.1; H_=1.55; lg=.62; pr=min(H_/pe,2.2); ok=all(abs(haut(*(fr+up*pr*q))-(zf+.1+pr*q*pe))<.5 for q in(0,.6))
        if not ok or haut(*(fr+up*(pr+.3)))<zf+H_-.6: continue
        A_,B_=fr-d*lg,fr+d*lg; C_,D_=A_+up*pr,B_+up*pr; zt_=zf+H_; NF=(-up[0],-up[1],0); u=lambda p:(.115+.275*(((p[0]-A_[0])*d[0]+(p[1]-A_[1])*d[1])/(2*lg)),.51+.43*(p[2]-zf)/H_)
        poser([((*A_,zf),(*B_,zf),(*B_,zt_)),((*A_,zf),(*B_,zt_),(*A_,zt_))],NF,u,2,(255,255,255,te[3]))
        for q0,q1,sg in((A_,C_,-1),(B_,D_,1)): poser([((*q0,zf),(*q0,zt_),(*q1,zt_))],(d[0]*sg,d[1]*sg,0),lambda p:((p[0]+p[1])%16/4,p[2]%16/4),ARDOISE,(190,190,195,255))
        o=.14; T_=[A_-d*o-up*o,B_+d*o-up*o,D_+d*o,C_-d*o]; poser([((*T_[0],zt_+.02),(*T_[1],zt_+.02),(*T_[2],zt_+.10)),((*T_[0],zt_+.02),(*T_[2],zt_+.10),(*T_[3],zt_+.10))],(0,0,1),lambda p:((p[0]*d[0]+p[1]*d[1])%16/4,(p[0]*up[0]+p[1]*up[1])%16/4),ARDOISE,(150,150,156,255)); poser([((*T_[0],zt_-.12),(*T_[1],zt_-.12),(*T_[1],zt_+.02)),((*T_[0],zt_-.12),(*T_[1],zt_+.02),(*T_[0],zt_+.02))],NF,lambda p:(.1,.1),BORD,cw); nl+=1
print('lucarnes',nl)
# ---------- cheminées ----------
nch=0
for s,(rings,si,te) in BATI.items():
    if si not in(0,1,2,8,6) : continue
    R0=max(rings,key=lambda r:abs(aire(r[:,:2]))); a=abs(aire(R0[:,:2]))
    if not 35<a<600: continue
    for k in range(rng.randint(1,3)):
        i=rng.randrange(len(R0)); p=R0[i-1][:2]*.5+R0[i][:2]*.5+(np.mean(R0[:,:2],0)-R0[i][:2])*rng.uniform(.12,.3); z=haut(*p)
        if z<sol(*p)+6 or any(haut(*(p+q))<z-1.5 for q in((.6,0),(-.6,0),(0,.6),(0,-.6))): continue
        q=R0[i][:2]-R0[i-1][:2]; q=q/max(1e-6,np.hypot(*q)); m=np.array([-q[1],q[0]]); A,B_,h=rng.uniform(.35,.8),.32,rng.uniform(.9,1.7); c=[p-q*A-m*B_,p+q*A-m*B_,p+q*A+m*B_,p-q*A+m*B_]; nch+=1
        for j in range(4):
            u,v=c[j],c[(j+1)%4]; V=[(*u,z-.8),(*v,z-.8),(*v,z+h),(*u,z+h)]; e=v-u; e=e/np.hypot(*e); poser([(V[0],V[1],V[2]),(V[0],V[2],V[3])],(e[1],-e[0],0),lambda w:((w[0]+w[1])%64/4,w[2]%16/4),rng.choice([1,17]),(215,205,200,255))
        poser([((*c[0],z+h),(*c[1],z+h),(*c[2],z+h)),((*c[0],z+h),(*c[2],z+h),(*c[3],z+h))],(0,0,1),lambda w:(.1,.1),BORD,(120,112,106,255))
print('cheminées',nch)
# ---------- mobilier : lampadaires, arbres, voitures ----------
libre=distance_transform_edt(~bat)/2; arbres=[];lamp=[];auto=[]
dur=distance_transform_edt(np.isin(cls,(5,)))/2; med=distance_transform_edt(cls==8)/2
for x in np.arange(4,LX,7.5):
    for y in np.arange(4,LY,7.5):
        a,b=x+random.uniform(-1.4,1.4),y+random.uniform(-1.4,1.4); i,j=int(a*2),int(b*2)
        if i>=RX or j>=RY or i<0 or j<0: continue
        if (dur[j,i]>1.3 and libre[j,i]>4 and random.random()<.8) or (med[j,i]>1.2 and random.random()<.6 and libre[j,i]>4): arbres.append([round(a,1),round(b,1),round(random.uniform(.75,1.3),2)])
arbres=[a for a in arbres if montarts(*ma_uv(a[0],a[1])) is None]+[[*(round(float(k),1) for k in MA_O+MA_U*u+MA_V*v),e] for u,v,e in((34,46.5,1.05),(52,45,1.25),(67,46.5,.95),(81,45.5,1.1))]
nA,_,oA=dbf(R+'/StreetAxes.dbf'); axes=[]
for a,(i,t,b) in zip(oA,shp(R+'/StreetAxes.shp')):
    if a['LVL']!='0' or a['TYPE'] not in('S','I','P','IC','C'): continue
    l=poly(b)[0]-O; axes.append([a['STRNAMEFRE'],a['STRNAMEDUT'],[[round(float(p[0]),1),round(float(p[1]),1)] for p in l]])
    seg=np.hypot(*np.diff(l,axis=0).T); tot=seg.sum(); cum=np.r_[0,np.cumsum(seg)]
    def en(s): k=min(max(np.searchsorted(cum,s)-1,0),len(seg)-1); d=(l[k+1]-l[k])/max(seg[k],1e-6); return l[k]+d*(s-cum[k]),d
    cote=1
    if a['TYPE']=='S' and tot>22:
        for s in np.arange(8,tot-6,16):
            p,d=en(s); n_=np.array([d[1],-d[0]])*cote; cote=-cote
            for e in np.arange(1.5,16,.4):
                q=p+n_*e
                if classe(*q)==3:
                    q=q+n_*.5
                    if classe(*q)==3 and libre[int(q[1]*2),int(q[0]*2)]>.6 and all(abs(q[0]-w[0])+abs(q[1]-w[1])>13 for w in lamp): lamp.append([round(float(q[0]),1),round(float(q[1]),1),round(math.atan2(-n_[1],-n_[0]),2),int(np.hypot(*(q-GP))<340 or a['HIERARCHY']=='DR' and np.hypot(*(q-np.array([1000,150])))<190)])
                    break
        c=l.mean(0)
        if np.hypot(*(c-GP))>190 and tot>30 and a['HIERARCHY'] in('DR','DC','MER',''):
            for sg in(1,-1):
                for s in np.arange(10,tot-10,5.8):
                    if random.random()<.42: continue
                    p,d=en(s); n_=np.array([d[1],-d[0]])*sg; e=next((e for e in np.arange(.5,14,.25) if classe(*(p+n_*e))!=2),None)
                    if e and e>(4.2 if sg==1 else 5.2) and classe(*(p+n_*(e+.3)))==3:
                        q=p+n_*(e-1.10)
                        if all(classe(*(q+d*k))==2 for k in(-2.4,0,2.4)): auto.append([round(float(q[0]),1),round(float(q[1]),1),round(math.atan2(d[1],d[0])+(0 if sg==1 else math.pi),2)])
# parkings en plein air : rangées perpendiculaires le long des grands côtés, puis rangées centrales, avec des allées de 5,5 m
LIGNE=(232,232,226,255); nbp=0
def trait(a,b,w=.11):
    d=b-a; l=np.hypot(*d); q=np.array([d[1],-d[0]])/max(l,1e-6)*w/2; V=[a-q,a+q,b+q,b-q]; poser([tuple((*V[i],sol(*V[i])+.016) for i in t) for t in((0,1,2),(0,2,3))],(0,0,1),lambda w_:(w_[0]%64,w_[1]%64),BORD,LIGNE,1)
for a_,r_ in surf:
    if a_['TYPE']!='K' or a_['parc']: continue
    P=r_[0]; 
    if aire(P)<0: P=P[::-1]
    im_=Image.new('1',(RX,RY)); ImageDraw.Draw(im_).polygon(px(P),1); mk=np.array(im_)&~bat; prof_=distance_transform_edt(mk)/2
    pr=lambda q: float(prof_[min(max(int(q[1]*2),0),RY-1),min(max(int(q[0]*2),0),RX-1)]); pose_=[]
    def place(c,ax,cote):
        """c : centre, ax : sens de la voiture (vers l'allée)"""
        global nbp
        t=np.array([-ax[1],ax[0]])
        if min(pr(c+ax*u+t*v) for u in(-2.3,0,2.3) for v in(-.9,.9))<(.0 if cote else .6): return
        if any(pr(c+ax*u)<1.0 for u in(4.,6.,7.5)): return
        for (q,b) in pose_:
            for u in(-1.6,0,1.6,4.5,7.):
                for w in(-1.6,0,1.6):
                    if np.hypot(*(c+ax*u-q-b*w))<(2.3 if u<2 else 1.7): return
            for w in(4.5,7.):
                if np.hypot(*(c-q-b*w))<1.7: return
        pose_.append((c,ax))
        for v in(-1.25,1.25): trait(c+ax*2.4+t*v,c-ax*2.4+t*v)
        if random.random()<.84:
            k=1 if random.random()<.5 else -1; auto.append([round(float(c[0]),1),round(float(c[1]),1),round(math.atan2(ax[1]*k,ax[0]*k),2)]); nbp+=1
    crx=lambda u,v:u[0]*v[1]-u[1]*v[0]
    C_=[p for k,p in enumerate(P) if abs(crx(P[k]-P[k-1],P[(k+1)%len(P)]-P[k]))/max(1e-6,np.hypot(*(P[k]-P[k-1]))*np.hypot(*(P[(k+1)%len(P)]-P[k])))>.12]
    if len(C_)<3: C_=list(P)
    cot=sorted([(C_[k-1],C_[k]) for k in range(len(C_))],key=lambda q:-np.hypot(*(q[1]-q[0])))
    for a,b in cot:
        l=np.hypot(*(b-a)); d=(b-a)/l
        if l<19: continue
        n=np.array([-d[1],d[0]])
        for k in range(int((l-5)//2.5)): place(a+d*(3.75+k*2.5)+n*2.75,n,1)
    a,b=cot[0]; d=(b-a)/np.hypot(*(b-a)); n=np.array([-d[1],d[0]]); m=(a+b)/2
    if len(cot)>1:
        a2,b2=cot[1]; d2=(b2-a2)/np.hypot(*(b2-a2)); d2=d2*np.sign(d2@d); d=(d+d2)/np.hypot(*(d+d2)); n2=np.array([-d[1],d[0]]); m=(a+b+a2+b2)/4; n=n2
    for dbl in(1,0):
        for k in range(-60,61):
            for s_ in((1,-1) if dbl else (1,)): place(m+d*k*2.5+n*(s_*2.45 if dbl else 0),n*s_,0)
    print('parking',a_['STRNAMEFRE'],len(pose_),'places')
print('terrasses',len(TERR),'pots',len(POTS),'arbres',len(arbres),'lampadaires',len(lamp),'voitures',len(auto),'axes',len(axes))
# ---------- le réseau ----------
ST=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'donnees/stib.json'))); BLANC=(236,236,230,255)
def ruban(P,w,dz,couche,te_,dec=0.):
    """bande posée le long d'une courbe"""
    P=np.array(P); n=len(P); T_=np.gradient(P,axis=0); T_/=np.hypot(*T_.T)[:,None]+1e-9; Nn=np.stack([T_[:,1],-T_[:,0]],1); A=P+Nn*(dec-w/2); B2=P+Nn*(dec+w/2); s_=0.
    for k in range(n-1):
        if not(0<P[k][0]<LX and 0<P[k][1]<LY): continue
        q=[(*A[k],sol(*A[k])+dz),(*B2[k],sol(*B2[k])+dz),(*B2[k+1],sol(*B2[k+1])+dz),(*A[k+1],sol(*A[k+1])+dz)]; poser([(q[0],q[1],q[2]),(q[0],q[2],q[3])],(0,0,1),lambda p:(p[0]%64,p[1]%64),couche,te_,1)
def pas(P,h):
    P=np.array(P,float); L=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))]; m=np.r_[True,np.diff(L)>1e-6]; P,L=P[m],L[m]; q=np.linspace(0,L[-1],max(2,int(L[-1]/h)+1)); return np.stack([np.interp(q,L,P[:,0]),np.interp(q,L,P[:,1])],1)
def doux(P,h,sg): P=pas(P,h); e=P[[0,-1]].copy(); P=gaussian_filter(P,(sg/h,0),mode='nearest'); P[0],P[-1]=e; return P
RES=json.loads(gzip.open(OUT+'/reseau.bin').read()); voies=[]
for r_ in RES['rails']:
    P=pas(np.array(r_).reshape(-1,2)/10,1.5); k=[i for i,q in enumerate(P) if -9<q[0]<LX+9 and -9<q[1]<LY+9]
    if len(k)>4: voies+=[P[c] for c in np.split(np.array(k),np.where(np.diff(k)>1)[0]+1) if len(c)>4]
lignes=[]
for P in voies:
    for e in(-.7175,.7175): ruban(P,.20,.006,BORD,(70,70,74,255),e); ruban(P,.075,.012,58,(214,216,220,255),e)
    # fil de contact
    for k in range(0,len(P)-4,4):
        a,b=P[k],P[k+4]
        if not(0<a[0]<LX and 0<a[1]<LY): continue
        za,zb2=sol(*a)+5.75,sol(*b)+5.75; t_=(b-a)/np.hypot(*(b-a)); m=np.array([-t_[1],t_[0]])*.016
        poser([((*(a-m),za),(*(b-m),zb2),(*(b+m),zb2)),((*(a-m),za),(*(b+m),zb2),(*(a+m),za))],(0,0,1),lambda p:(.1,.1),57,(34,36,38,255)); poser([((*a,za-.016),(*b,zb2-.016),(*b,zb2+.016)),((*a,za-.016),(*b,zb2+.016),(*a,za+.016))],(m[0],m[1],0),lambda p:(.1,.1),57,(34,36,38,255))
print('voies',len(voies),[len(v) for v in voies],'lignes',len(lignes))
# rues : largeur, sens, zone piétonne
PIET=['Anspach','Beurre','Bouchers','Grand-Place','Colline','Harengs','Chair et Pain','Marché aux Herbes','Marché aux Poulets',"Tête d'Or",'Buls','Étuve','Etuve','Fripiers','Place de la Bourse','Bourse','Praet','Plattesteen','Galerie','Dinant','Agora','Mont des Arts']
noeuds={}; aretes=[]; bouts=defaultdict(list)
for a,(i,t,b) in zip(oA,shp(R+'/StreetAxes.shp')):
    if a['LVL']!='0' or a['TYPE'] not in('S','I','IC','C'): continue
    l=pas(poly(b)[0]-O,2.) if len(poly(b)[0])>1 else None
    if l is None or len(l)<2: continue
    T_=np.gradient(l,axis=0); T_/=np.hypot(*T_.T)[:,None]+1e-9; Nn=np.stack([T_[:,1],-T_[:,0]],1); dr_=[];ga_=[]
    for p,n_ in list(zip(l,Nn))[len(l)//4:max(len(l)//4+1,3*len(l)//4)]: dr_.append(next((e for e in np.arange(0,12,.3) if classe(*(p+n_*e))!=2),12)); ga_.append(next((e for e in np.arange(0,12,.3) if classe(*(p-n_*e))!=2),12))
    dr_,ga_=float(np.median(dr_)),float(np.median(ga_)); L=float(np.hypot(*np.diff(l,axis=0).T).sum()); m=l[len(l)//2]; pi_=any(k in a['STRNAMEFRE'] for k in PIET) or dr_+ga_<3.3
    ids=[noeuds.setdefault(a[k],len(noeuds)) for k in('STARTSN_ID','ENDSN_ID')]; aretes.append([ids[0],ids[1],[[round(float(x),1),round(float(y),1)] for x,y in pas(l,4.)],round(dr_,1),round(ga_,1),{'MER':3,'MAR':3,'T':2,'DC':1}.get(a['HIERARCHY'],0),int(pi_)])
    for q in ids: bouts[q].append(len(aretes)-1)
    if a['TYPE']!='S' or pi_ or not(0<m[0]<LX and 0<m[1]<LY): continue
    pav=np.hypot(*(m-GP))<330 and a['HIERARCHY'] in('DR','T'); w_=dr_+ga_; ce=(dr_-ga_)/2
    if w_>6.6 and not pav and L>34 and a['HIERARCHY'] in('DC','T','MAR','MER') :
        for q in np.arange(11,L-12,4.5):
            k=int(q/L*(len(l)-1)); ruban([l[k]+T_[k]*0,l[k]+T_[k]*1.6],.13,.012,BORD,BLANC,ce)
    if L>26 and 4<w_<15:
        for sens in(1,-1):
            q=l if sens==1 else l[::-1]; tq=T_ if sens==1 else -T_[::-1]
            for k in range(1,min(len(q)-3,10)):
                p,t_=q[k],tq[k]; n_=np.array([t_[1],-t_[0]]); r_=next((e for e in np.arange(0,10,.25) if classe(*(p+n_*e))!=2),10); g_=next((e for e in np.arange(0,10,.25) if classe(*(p-n_*e))!=2),10)
                if r_+g_<w_+1.2 and classe(*(p+n_*(r_+.4)))==3 and classe(*(p-n_*(g_+.4)))==3:
                    if hash((round(p[0]),round(p[1])))%10<(9 if a['HIERARCHY']!='DR' else 5):
                        for e in np.arange(-g_+.45,r_-.4,1.): ruban([p+t_*.3+n_*(e+.25),p+t_*1.7+n_*(e+.25),p+t_*3.2+n_*(e+.25)],.5,.013,BORD,BLANC)
                        if not pav: ruban([p+t_*4.3+n_*(.15 if w_>6 else -g_+.3),p+t_*4.3+n_*(r_-.3)],.32,.013,BORD,BLANC) if False else None
                    break
    for q in np.arange(14,L-8,27):
        k=int(q/L*(len(l)-1)); p=l[k]+Nn[k]*(1.1 if (k%2) else -1.3); z_=lambda v:sol(*v)+.014
        if classe(*p)==2: t_=T_[k]*.36; n_=Nn[k]*.36; V=[p-t_-n_,p+t_-n_,p+t_+n_,p-t_+n_]; uvm={tuple(np.round(v,3)):c for v,c in zip(V,((0,0),(1,0),(1,1),(0,1)))}; f=lambda w_,uvm=uvm:uvm[tuple(np.round(np.array(w_[:2]),3))]; X_=[(*v,z_(v)) for v in V]; poser([(X_[0],X_[1],X_[2]),(X_[0],X_[2],X_[3])],(0,0,1),f,28,(255,255,255,255),1)
# arrêts : le poteau se pose sur le trottoir le plus proche, face à la chaussée
arrets=[]
for i_,x,y,nom,L_ in ST['arrets']:
    li=[b for a,b in L_ if a=='bus' or b in('92','93')]; ty=2 if any(b in('92','93') for a,b in L_) else 1 if li else 0
    if ty==0: li=[b for a,b in L_]
    p=np.array([x,y]); m=None
    for e in np.arange(0,9,.5):
        for h in np.arange(0,6.28,.39):
            q=p+np.array([math.cos(h),math.sin(h)])*e
            if classe(*q)in(3,4) and all(classe(*(q+np.array([math.cos(k),math.sin(k)])*.8))in(3,4,2) for k in(0,1.57,3.14,4.71)) and haut(*q)<-500: m=q;break
        if m is not None: break
    if m is None: continue
    ro=min(((e,h) for e in np.arange(.5,9,.5) for h in np.arange(0,6.28,.2) if classe(*(m+np.array([math.cos(h),math.sin(h)])*e))==2),default=(9,0)); h=ro[1]; u=np.array([math.cos(h),math.sin(h)]); 
    if ro[0]<8: m=m+u*(ro[0]-1.0) if ro[0]>1.2 else m-u*(1.0-ro[0])
    abri=ty and all(classe(*(m-u*e_+np.array([-u[1],u[0]])*f_))in(3,4) and haut(*(m-u*e_+np.array([-u[1],u[0]])*f_))<-500 for e_ in(1.,2.2) for f_ in(1.,4.6)); arrets.append([round(float(m[0]),1),round(float(m[1]),1),round(h,2),nom,li,ty,int(bool(abri))])
print('arrêts',len(arrets),'dont abris',sum(a[6] for a in arrets))
# plaques de rue
plaques=[]; vus=set()
for a,(i,t,b) in zip(oA,shp(R+'/StreetAxes.shp')):
    if a['LVL']!='0' or a['TYPE'] not in('S','P') or not a['STRNAMEFRE']: continue
    l=poly(b)[0]-O; L=np.hypot(*np.diff(l,axis=0).T).sum()
    if L<18: continue
    for p,q in((l[0],l[1]),(l[-1],l[-2])):
        t_=(q-p)/max(np.hypot(*(q-p)),1e-6); c_=p+t_*8; m=None
        for o,d,lar,n2,base,ega,rdc in RUE:
            if lar<2.2 or ega<base+5.6 or abs(o[0]-c_[0])+abs(o[1]-c_[1])>42 or abs(d@t_)<.86: continue
            for u in(.75,lar-.75):
                w_=o+d*u; e=np.hypot(*(w_-p)); v=(p+t_*max(0,(w_-p)@t_))-w_
                if e<19 and v@n2>0 and (m is None or e<m[0]): m=(e,w_,n2,base)
        if m is None: continue
        k=(a['STRNAMEFRE'],round(m[1][0]/14),round(m[1][1]/14))
        if k in vus: continue
        vus.add(k); w_=m[1]+m[2]*.05; plaques.append([round(float(w_[0]),2),round(float(w_[1]),2),round(m[3]+4.62,2),round(math.atan2(m[2][1],m[2][0]),2),a['STRNAMEFRE'],a['STRNAMEDUT']])
print('plaques',len(plaques),'noms',len({p[4] for p in plaques}),'rues',len(aretes),'piétonnes',sum(e[6] for e in aretes))
# les voies ferrées à ciel ouvert sont ceintes d'un vrai mur
nm=0
for a,r in blocs:
    if a['TYPE']!='RB': continue
    for q in r:
        for k in range(len(q)):
            p0,p1=q[k-1],q[k]; l=np.hypot(*(p1-p0)); K=max(1,int(l//3)+1); d=(p1-p0)/max(l,1e-6); n_=np.array([d[1],-d[0]])
            for i in range(K):
                u,v=p0+(p1-p0)*i/K,p0+(p1-p0)*(i+1)/K; m=(u+v)/2
                if haut(*m)>-500 or not(1<m[0]<LX-1 and 1<m[1]<LY-1): continue
                zu,zv=sol(*u),sol(*v); f=lambda w:(float((w[0]-p0[0])*d[0]+(w[1]-p0[1])*d[1])/4,w[2]%16/4)
                for sg in(1,-1): e=n_*.14*sg; poser([((*(u+e),zu-.3),(*(v+e),zv-.3),(*(v+e),zv+1.9)),((*(u+e),zu-.3),(*(v+e),zv+1.9),(*(u+e),zu+1.9))],(n_[0]*sg,n_[1]*sg,0),f,1,(225,220,215,255))
                e=n_*.19; poser([((*(u-e),zu+1.9),(*(v-e),zv+1.9),(*(v+e),zv+1.9)),((*(u-e),zu+1.9),(*(v+e),zv+1.9),(*(u+e),zu+1.9))],(0,0,1),lambda w:(.1,.1),BORD,(160,166,174,255)); nm+=1
print('mur des voies ferrées',nm)
# ---------- écriture ----------
tot=0; liste=[]
for (i,j),b in sorted(B.items()):
    v=np.array(b.v,np.int64); nv=len(v); V=np.zeros(nv,dtype=[('p','<i2',3),('c','<u2'),('n','i1',4),('uv','<i2',2),('t','u1',4)]); V['p']=v[:,:3];V['c']=v[:,3];V['n']=v[:,4:8];V['uv']=v[:,8:10];V['t']=v[:,10:14]
    I=np.array(b.i,'<u4'); data=struct.pack('<4sIII',b'BXL1',nv,len(I),0)+V.tobytes()+I.tobytes(); z=gzip.compress(data,9,mtime=0); tot+=len(z); open(f'{OUT}/v_{i}_{j}.bin','wb').write(z); y=v[:,1]/50; liste.append([i,j,round(float(y.min()),1),round(float(y.max()),1)])
open(OUT+'/relief.bin','wb').write(gzip.compress((T*100).astype('<i2').tobytes(),9,mtime=0))
code=np.zeros_like(cls); code[bat]=1; code[(cls==3)]=2; code[np.isin(cls,(2,))]=3; code[np.isin(cls,(4,6,8,1))]=4; code[cls==5]=5; code[cls==9]=1
for A_,B_ in GRILLES:
    for k in range(0,11):
        q=A_+(B_-A_)*k/10; i,j=int(q[0]*2),int(q[1]*2)
        if 0<=i<RX and 0<=j<RY and code[j,i]!=2: code[j,i]=1
# bâtiments du centre qui débordent du cadre : l'atelier ne doit pas les reconstruire
bm=Image.new('L',(LX+128,LY+128),0); bd=ImageDraw.Draw(bm)
for rings,_,_ in BATI.values():
    for r in rings: bd.polygon([(float(q[0])+64,float(q[1])+64) for q in r],1)
bm=np.array(bm); bm[64:64+LY,64:64+LX]=0; open(OUT+'/bord.bin','wb').write(gzip.compress(bm.astype('u1').tobytes(),9,mtime=0)); print('bord',int(bm.sum()),'m2')
open(OUT+'/sol.bin','wb').write(gzip.compress(code.astype('u1').tobytes(),9,mtime=0))
w_=cls[580:1000,2120:2540]
for a_,b_ in((24.6,37.2),(39,51.8),(53.6,66.5),(68.4,81.2),(83.2,96.2)): w_[(JU>a_)&(JU<b_)&(abs(JV)<6.4)]=5
w_[(JU>24.5)&(JU<96.4)&(abs(JV)>9)&(abs(JV)<14)]=5; w_[(JU>24)&(JU<86)&(JV>37)&(JV<50)&(w_!=7)]=5
pal={0:(40,44,58),1:(74,80,98),2:(214,218,226),3:(214,218,226),4:(236,214,160),5:(96,150,92),6:(190,196,170),7:(120,128,150),8:(110,150,100),9:(84,70,74)}
im=np.zeros((RY,RX,3),'u1')
for k,c in pal.items(): im[cls==k]=c
Image.fromarray(im[::-1]).resize((LX,LY),Image.LANCZOS).quantize(64).save(OUT+'/plan.png',optimize=True)
json.dump(dict(morceaux=liste,arbres=arbres,lampes=lamp,autos=auto,axes=axes,terrasses=TERR,pots=POTS,lignes=lignes,arretes=arrets,rues=aretes,plaques=plaques,facades=FAC),open(OUT+'/ville.json','w'),ensure_ascii=False,separators=(',',':'))
print('triangles',sum(len(b.i)//3 for b in B.values()),'sommets',sum(len(b.v) for b in B.values()),'Mo',tot/1e6,'plus gros',max(len(b.i)//3 for b in B.values()))
