"""Les vraies façades de la Grand-Place : photos libres (Wikimedia Commons, CC BY-SA 4.0), redressées, ciel découpé, rangées dans une seule image.
usage : grandplace.py dossier_photos dossier_sortie"""
import sys,json,math
import numpy as np
from PIL import Image,ImageFilter
from scipy.ndimage import label,binary_opening,binary_closing,gaussian_filter,binary_dilation
SRC,OUT=sys.argv[1:3]; V=json.load(open(OUT+'/ville.json')); FAC=V['facades']
def mil(F): return F[0]-math.sin(F[3])*F[4]/2,F[1]+math.cos(F[3])*F[4]/2
def fac(*pts):
    L=[min((F for F in FAC if F[4]>2),key=lambda F:math.hypot(mil(F)[0]-x,mil(F)[1]-n)) for x,n in pts]; return L[0],sum(F[4] for F in L)
lire=lambda n:Image.open(f'{SRC}/{n}.jpg').convert('RGB')
B='belgique-bruxelles-maison-'
def triple(im,x0,x1,y0,y1,miroir):
    """façade à trois travées égales dont on ne voit qu'une partie : la travée visible est répétée, l'autre côté est son reflet"""
    a=im.crop((x0,y0,x1,y1)); w,h=a.size; b=a.transpose(Image.FLIP_LEFT_RIGHT); o=Image.new('RGB',(w*3,h)); g,d=(b,a) if miroir else (a,b)
    o.paste(g,(0,0)); o.paste(d,(w*2,0)); m=a.crop((0,0,w,h)); o.paste(m,(w,0)); return o
def moitie(im,x0,x1,y0,y1):
    a=im.crop((x0,y0,x1,y1)); w,h=a.size; o=Image.new('RGB',(w*2,h)); o.paste(a,(w,0)); o.paste(a.transpose(Image.FLIP_LEFT_RIGHT),(0,0)); return o
sac=lire('maison-du-sac-brussels-full-view-of-the-front-facade'); pig=lire(B+'du-pigeon-02'); ja=lire(B+'de-joseph-et-anne-00'); r11=lire('grand-place-11-12-bruxelles-01'); duc=lire('maison-des-ducs-de-brabant-brussels-full-frontal-facade-')
def brouette():
    """la partie droite manque sur la photo : reflet de la gauche ; au milieu du pignon, celui du Sac, sa jumelle"""
    o=triple(sac,768,957,20,1500,False); c=sac.crop((378,20,592,556)).resize((190,560)); o.paste(c,(189,0)); return o
# nom, image, façade(s), bords gauche/droite, haut, bas, ligne du sol (pixels), densité (px/m)
E=[('roi',lire('maison-du-roi-brussels-full-frontal-neo-gothic-facade-and-ce'),[(870.4,724.8)],108,814,36,846,905,27),
('espagne',lire('maison-du-roi-d-espagne-brussels-full-view-of-the-front-faca'),[(827.9,749.3)],33,935,30,1420,1690,40),
('sac',sac,[(815.2,735.9)],200,768,12,1500,1800,44),
('brouette',brouette(),[(820.5,741.2)],0,567,0,1480,1780,44),
('louve',triple(sac,3,203,272,1440,True),[(809.7,730.5)],0,600,0,1168,1528,40),
('cygne',lire('grand-place-9-bruxelles-01'),[(852.1,657.2)],262,800,165,1270,1560,40),
('brasseurs',lire('grand-place-10-bruxelles-01'),[(858.7,652.1)],160,845,130,1480,1860,40),
('rose',r11,[(864.5,649.4),(867.5,647.8)],412,836,90,990,1262,40),
('thabor',r11,[(871.1,646.1)],50,412,195,1000,1262,40),
('ducs1',duc,[(909.3,672.8)],135,380,74,398,421,22),('ducs2',duc,[(891.3,656.6)],380,804,74,398,421,22),
('cerf',ja,[(911.5,685.6)],653,815,308,945,1175,45),('joseph',ja,[(907.8,689.6)],318,655,36,970,1175,45),('ange',ja,[(903.4,694.4)],62,318,104,970,1175,45),
('chaloupe',lire(B+'de-la-chaloupe-d-or-00'),[(900.0,698.1),(896.9,701.2)],262,704,66,1160,1395,45),
('pigeon',pig,[(894.0,704.3),(891.3,707.3)],205,745,78,1320,1620,45),('armes',moitie(pig,21,203,150,1345),[(888.1,710.9)],0,364,0,1195,1470,45),
('heaume',lire(B+'du-heaume-02'),[(854.8,743.0)],95,870,86,905,2060,40),('paon',lire(B+'du-paon-03'),[(850.3,747.5)],128,835,110,1350,2560,45),
('renard',lire(B+'du-petit-renard-et-du-ch-ne-02'),[(846.2,751.7)],85,890,76,965,2100,40),
('barbe',lire('bruxelles-sainte-barbe-2043-0065038'),[(842.4,755.5)],300,718,0,1405,1760,45),('ane',lire(B+'de-l-ne-02'),[(839.4,758.4)],262,705,60,1500,1950,45),
('cornet',lire('grote-markt-brussel-67'),[(804.2,725.8)],((190,680),(830,610),(950,1150),(10,1190)),6.4,12.2,21.5,5.2,40),
('goupil',lire('grote-markt-brussel-69'),[(798.1,721.8)],((130,345),(800,290),(960,920),(30,980)),5.9,14.8,20.8,4.6,40)]
def homographie(src,dst):
    A=[]; 
    for (x,y),(u,v) in zip(src,dst): A+=[[x,y,1,0,0,0,-u*x,-u*y],[0,0,0,x,y,1,-v*x,-v*y]]
    return np.linalg.solve(np.array(A,float),np.array(dst,float).ravel())
def ciel(im,garde=None):
    """le ciel : ce qui ressemble au haut de l'image et y est relié"""
    a=np.asarray(im.filter(ImageFilter.GaussianBlur(.6))).astype(float); r,g,b=a[...,0],a[...,1],a[...,2]; lum=a.mean(-1)
    gx=np.abs(np.diff(lum,axis=1,prepend=lum[:,:1]))+np.abs(np.diff(lum,axis=0,prepend=lum[:1]))
    bleu=(b>r+22)&(b>g+4)&(b>70); blanc=(lum>196)&(b>=r-3)&(gx<16)&(a.max(-1)-a.min(-1)<46); m=bleu|blanc
    if garde is not None: m|=(lum>88)&(b>=r-6)&(gx<9); m&=~garde
    m=np.pad(m,((1,0),(1,1)),constant_values=True); m[1:,0]=False; m[1:,-1]=False
    l,_=label(m); s=(l==l[0,0])[1:,1:-1]; s=binary_opening(s,iterations=1)|(s&np.roll(s,1,0)); return s
T,TH=2048,3780; atlas=Image.new('RGBA',(T,TH)); X=Y=H=0; P=[]; Q=[]
for e in E:
    F,lar=fac(*e[2]); sol=F[2]-F[15]
    if isinstance(e[3],tuple):
        coins,b,h,top,bas,d=e[3:]; w,hh=round(lar*d),round((top-bas)*d); y=lambda z:(top-z)*d; c=homographie([(0,y(h)),(w,y(h)),(w,y(b)),(0,y(b))],coins); im=e[1].transform((w,hh),Image.PERSPECTIVE,tuple(c),Image.BICUBIC,fillcolor=(20,30,120)); zb,zh=bas,top
    else:
        x0,x1,yh,yb,yg,d=e[3:]; k=lar/(x1-x0); zb,zh=(yg-yb)*k,(yg-yh)*k; w,hh=round(lar*d),round((zh-zb)*d); im=e[1].crop((x0,max(yh,0),x1,yb)).resize((w,hh),Image.LANCZOS)
    garde=None
    if e[0]=='espagne':
        from PIL import ImageDraw
        g=Image.new('1',(w,hh)); f=w/902; ImageDraw.Draw(g).polygon([((x-33)*f,(y-30)*f) for x,y in((330,640),(326,400),(330,300),(440,190),(462,150),(440,60),(452,34),(505,60),(505,155),(490,190),(625,300),(640,400),(628,640))],1); garde=np.array(g); garde[int(620*f-30*f):]=True
    s=ciel(im,garde); al=Image.fromarray(np.where(s,0,255).astype('u1')).filter(ImageFilter.GaussianBlur(.7)); a=np.asarray(im).astype(float)
    # lumière égalisée d'une photo à l'autre : même clarté moyenne, dominante atténuée
    v=~s; lum=a[v].mean(); a*=np.clip(128/lum,.75,1.5); mo=a[v].mean(0); a*=1+(np.array([1.045,1.0,.935])*mo.mean()/mo-1)*.55
    a[s]=np.array([150,142,130]); im=Image.fromarray(np.clip(a,0,255).astype('u1')); im.putalpha(al); Q.append((hh,w,e[0],im,F,lar,sol+zb,sol+zh))
for hh,w,n,im,F,lar,z0,z1 in sorted(Q,key=lambda q:-q[0]):
    if X+w+4>T: X=0; Y+=H+4; H=0
    assert Y+hh<=TH,(n,Y,hh); atlas.paste(im,(X,Y)); H=max(H,hh)
    P.append([n,F[0],F[1],F[3],round(lar,2),round(z0,2),round(z1,2),round(X/T,5),round(Y/TH,5),round((X+w)/T,5),round((Y+hh)/TH,5)]); X+=w+4
atlas=atlas.crop((0,0,T,TH)); atlas.save(OUT+'/photo/grandplace.webp',quality=82,method=6); json.dump(P,open(OUT+'/grandplace.json','w'),separators=(',',':')); print(len(P),'façades, bas',Y+H); atlas.convert('RGBA'); bg=Image.new('RGB',(T,TH),(255,0,255)); bg.paste(atlas,(0,0),atlas); bg.resize((1000,2000)).save('/tmp/atlas.jpg',quality=88)
for p in P: print(p[0],'haut',round(p[6]-p[5],1),'z',p[5],p[6])
