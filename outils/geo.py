"""WGS84 → Lambert belge 1972 (EPSG:31370), sans bibliothèque."""
import numpy as np
def lambert(lat,lon):
    la,lo=np.radians(lat),np.radians(lon);a,f=6378137.,1/298.257223563;e2=f*(2-f);N=a/np.sqrt(1-e2*np.sin(la)**2);X=np.array([N*np.cos(la)*np.cos(lo),N*np.cos(la)*np.sin(lo),N*(1-e2)*np.sin(la)])
    s=np.pi/648000;rx,ry,rz=.3366*s,-.457*s,1.8422*s;m=1-1.2747e-6;t=np.array([-106.8686,52.2978,-103.7239]);R=np.array([[1,-rz,ry],[rz,1,-rx],[-ry,rx,1]]);Y=np.linalg.inv(R*m)@(X-(t if X.ndim==1 else t[:,None]))
    a,f=6378388.,1/297.;e2=f*(2-f);e=np.sqrt(e2);p=np.hypot(Y[0],Y[1]);lo=np.arctan2(Y[1],Y[0]);la=np.arctan2(Y[2],p*(1-e2))
    for _ in range(6): N=a/np.sqrt(1-e2*np.sin(la)**2);la=np.arctan2(Y[2]+e2*N*np.sin(la),p)
    r=np.radians;p1,p2,l0=r(49.8333339),r(51.16666723333333),r(4.367486666666666);M=lambda q:np.cos(q)/np.sqrt(1-e2*np.sin(q)**2);T=lambda q:np.tan(np.pi/4-q/2)/((1-e*np.sin(q))/(1+e*np.sin(q)))**(e/2)
    n=(np.log(M(p1))-np.log(M(p2)))/(np.log(T(p1))-np.log(T(p2)));F=M(p1)/(n*T(p1)**n);ro=a*F*T(la)**n;th=n*(lo-l0);return 150000.013+ro*np.sin(th),5400088.438-ro*np.cos(th)
