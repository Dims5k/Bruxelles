import struct,numpy as np
def dbf(f,maxn=None):
    d=open(f,'rb').read(); n,h,r=struct.unpack('<IHH',d[4:12]); F=[];p=32
    while d[p]!=13: F.append((d[p:p+11].split(b'\0')[0].decode(),chr(d[p+11]),d[p+16]));p+=32
    out=[]; n=min(n,(len(d)-h)//r)
    for i in range(min(n,maxn or n)):
        q=h+i*r+1;o={}
        for a,t,l in F: o[a]=d[q:q+l].decode('latin-1').strip('\x00 ');q+=l
        out.append(o)
    return n,F,out
def shp(f):
    d=open(f,'rb').read(); p=100
    while p+8<=len(d):
        num,l=struct.unpack('>II',d[p:p+8]); p+=8
        if p+l*2>len(d): break
        t=struct.unpack('<i',d[p:p+4])[0]; yield num,t,d[p:p+l*2]; p+=l*2
def poly(b,z=False):
    np_,n=struct.unpack('<ii',b[36:44]); parts=np.frombuffer(b,'<i4',np_,44); xy=np.frombuffer(b,'<f8',2*n,44+4*np_).reshape(-1,2)
    if z: Z=np.frombuffer(b,'<f8',n,44+4*np_+16*n+16); xy=np.c_[xy,Z]
    e=list(parts)+[n]; return [xy[e[i]:e[i+1]] for i in range(np_)]
def patch(b):
    """multipatch : liste de (type, points xyz)"""
    a,n=struct.unpack('<ii',b[36:44]); parts=np.frombuffer(b,'<i4',a,44); ty=np.frombuffer(b,'<i4',a,44+4*a); q=44+8*a
    xy=np.frombuffer(b,'<f8',2*n,q).reshape(-1,2); z=np.frombuffer(b,'<f8',n,q+16*n+16); P=np.c_[xy,z]; e=list(parts)+[n]
    return [(int(ty[i]),P[e[i]:e[i+1]]) for i in range(a)]
