"""Coherent re-fit of TOI ephemerides from all QLP sectors."""
import numpy as np,warnings
from numba import njit
from scipy.optimize import least_squares
warnings.filterwarnings('ignore')
def noise(t,x):
    s=1.4826*np.median(np.abs(x-np.median(x)))
    _,j=np.unique(np.floor(t*24).astype(np.int64),return_inverse=True);c=np.bincount(j);h=(np.bincount(j,x)/c)[c>=max(2,np.median(c)*.6)]
    dt=np.median(np.diff(t));n=max(1,1/24/dt)
    s1=1.4826*np.median(np.abs(h-np.median(h))) if len(h)>50 else s
    return max(s,s1*np.sqrt(n))
def load(path,ra,dec,fix=True):
    """-> t [BTJD], x (=1-flux), sigma, sector; edges and upward outliers removed, known QLP clock errors corrected."""
    z=np.load(path);T,X,S,Q=[],[],[],[]
    if len(z['t'])==0:return None
    zs,zt,zf=z['s'],z['t'],z['f']
    for s in np.unique(zs):
        m=zs==s;t=zt[m].copy();x=-zf[m].astype(float)
        if fix and s in(14,15,80):
            from qlp_time_fix import error_s
            tt=np.linspace(t[0],t[-1],30);t=t-np.interp(t,tt,error_s('s7479' if s==80 else 's1415',tt+2457000,ra,dec))/86400
        g=np.flatnonzero(np.diff(t)>.5);a=np.r_[0,g+1];b=np.r_[g,len(t)-1];ok=np.ones(len(t),bool)
        for i,j in zip(a,b):ok&=~((t>=t[i])&(t<t[i]+.25))&~((t<=t[j])&(t>t[j]-.1))
        t,x=t[ok],x[ok]
        if len(t)<200:continue
        sg=noise(t,x)
        if not(np.isfinite(sg) and sg>0):continue
        ok=x>-4*sg;T.append(t[ok]);X.append(x[ok]);S.append(np.full(ok.sum(),sg));Q.append(np.full(ok.sum(),s))
    return [np.concatenate(v) for v in(T,X,S,Q)] if T else None
@njit(cache=True,fastmath=True)
def grid(t,x,w,T0,P,nP,dP,dur,hw):
    """max box S/N at each trial period for a transit centre within +-hw of T0; t relative"""
    nb=int(2*(hw+dur)/(dur/8))+1;bw=2*(hw+dur)/nb;L=8;B=np.empty(nP);C=np.empty(nP)
    W=np.zeros(nb);Y=np.zeros(nb)
    for i in range(nP):
        p=P+(i-nP//2)*dP;W[:]=0;Y[:]=0
        for j in range(len(t)):
            d=t[j]-T0;d-=p*np.floor(d/p+.5);d+=hw+dur
            if d>=0:
                k=int(d/bw)
                if k<nb:W[k]+=w[j];Y[k]+=x[j]*w[j]
        a=0.;c=0.;best=-1e9;bk=0
        for k in range(L):a+=Y[k];c+=W[k]
        for k in range(nb-L):
            if c>0:
                v=a/np.sqrt(c)
                if v>best:best=v;bk=k
            a+=Y[k+L]-Y[k];c+=W[k+L]-W[k]
        B[i]=best;C[i]=T0-hw-dur+(bk+L/2)*bw
    return B,C
def windows(t,x,s,q,P,T0,dur):
    """local-baseline corrected in-window data"""
    n=np.round((t-T0)/P).astype(int);d=t-T0-n*P;hw=min(2.5*dur,.45*P);m=np.abs(d)<hw;o=np.argsort(n[m],kind='stable')
    t,x,s,q,n,d=[v[m][o] for v in(t,x,s,q,n,d)];cut=np.flatnonzero(np.diff(n))+1;out=[]
    for i in np.split(np.arange(len(t)),cut):
        if len(i)<4:continue
        a=np.abs(d[i])>.62*dur;l=a&(d[i]<0);r=a&(d[i]>0);k=(~a).sum()
        if l.sum()<2 or r.sum()<2 or k<max(1,.5*1.24*dur/np.median(np.diff(t[i]))):continue
        c=np.polyfit(d[i][a],x[i][a],1) if a.sum()>=8 else [0,np.median(x[i][a])]
        out.append((t[i],x[i]-np.polyval(c,d[i]),s[i]*np.sqrt(1+k/a.sum()*.5),q[i],n[i]))
    return [np.concatenate(v) for v in zip(*out)] if out else None
def trap(d,dep,dur,g):
    """trapezoid, dur=FWHM, g=ingress/dur"""
    return dep*np.clip((dur*(1+g)/2-np.abs(d))/(dur*g),0,1)
def snr(W,P,T0,dur,sel=None):
    t,x,s,q,n=W;m=np.abs(t-T0-n*P)<dur/2
    if sel is not None:m&=sel
    if m.sum()<2:return 0.,0.,0
    w=1/s[m]**2;return (x[m]*w).sum()/w.sum(),(x[m]*w).sum()/np.sqrt(w.sum()),len(np.unique(n[m]))
def fit(D,P0,T00,dur0,eP,eT,span,sel=None):
    """full re-fit. times BTJD, dur days. span = baseline of the catalogue ephemeris."""
    t,x,s,q=D if sel is None else [v[sel] for v in D]
    if len(t)<200:return dict(status='NODATA')
    dur=np.clip(dur0,.03,.2*P0)
    HP=max(6*eP,.6*dur*P0/max(span,P0,20));HT=min(max(5*eT,.6*dur),.4*P0)
    N=max(abs(t-T00).max()/P0,1);dP=.2*dur/N;nP=int(2*HP/dP)|1;nP=max(nP,5)
    if nP>200000:return dict(status='TOOWIDE')
    B,C=grid(t-T00,x,1/s**2,0.,P0,nP,dP,dur,HT);i=int(np.argmax(B));P=P0+(i-nP//2)*dP;T0=T00+C[i]
    base=max(np.ptp(t)/P0,1);far=np.abs(np.arange(nP)-i)*dP*base>1.5*dur
    r=dict(nP=nP,grid_snr=float(B[i]),alias_snr=float(B[far].max()) if far.any() else 0.)
    for it in range(3):
        W=windows(t,x,s,q,P,T0,dur)
        if W is None:return dict(r,status='NOTRANSIT')
        tt,xx,ss,qq,nn=W;im=np.abs(tt-T0-nn*P)<dur/2
        if im.sum()<3:return dict(r,status='NOTRANSIT')
        k=int(np.round(np.average(nn[im],weights=1/ss[im]**2)));T0+=k*P;nn=nn-k;NN=max(np.abs(nn).max(),1)
        dep=max(snr((tt,xx,ss,qq,nn),P,T0,dur)[0],1e-5);one=nn.min()==nn.max()
        T1,P1,d1=T0,P,dur
        def res(p):return np.clip((xx-trap(tt-T1-p[0]*d1-nn*(P1+(0 if one else p[1]*d1/NN)),p[2]*dep,p[3]*d1,p[4]))/ss,-5,5)
        f=least_squares(res,[0,0,1,1,.25],bounds=([-1,-1.5,0,.4,.05],[1,1.5,4,2.2,.95]),x_scale=[.1,.1,.2,.2,.3])
        T0=T1+f.x[0]*d1;P=P1+(0 if one else f.x[1]*d1/NN);depth=f.x[2]*dep;dur=np.clip(f.x[3]*d1,.02,.3*P)
        if it and abs(f.x[0])<.05 and abs(dur/d1-1)<.1:break
    J=f.jac;rr=res(f.x);near=np.abs(tt-T0-nn*P)<dur
    u,j=np.unique(nn[near],return_inverse=True);v=rr[near];c=np.bincount(j);z=(np.bincount(j,v)/np.sqrt(c))[c>=3]
    beta=max(1.,1.4826*np.median(np.abs(z-np.median(z))) if len(z)>=6 else 1.2)
    A=J.T@J+np.diag([0,1e-9,0,1/.6**2,1/.5**2]);K=np.linalg.pinv(A)*beta**2
    eT_=np.sqrt(K[0,0])*d1;eP_=np.sqrt(K[1,1])*d1/NN if not one else np.nan
    W=(tt,xx,ss,qq,nn);d,sn,ne=snr(W,P,T0,dur);od=nn%2==1
    a=snr(W,P,T0,dur,od);b=snr(W,P,T0,dur,~od);oe=0.
    if a[2] and b[2] and a[1] and b[1]:oe=(a[0]-b[0])/np.hypot(a[0]/a[1],b[0]/b[1])/beta
    W2=windows(t,x,s,q,P,T0+P/2,dur);se=snr(W2,P,T0+P/2,dur) if W2 else (0,0,0)
    r.update(status='FIT',P=P,eP=eP_,T0=T0,eT=eT_,cov=0. if one else K[0,1]*d1*d1/NN,depth=depth,dur=dur*24,ing=f.x[4],snr=sn/beta,ntr=ne,beta=beta,oe=oe,sec_depth=se[0],sec_snr=se[1]/beta,s_min=int(qq.min()),s_max=int(qq.max()),nsec=len(np.unique(qq)),sect={int(k):round(snr(W,P,T0,dur,qq==k)[1]/beta,1) for k in np.unique(qq)},rms=float(np.median(ss)))
    return r
