"""Time-domain measurements on independently simulated driven and idle circuits."""
from slp_tx.model import (np,db,carrier,UI,hbb,base_spectrum,env_spectrum,mask,correlation)
from slp_tx.circuit import T0,SEP

# Exactly 32 ns-ish per slice, 32 interpolation points per serializer UI, 16 per RF cycle.
N=4096
DT=UI/32
T=np.arange(-1024,N-1024)*DT
FS=1/DT
FMAX=40e9

def interp(x,tr,i):
    return np.interp(x,tr[:,0],tr[:,i])

def envelope(y,fc):
    # Projection of the positive-frequency band onto baseband.
    f=np.fft.fftfreq(len(y),DT)
    # Samples begin at -4 chips. The chosen channels have an integer number
    # of cycles in a 16-chip window, including the 4-chip pre-trigger.
    analytic=2*np.fft.ifft(np.fft.fft(y)*((f>0)&(f<2*fc)))
    return analytic*np.exp(-2j*np.pi*fc*T)

def filter_baseline(y):
    # Soft window edges only. Pulse center after the LPF is close to +3 ns.
    return y*np.minimum(1,np.minimum((T-T[0])/3e-9,(T[-1]-T)/3e-9)).clip(0,1)**2

def rspectrum(y,fc):
    # ~0.244 MHz interpolation grid. Physical separation set by 32 ns gate.
    nfft=2**19
    f=np.fft.rfftfreq(nfft,DT)
    z=np.abs(np.fft.rfft(y,nfft))
    sel=f<=FMAX
    return f[sel]-fc,db(z[sel]/z[sel].max()),mask(f[sel]-fc,z[sel])

def capture(c,live,off):
    fc=carrier(c)
    pulses=[]
    shared=None
    for i,sign in enumerate([1,-1,1]):
        x=T+T0+i*SEP
        v=[interp(x,live,j) for j in range(1,9)]
        null=[interp(x,off,j) for j in range(1,9)]
        isolated=filter_baseline(v[-1]-null[-1])
        env=envelope(isolated,fc)
        ifv=filter_baseline(v[4]-null[4])
        ms,lag,rho,phase=correlation(T,sign*env,shared)
        if shared is None: shared=phase
        rot=env*np.exp(-1j*shared)
        f,sdb,m=rspectrum(isolated,fc)
        m.update(ms)
        m.update(dict(polarity=sign,phase_deg=np.rad2deg(phase),
                  if_peak_mv=max(abs(ifv))*1e3, rf_signal_mv=max(abs(env))*1e3,
                  rf_total_mv=max(abs(v[-1]))*1e3,
                  energy_fj=1e15*DT*sum(isolated**2)/50,
                  delay_ps=ms['lag_ns']*1000,
                  lo_feedthrough_dbm=10*np.log10(np.mean(null[-1]**2)/.05)))
        # Energy-based waveform error after time translation and real gain fit.
        m['residual_pct']=100*np.sqrt(max(0,1-m['rho']**2))
        pulses.append(dict(m=m,t=T,v=v,ifv=ifv,rf=isolated,idle=null[-1],env=rot,
                           f=f,sdb=sdb,lag=lag,rho=rho))
    return pulses

def ac_error(tr,c):
    f,r,i=tr.T
    h=hbb(f,c)
    delta=np.abs(h-(r+1j*i))
    return float(np.max(delta))

def compare_macro(p,c):
    # Reconstruct analytic shapes using the same time grid. A sine LO shifts
    # the complex exponential by -pi/2. No fitted scaling or time shift.
    s=p['m']['polarity']
    f=np.fft.fftfreq(len(T),DT)
    vif=np.fft.ifft(base_spectrum(f,c,s)*np.exp(2j*np.pi*f*T[0])).real*FS
    env=env_spectrum(f,c,s)*(abs(f)<carrier(c))
    env=np.fft.ifft(env*np.exp(2j*np.pi*f*T[0]))*FS
    rf=(env*np.exp(2j*np.pi*carrier(c)*T)*(-1j)).real
    def nrmse(a,b):
        return float(100*np.linalg.norm(a-b)/np.linalg.norm(a))
    return {'if_nrmse_pct':nrmse(vif,p['ifv']),'rf_nrmse_pct':nrmse(rf,p['rf'])}

def frame_raw(path):
    """Read an ngspice real-valued raw file without copying its full payload."""
    with path.open('rb') as f:
        lines=[]
        for _ in range(20):
            line=f.readline().strip()
            if line==b'Binary:': break
            lines.append(line)
        else: raise ValueError('Bad ngspice raw header')
        skip=f.tell()
    nn=int(next(l.split(b':')[1] for l in lines if l.startswith(b'No. Points:')))
    if not (b'v(ifp)' in lines[-2] and b'v(rf)' in lines[-1] and nn>1):
        raise ValueError('Incomplete transient or wrong variable order')
    return np.memmap(path,offset=skip,dtype='=f8',shape=(nn,3),mode='r')

def frame_measure(raw,c,a,b,delay_ns):
    """Continuous 50-ohm output, including real idle baseline and intersymbol effects."""
    from slp_tx.model import events,TC,TS,kaiser
    data=frame_raw(raw)
    m=round(TS*FS)
    ns=c['sync_symbols']
    n=ns+c['cts_symbols']
    if abs(data[-1,0]-n*TS)>5e-12: raise ValueError('Frame incomplete')
    ev=events(a,b)
    assert len(ev)==16*n
    f0=carrier(c)
    # 7.9872 Gsample/s complex retained after spectral extraction.
    dec=16
    dt=dec*DT
    nsamp=m//dec
    tgt=np.zeros(nsamp)
    for loc,_,sign in ev[:16]:
        tgt+=sign*kaiser(np.arange(nsamp)*dt-loc*UI-delay_ns*1e-9)
    # Each 496-chip symbol spans an integer number of cycles.
    k0=round(f0*TS)
    iq=np.empty((n,nsamp),dtype=np.complex128)
    frp=np.zeros(n)
    records=[]
    # Relative time offset of the RF peak vs. input bit group center.
    for sym in range(n):
        start=sym*TS
        lo=max(np.searchsorted(data[:,0],start)-1,0)
        hi=min(np.searchsorted(data[:,0],start+TS)+1,len(data))
        block=data[lo:hi]
        y=np.interp(np.arange(m)*DT+start,block[:,0],block[:,2])
        frp[sym]=np.mean(y*y)/50
        spec=np.fft.rfft(y)
        iq[sym]=np.fft.ifft(np.fft.ifftshift(spec[k0-nsamp//2:k0+nsamp//2]))*(2/dec)
        if sym==0:
            # Fit a single leakage phasor during 16..40 chips, before the
            # first pulse. Re-use it for both fields, not per symbol.
            leak=iq[0,256:640].mean()
        dv=iq[sym]-leak
        for loc,width,sign in ev[sym*16:(sym+1)*16]:
            center=(loc*UI-start)/dt
            i=int(round(center))
            seg=abs(dv[i:i+96])
            peak=i+int(np.argmax(seg))
            records.append(dict(field='SYNC' if sym<ns else 'CTS',symbol=sym,sign=sign,
                          input_ns=loc*UI*1e9,peak_ns=(start+peak*dt)*1e9,
                          peak_mv=abs(dv[peak])*1e3))
    # One common time estimate from the short fixture, one common complex gain
    # from sync. No per-chip equalization, phase, or fitted CTS parameters.
    gain0=np.vdot(tgt,(iq[:ns].mean(axis=0)-leak))/np.vdot(tgt,tgt)
    ref=gain0*tgt
    denom=np.mean(abs(ref)**2)
    def score(x):
        return float(100*np.sqrt(np.mean(abs(x-ref)**2)/denom))
    def field(x):
        return {'raw_error_pct':score(x),'idle_subtracted_pct':score(x-leak)}
    met=dict(raw_rows=len(data),duration_us=n*TS*1e6,rf_dbm=10*np.log10(frp.mean()*1000),
             signal_dbm=10*np.log10(np.mean(abs(iq-leak)**2)/.1),
             lo_dbm=10*np.log10(abs(leak)**2/.1),pulse_count=len(ev),
             sync=field(iq[:ns]),cts=field(iq[ns:]),delay_ns=delay_ns,
             gain_mv=abs(gain0)*1e3,phase_deg=np.angle(gain0,deg=True))
    return met,records,iq,leak,ref,dt

def channel_power(iq,dt,leak):
    """Coherent DFT of each whole frame. Nonoverlapping 1 MHz rectangular bins.
    Peak-envelope volts contribute |V|^2/(2*50) watts of real passband power.
    This is a diagnostic, not an analyzer sweep or a max-hold detector.
    """
    hz=np.fft.fftfreq(iq.size,dt)
    bins=np.floor(hz*1e-6+.5).astype(int)
    n=1+int(abs(bins).max())
    fft=np.fft.fft(iq.ravel())/iq.size
    def watts(spec):
        power=np.bincount(n+bins,weights=abs(spec)**2/100,minlength=2*n+1)
        return power[n-1000:n+1001]
    tot=watts(fft)
    np.testing.assert_allclose(np.sum(abs(fft)**2),np.mean(abs(iq)**2),rtol=1e-9)
    fft[0]-=leak
    isolated=watts(fft)
    def level(x): return 10*np.log10(np.maximum(1e-30,x*1000))
    dbm,clean=level(tot),level(isolated)
    return (np.arange(-1000,1001),dbm,clean),dict(center_mhz_dbm=dbm[1000],
              center_minus_idle_mhz_dbm=clean[1000],max_offcenter_mhz_dbm=max(dbm[:1000].max(),dbm[1001:].max()))

def isolation_budget(iq,ref,leak,c):
    """Only for a matched behavioral mixer. Vary the residual LO phasor
    analytically after the nonlinear/time-domain runs, hold other errors fixed.
    Coefficients use the common reference RMS voltage as the normalization."""
    scale=np.sqrt(np.mean(np.abs(ref)**2))
    n=c['sync_symbols']
    out={'ref_rms_mv':float(scale*1000),'ratio':float(abs(leak)/scale)}
    bounds=[]
    for name,field in [('sync',iq[:n]),('cts',iq[n:])]:
        error=(field-leak-ref)/scale
        e2=float(np.mean(abs(error)**2))
        mu=np.mean(error)
        x=float(np.real(mu*np.conj(leak)/abs(leak)))
        out[name]=dict(mean_square=e2,worst_projection=float(abs(mu)),projection=x)
        if e2<.25**2:
            b=float(np.sqrt(.25**2-e2+abs(mu)**2)-abs(mu))
            bounds.append(float(c['isolation_db']+20*np.log10(abs(leak)/(scale*b))))
    out['target_25_pct_db']=max(bounds) if len(bounds)==2 else None
    return out
