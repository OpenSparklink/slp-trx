"""SLP 500 MHz TX. SI units internally unless a name states a unit."""
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = ROOT / 'configs'
CFG = json.loads((CONFIG_DIR / 'default.json').read_text())
R = ROOT/'results'
S = ROOT/'spice'
CHIP = 499.2e6
BIT = CHIP * 8
TC, UI = 1/CHIP, 1/BIT
CODE = '000-00+0++00++-+-000++0+--0+0-0'
SPREAD = 16
TS = 496 * TC
# Nominal series L, fitted parasitic R1, R2, C[pF] and skin coefficient.
# Coilcraft Doc 158-2, 0603HP. Rvar approximated at one frequency.
COILS = {
  12:(9,.088,.064,2.83e-5),15:(13,.078,.066,2.5e-5),
  18:(10,.066,.064,3.66e-5),22:(2,.14,.058,4.9e-5),
  27:(11,.15,.063,5.63e-5),33:(14,.17,.053,6.97e-5),
  36:(18,.2,.063,7.9e-5),39:(22,.19,.049,7.88e-5),
  43:(21,.17,.047,8.32e-5),47:(20,.24,.047,9.4e-5),
  51:(35,.28,.040,1.1e-4),56:(47,.3,.038,1.2e-4),
  68:(44,.33,.043,1.32e-4),82:(40,.46,.056,1.5e-4),
  100:(60,.54,.034,1.8e-4),110:(55,.58,.041,2e-4),
  120:(40,.72,.038,2.4e-4),150:(50,.82,.046,2.2e-4)
}

def carrier(c):
    return (4+c['channel'])*124.8e6

def gain(db):
    return 10**(db/20)

def vpk(dbm):
    return np.sqrt(.1)*gain(dbm)

def db(x):
    return 20*np.log10(np.maximum(abs(x),1e-15))

def check_config(c):
    if c['ui_per_chip']!=8 or c['width_ui'] not in (2,4,6,8):
        raise ValueError('Use 8 UI/chip, width_ui = 2, 4, 6 or 8')
    if c['channel'] not in range(52,69):
        raise ValueError('This 8 GHz test fixture supports channel indices 52..68')
    if c['sync_symbols'] not in (16,32,64,96,128,256) or c['cts_symbols'] not in (16,32):
        raise ValueError('Unsupported normal-mode symbol counts')
    if not 0 < c['rise_ps'] < 250 or not 0 < c['spice_step_ps'] <= 2:
        raise ValueError('Check edge and time step')
    vals = c['lpf_nh_pf']
    if len(vals)!=5 or any(l not in COILS for l in vals[::2]):
        raise ValueError('Use a 5-element LCLCL ladder and listed inductors')
    if min(c['if_pad_db'],c['rf_pad_db'],c['bpf_q'],c['corners'])<=0:
        raise ValueError('Use positive pad loss, Q and corner count')

def words(c, width):
    n = c['sync_symbols']+c['cts_symbols']
    symbols = np.array([{'0':0, '+':1,'-':-1}[e] for e in CODE], dtype=np.int8)
    chips = np.zeros(n*496, np.int8)
    chips[::SPREAD] = np.tile(symbols,n)
    mask = ((1<<width)-1)<<((8-width)//2)
    return tuple(np.ascontiguousarray((chips==s).astype('u1')*mask).view('<u4')
                 for s in (1,-1))

def serial_lanes(a,b):
    return [np.unpackbits(x.astype('<u4').view('u1'),bitorder='little') for x in (a,b)]

def events(a,b):
    """Recover pulse center in UI, width in UI, lane sign from the serialized words."""
    out=[]
    for sign,bits in zip((1,-1),serial_lanes(a,b)):
        edges=np.diff(np.r_[0,bits,0].astype(int))
        for i,j in zip(np.flatnonzero(edges==1),np.flatnonzero(edges==-1)):
            out.append(((i+j)/2,j-i,sign))
    return sorted(out)

def kaiser(t):
    return np.where(abs(t)<=3e-9,np.i0(10*np.sqrt(np.maximum(0.,1-(t/3e-9)**2)))/np.i0(10),0.)

def coil(c,n):
    r1,r2,cp,k=COILS[n]
    return r1,r2,cp*1e-12,k*np.sqrt(c['coil_fit_mhz']*1e6)

def rf_values(c):
    # Series / shunt / series coupled-resonator equivalent, not a PCB BOM.
    w=2*np.pi*c['bpf_center_mhz']*1e6
    bw=2*np.pi*c['bpf_bw_mhz']*1e6
    l=50/bw
    cap=2/(50*bw)
    return l,1/(w*w*l),w*l/c['bpf_q'],1/(w*w*cap),cap,c['bpf_q']/(w*cap)

def hrf(f,c):
    # Matched to 50 ohms. Transmission normalized to a through connection.
    l,cs,rs,lp,cp,rp=rf_values(c)
    s=2j*np.pi*np.where(f==0,1e-3,f)
    z=s*l+1/(s*cs)+rs
    y=s*cp+1/(s*lp)+1/rp
    return 2/(2+2*z/50+y*(50+z)**2/50)

def hbb(f,c,scales=(1.,)*5,ac=True):
    # Actual IF voltage per open-circuit single-ended A or inverted B source.
    s=2j*np.pi*np.where(f==0,1e-4,f)
    z=50+0*s
    h=np.ones_like(z)
    for i in range(4,-1,-1):
        v=c['lpf_nh_pf'][i]
        if i%2==0:
            r1,r2,cp,rk=coil(c,v)
            zl=r2+1/(1/(rk+s*v*scales[i]*1e-9)+1/(r1+1/(s*cp)))
            h*=z/(z+zl)
            z=z+zl
        else:
            zc=c['capacitor_esr_ohm']+s*c['capacitor_esl_nh']*1e-9+1/(s*v*scales[i]*1e-12)
            z=1/(1/z+1/zc)
    zc=c['ac_esr_ohm']+s*c['ac_esl_nh']*1e-9
    if ac:
        zc=zc+1/(s*c['ac_cap_nf']*1e-9)
    # Thevenin source for 3 x 50/3 ohm star, two 50-ohm sources.
    return .5*h*z/(z+50+zc/2)*gain(-c['if_pad_db'])

def base_spectrum(f,c,sign=1,scales=(1.,)*5):
    d=c['width_ui']*UI
    # Trapezoidal NRZ = ideal rectangle convolved with normalized edge box.
    b=sign==-1
    return (c['vpp_diff']*sign*gain(c['b_gain_db'] if b else 0)*d*np.sinc(f*d)
            *np.sinc(f*c['rise_ps']*1e-12)*np.exp(-2j*np.pi*f*(c['skew_b_ps']*1e-12 if b else 0))
            *hbb(f,c,scales,ac=False))

def env_spectrum(f,c,sign=1,scales=(1.,)*5):
    """Isolated pulse, short-window approximation retaining the local DC area.
    Both sidebands of the real mixer are counted. IF image around 2*LO neglected."""
    return (base_spectrum(f,c,sign,scales)*2*gain(-c['conversion_loss_db']-c['rf_pad_db'])
        *hrf(carrier(c)+f,c)*np.exp(1j*np.deg2rad(c['lo_phase_deg'])))

def mask(f,y):
    """Connected main -10 dB interval, and worst level in each frequency zone."""
    p=np.argmax(abs(y))
    z=db(y/abs(y[p]))
    lo=np.flatnonzero(z[:p]<-10)
    hi=np.flatnonzero(z[p:]<-10)
    if len(lo)==0 or len(hi)==0: raise ValueError('Unbounded -10 dB interval')
    def crossing(i):
        return (f[i]+(f[i+1]-f[i])*(-10-z[i])/(z[i+1]-z[i]))/1e6
    low,high=crossing(lo[-1]),crossing(p+hi[0]-1)
    ab=abs(f)
    s1=float(z[(ab>325e6)&(ab<400e6)].max())
    s2=float(z[ab>400e6].max())
    return dict(bw_mhz=high-low,left_mhz=low,right_mhz=high,near_db=s1,far_db=s2,
                mask_ok=bool(high-low>=500 and s1 < -10 and s2 < -18))

def correlation(t,env,phase=None):
    """Cross-correlation with a single fixed carrier phase, using linear zero padding."""
    r=kaiser(t)
    n=len(r)
    nn=1<<(2*n-1).bit_length()
    vals=np.fft.ifft(np.fft.fft(env,nn)*np.fft.fft(r,nn).conj())
    vals=np.r_[vals[-n+1:],vals[:n]]/np.sqrt(np.sum(r*r)*np.sum(abs(env)**2))
    if phase is None: phase=np.angle(vals[np.argmax(abs(vals))])
    v=np.real(vals*np.exp(-1j*phase))
    mag=abs(v)
    k=mag.argmax()
    dt=(t[1]-t[0])*1e9
    peaks=np.where((mag[1:-1]>=mag[:-2]) & (mag[1:-1]>mag[2:]))[0]+1
    sl=float(mag[peaks[peaks!=k]].max(initial=0))
    width=0.
    if mag[k]>=.92:
        a=np.flatnonzero(mag[:k]<.92)[-1]
        b=k+np.flatnonzero(mag[k:]<.92)[0]
        width=(b-a-2+(mag[a+1]-.92)/(mag[a+1]-mag[a])+(mag[b-1]-.92)/(mag[b-1]-mag[b]))*dt
    lag=(np.arange(len(vals))-n+1)*dt
    return dict(rho=float(mag[k]),t92_ns=float(width),sidelobe=sl,lag_ns=float(lag[k]),
                shape_ok=bool(width>=.5 and sl<=.1)),lag,v,float(phase)

def short_pulse(c,scales=(1.,)*5):
    # 0.5 MHz grid over +/- 4.096 GHz, re-evaluate time at 7.63 ps.
    f=np.arange(-8192,8192)*.5e6
    y=env_spectrum(f,c,1,scales)
    m=mask(f,y)
    nf=2**18
    mid=nf//2
    spec=np.zeros(nf,complex)
    spec[mid-8192:mid+8192]=y
    time=np.arange(-1024,3072)/(nf*.5e6)
    env=np.fft.ifft(np.fft.ifftshift(spec))[np.arange(-1024,3072)]*nf*.5e6
    shape,lag,corr,phase=correlation(time,env)
    return {**m,**shape},time,env*np.exp(-1j*phase),f,db(y/np.max(abs(y))),lag,corr
