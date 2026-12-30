"""Rebuild the complete local simulation. No instrument I/O or RF emission."""
import argparse,sys,csv,subprocess,hashlib,json,tempfile
from pathlib import Path
import numpy as np
from slp_tx.model import (ROOT,CONFIG_DIR,CFG,UI,carrier,kaiser,check_config,short_pulse,hbb,hrf,db,rf_values)
from slp_tx.digital import verify_rtl
from slp_tx.circuit import deck,simulate
from slp_tx.analyze import capture,ac_error,compare_macro,frame_measure,channel_power,isolation_budget

def write_rows(path,rows):
    with path.open('w',newline='') as file:
        w=csv.DictWriter(file,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def table(path,names,cols):
    np.savetxt(path,np.column_stack(cols),delimiter=',',header=names,comments='',fmt='%.9g')

def plain(x):
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,np.ndarray):return x.tolist()
    raise TypeError(str(type(x)))

def save_json(p,x):
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2,default=plain,allow_nan=False)+'\n')

def full_run(c,ab,folder,work,cache,kind='ring'):
    path=folder/f'frame_{kind}.cir'
    path.write_text(deck(c,*ab,kind=kind,full=True))
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    store=cache or work
    if kind!='ring': store=store/kind
    store.mkdir(exist_ok=True,parents=True)
    sig=store/'frame.sha256'
    raw=store/'frame.raw'
    if not(cache and sig.exists() and sig.read_text().strip()==digest and raw.is_file()):
        if sig.exists(): sig.write_text('generating')
        p=subprocess.run(['ngspice','-n','-b','-r','frame.raw','-o','frame.log',str(path)],
                         cwd=store,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        log=(store/'frame.log').read_text()
        if p.returncode or 'aborted' in log or 'No. of Data Rows' not in log:
            raise RuntimeError(log[-1500:])
        sig.write_text(digest)
    return digest,raw

def monte(c,out):
    rng=np.random.default_rng(c['seed'])
    rows=[]
    for _ in range(c['corners']):
        factors=1+rng.uniform(-.02,.02,5)
        cc=dict(c,bpf_center_mhz=c['bpf_center_mhz']+rng.uniform(-40,40),
            bpf_bw_mhz=c['bpf_bw_mhz']*rng.uniform(.95,1.05),bpf_q=c['bpf_q']*rng.uniform(.9,1.1))
        m=short_pulse(cc,factors)[0]
        rows.append({**dict(zip(('L1_factor','C1_factor','L2_factor','C2_factor','L3_factor'),factors)),
                     **{k:cc[k] for k in ('bpf_center_mhz','bpf_bw_mhz','bpf_q')},**m})
    write_rows(out/'tolerance.csv',rows)
    dist={k:np.percentile([x[k] for x in rows],[0,5,50,95,100]) for k in ('bw_mhz','near_db','far_db','rho','t92_ns','sidelobe')}
    return dict(count=len(rows),ok=sum(x['mask_ok'] and x['shape_ok'] for x in rows),
                seed=c['seed'],quantiles=[0,5,50,95,100],stats=dist)

def wave(path,p):
    t=p['t']*1e9
    table(path,'time_ns,a_p_mV,b_n_mV,comb_mV,shaped_mV,if_mV,lo_mV,mixer_mV,rf_total_mV,rf_idle_mV,rf_signal_mV,i_mV,q_mV',
          [t]+[v*1e3 for v in p['v']]+[1000*x for x in (p['idle'],p['rf'],p['env'].real,p['env'].imag)])

def as_series(p):
    # Keep the full RF sampling rate around the signal and reduce empty margins.
    t=p['t']*1e9
    m=(t>=-2)&(t<9)
    timing=p['m']['lag_ns']
    z=np.arange(-5,5.001,.02)
    f=np.arange(-1200,1201,2)
    vals=np.column_stack([t[m]]+[v[m]*1000 for v in p['v']]+[1000*x[m] for x in
                   (p['idle'],p['rf'],p['env'].real,p['env'].imag)])
    return dict(t=vals.round(5),s=np.interp(f,p['f']/1e6,p['sdb']).round(3),
                corr=np.interp(z+timing,p['lag'],p['rho']).round(6))

def run(c,work,dst,args):
    check_config(c)
    sp=dst/'spice'
    out=dst/'results'
    for folder in [sp,out]:folder.mkdir(parents=True,exist_ok=True)
    save_json(out/'settings.json',c)
    versions={'python':sys.version.split()[0],'numpy':np.__version__,
              'ngspice':subprocess.check_output(['ngspice','--version'],text=True).strip().splitlines()[1]}
    if not args.no_rtl:
        versions['verilator']=subprocess.check_output(['verilator','--version'],text=True).strip()
    print('1/5  RTL and independent Python reference',flush=True)
    rtl=verify_rtl(c,work,out,not args.no_rtl)
    w0=c['width_ui']
    a,b=rtl[w0]
    summary=dict(settings=c,tools=versions,rtl_verified=not args.no_rtl,words_per_lane=len(a),
                 pulse_count=16*len(a)//124,frame_us=len(a)*32*UI*1e6,rf_equiv_SI=rf_values(c),
                 fc_mhz=carrier(c)/1e6)
    print('2/5  Lowpass, RF and time-domain sweeps',flush=True)
    analytic=[]
    for width in (2,4,6,8):
        cc=dict(c,width_ui=width)
        m,t,e,f,lev,lag,rho=short_pulse(cc)
        analytic.append(dict(width_ui=width,**m))
        if width==w0:
            table(out/'analytic_pulse.csv','t_ns,real_mV,imag_mV,reference_unit',
                [t*1e9,e.real*1e3,e.imag*1e3,kaiser(t-m['lag_ns']*1e-9)])
            table(out/'analytic_spectrum.csv','offset_MHz,level_dB',[f/1e6,lev])
    summary['math']=analytic
    freq=np.arange(1,1501)*1e6
    table(out/'transfer.csv','frequency_MHz,IF_gain_dB,IF_phase_rad,BPF_upper_dB,BPF_lower_dB',
        [freq/1e6,db(hbb(freq,c)),np.unwrap(np.angle(hbb(freq,c))),
         db(hrf(carrier(c)+freq,c)),db(hrf(carrier(c)-freq,c))])
    summary['tolerance']=monte(c,out)
    cases=[]
    plotdata={}
    saved={}
    baseline={}
    def calc(cp,kind,name,blank=False):
        w=cp['width_ui']
        path=sp/(name+'.cir')
        path.write_text(deck(cp,*rtl[w],kind=kind,blank=blank))
        tab=simulate(path,work/name)
        if name=='macro_'+str(w0):
            ac=np.loadtxt(work/name/'if_ac.dat')
            summary['ac_abs_error']=ac_error(ac,c)
            table(out/'ac_validation.csv','frequency_Hz,spice_real,spice_imag,model_real,model_imag',
                  [*ac.T,hbb(ac[:,0],c).real,hbb(ac[:,0],c).imag])
        return tab
    for kind in ['macro','ring']:
        baseline[kind]=calc(c,kind,kind+'_idle',True)
        for width in (2,4,6,8):
            key=kind+'_'+str(width)
            stage=calc(dict(c,width_ui=width),kind,key)
            pulses=capture(c,stage,baseline[kind])
            p=pulses[0]
            for j,u in enumerate(pulses):
                cases.append(dict(circuit=kind,width_ui=width,pulse=j,**u['m']))
            print(key, 'BW %.2f MHz, corr %.5f'%(p['m']['bw_mhz'],p['m']['rho']),flush=True)
            plotdata[key]=dict(plus=as_series(p),minus=as_series(pulses[1]))
            if width==w0:
                saved[kind]=pulses
                if kind=='macro':
                    summary['independent_check']=compare_macro(p,c)
                for j,pol in enumerate(('plus','minus')):
                    wave(out/(kind+'_'+pol+'.csv'),pulses[j])
                table(out/(kind+'_spectrum.csv'),'offset_MHz,positive_dB,negative_dB',
                      [p['f'][::4]/1e6,p['sdb'][::4],pulses[1]['sdb'][::4]])
                table(out/(kind+'_correlation.csv'),'delay_ns,positive,negative_polarity_corrected',
                      [p['lag'],p['rho'],pulses[1]['rho']])
    summary['spice']=cases
    write_rows(out/'pulse_sweep.csv',cases)
    print('3/5  Time-step convergence and nonlinear ring checks',flush=True)
    variations=[]
    for key,diff in [('half_step',{'spice_step_ps':c['spice_step_ps']/2}),
                     ('ideal_match',{'ring_d4_mismatch_pct':0}),
                     ('stress_5pct',{'ring_d4_mismatch_pct':5}),
                     ('lo_low',{'lo_dbm':4}),('lo_high',{'lo_dbm':10})]:
        cc=dict(c,**diff)
        u=capture(cc,calc(cc,'ring',key),calc(cc,'ring',key+'_idle',True))[0]
        variations.append(dict(test=key,**u['m']))
    summary['ring_variations']=variations
    write_rows(out/'ring_variations.csv',variations)
    ref=saved['ring'][0]['m']
    summary['convergence_bw_delta_mhz']=abs(variations[0]['bw_mhz']-ref['bw_mhz'])
    # Errors between nominally opposite polarities. No per-lane realignment.
    skew_tests=[]
    for name,skew in [('early_ui',-UI*1e12),('no_skew',0),('nominal',c['skew_b_ps']),
                      ('late_100ps',100),('late_ui',UI*1e12)]:
        cc=dict(c,skew_b_ps=skew)
        pair=saved['ring'] if name=='nominal' else capture(cc,calc(cc,'ring','skew_'+name),baseline['ring'])
        va,vb=pair[0]['env'],pair[1]['env']
        skew_tests.append(dict(test=name,skew_ps=skew,
                 relative_lag_ps=pair[1]['m']['delay_ps']-pair[0]['m']['delay_ps'],
                 peak_ratio_db=db(np.max(abs(vb))/np.max(abs(va))),
                 polarity_error_pct=100*np.linalg.norm(va+vb)/np.linalg.norm(va)))
    summary['skew_tests']=skew_tests
    write_rows(out/'skew_tests.csv',skew_tests)
    print('4/5  Continuous ring and behavioral SPICE frames' if not args.quick else '4/5  No full SPICE frame in quick mode',flush=True)
    frameplot=None
    bands={}
    if not args.quick:
        for kind in ('ring','macro'):
            digest,raw=full_run(c,(a,b),sp,work,args.cache,kind)
            met,records,iq,leak,ideal,dt=frame_measure(raw,c,a,b,saved[kind][0]['m']['lag_ns'])
            key='frame' if kind=='ring' else 'frame_macro'
            cols,band=channel_power(iq,dt,leak)
            table(out/(key+'_bands.csv'),'offset_MHz,total_dBm,without_idle_phasor_dBm',cols)
            bands[kind]=[x.round(4) for x in cols[1:]]
            summary[key]=dict(netlist_sha256=digest,**met,**band)
            print(kind,'frame:',met['raw_rows'],'records, CTS error',round(met['cts']['raw_error_pct'],2),'%',flush=True)
            write_rows(out/(key+'_events.csv'),records)
            np.savez_compressed(out/(key+'_iq.npz'),iq_V=iq.astype('complex64'),idle_V=leak,
                      reference_V=ideal.astype('complex64'),sample_rate_Hz=1/dt,carrier_Hz=carrier(c),
                      sync_symbols=c['sync_symbols'])
            if kind=='macro':
                summary['isolation_estimate']=isolation_budget(iq,ideal,leak,c)
            if kind=='ring':
                frameplot=dict(peaks=[[r['input_ns']/1e3,round(r['peak_mv']*r['sign'],4)] for r in records],
                            window=(abs(iq[0].reshape(-1,8)).max(axis=1)*1000).round(5))
    tests=dict(analytic_vs_ac=summary['ac_abs_error']<1e-7,
        analytic_vs_rf=summary['independent_check']['rf_nrmse_pct']<1.5,
        analytic_vs_if=summary['independent_check']['if_nrmse_pct']<1.0,
        width_sensitivity=analytic[0]['bw_mhz']>analytic[3]['bw_mhz'],
        time_step=summary['convergence_bw_delta_mhz']<1.0,
        polarity=all(np.max(x[0]['env'].real)>0>np.min(x[1]['env'].real) for x in saved.values()))
    if not args.quick:
        for key in ['frame','frame_macro']:
            f=summary[key]
            tests[key+'_complete']=(f['pulse_count']==summary['pulse_count'] and
                       abs(f['duration_us']-summary['frame_us'])<1e-6)
    summary['checks']={k:bool(x) for k,x in tests.items()}
    save_json(out/'metrics.json',summary)
    print('5/5  Diagnostics:',summary['checks'],flush=True)
    if not all(tests.values()):raise RuntimeError('Simulation self-check failed, inspect metrics.json')
    data=dict(summary=summary,series=plotdata,frame=frameplot,bands=bands)
    (out/'plotdata.json').write_text(json.dumps(data,ensure_ascii=False,default=plain,separators=(',',':'),allow_nan=False))
    from slp_tx.report import build
    build(dst)
    print('Results:',out,flush=True)

def main():
    parser=argparse.ArgumentParser(
        prog='./run.sh', description=__doc__,
        epilog='Other commands: ./run.sh --test, ./run.sh --verify [output], ./run.sh --package',
    )
    parser.add_argument('--quick',action='store_true',help='Skip full-frame SPICE and save to a parallel folder')
    parser.add_argument('--no-rtl',action='store_true',help='Use Python only for the digital word source')
    parser.add_argument('--cache',type=Path,help='Store and reuse the matching continuous SPICE binary in a dedicated directory')
    parser.add_argument('--out',type=Path,help='Output root for spice/ and results/')
    parser.add_argument('--config',type=Path,help='Override a subset of configs/default.json')
    args=parser.parse_args()
    conf=dict(CFG)
    if args.config:
        path=args.config
        # Preserve the two configuration names used by the earlier launcher.
        if not path.exists() and path in (Path('config.json'), Path('example.json')):
            path=CONFIG_DIR / ('default.json' if path.name=='config.json' else path.name)
        if not path.is_file():
            parser.error(f'Config file not found: {path}')
        diff=json.loads(path.read_text())
        if set(diff)-set(conf):parser.error('Unknown config keys')
        conf.update(diff)
    if args.cache:args.cache=args.cache.resolve()
    dst=args.out or (ROOT/'trial' if args.quick or args.config or args.no_rtl else ROOT)
    if args.quick and (dst/'results'/'frame_iq.npz').exists():
        parser.error('Choose another --out folder to keep previous full-frame results together.')
    with tempfile.TemporaryDirectory(prefix='slp-tx-') as tmp:
        run(conf,Path(tmp),dst.resolve(),args)
if __name__=='__main__':main()
