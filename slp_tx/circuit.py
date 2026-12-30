"""Generate independent, standalone ngspice decks from the RTL words."""
from slp_tx.model import (np, UI, TC, BIT, gain, vpk, coil, carrier, rf_values, events)
import subprocess
import shutil

# The drive is a slice from positions 13,14,15 of the first sync symbol (+,-,+).
T0=8*TC
SEP=16*TC
STOP=T0+2*SEP+26e-9
NODES='v(ap) v(bn) v(comb) v(shaped) v(ifp) v(lo) v(mix) v(rf)'

def pi_pad(tag,a,b,loss):
    k=gain(loss)
    sh=50*(k+1)/(k-1)
    se=25*(k-1/k)
    return f"""R{tag}a {a} 0 {sh:.13g}
R{tag}b {a} {b} {se:.13g}
R{tag}c {b} 0 {sh:.13g}"""

def deck(c,a,b,kind='macro',blank=False,full=False):
    fc=carrier(c)
    taps=[x for x in events(a,b) if 13*128<=x[0]<16*128]
    assert [x[2] for x in taps]==[1,-1,1]
    stop=STOP
    if full:
        taps=events(a,b)
        stop=len(a)*32*UI
    tr=c['rise_ps']*1e-12
    def pwl(sign):
        p=['0 0']
        for i,w,s in taps:
            if s!=sign or blank:continue
            tc=T0+(i-taps[0][0])*UI+(c['skew_b_ps']*1e-12 if sign<0 else 0)
            if full:
                tc=i*UI+(c['skew_b_ps']*1e-12 if sign<0 else 0)
            val=c['vpp_diff']*s*gain(c['b_gain_db'] if sign<0 else 0)
            for x,y in [(-1,-1),(-1,1),(1,-1),(1,1)]:
                p.append('%.14g %.13g'%(tc+x*w*UI/2+y*tr/2,val if x*y<0 else 0))
        p.append('%.14g 0'%(stop+1e-9))
        return 'PWL('+('\n+ ' if full else ' ').join(p)+')'
    # Each GTX pair is referred to its idle state. B uses the N leg.
    st=[f"""SLP TX / {kind} / {'complete RTL frame' if full else ('idle' if blank else 'RTL positions 13 to 15')} / {c['width_ui']} UI
* Zero-referenced open circuit Thevenin sources, unused legs terminated
* Input voltages are changes from idle, not DC common-mode levels.
.options method=trap reltol=5e-5 abstol=1e-11 vntol=1e-8 numdgt=12
.temp 25
VA srca 0 dc 0 ac 1 {pwl(1)}
VB srcb 0 dc 0 {pwl(-1)}
Ean inva 0 srca 0 -1
Ebp invb 0 srcb 0 -1
Ran inva an 50
Rta an 0 50
Rbp invb bp 50
Rtb bp 0 50"""]
    for id,port in [('a','ap'),('b','bn')]:
        st.append(f"""Rs{id} src{id} q{id} 50
Cac{id} q{id} u{id} {c['ac_cap_nf']}n
Res{id} u{id} w{id} {c['ac_esr_ohm']}
Les{id} w{id} {port} {c['ac_esl_nh']}n
Ry{id} {port} star 16.66666666667""")
    st+=['Ryc star comb 16.66666666667','* LCLCL, fixed-frequency loss fit for 0603HP']
    node='comb'
    for i,v in enumerate(c['lpf_nh_pf']):
        if i%2==0:
            r1,r2,cp,rk=coil(c,v)
            nxt='shaped' if i==4 else f'p{i}'
            st.append(f"""Rdc{i} {node} a{i} {r2}
Rskin{i} a{i} b{i} {rk:.13g}
Llp{i} b{i} {nxt} {v}n
Cpar{i} a{i} d{i} {cp:.13g}
Rpar{i} d{i} {nxt} {r1}""")
            node=nxt
        else:
            st.append(f"""Rc{i} {node} e{i} {c['capacitor_esr_ohm']}
Lc{i} e{i} f{i} {c['capacitor_esl_nh']}n
Clp{i} f{i} 0 {v}p""")
    lo=vpk(c['lo_dbm'])
    st += [pi_pad('if','shaped','ifp',c['if_pad_db']),
           f'VLO inj 0 sin(0 {2*lo:.14g} {fc:.14g} 0 0 {c["lo_phase_deg"]})',
           'Rlo inj lo 50']
    if kind=='macro':
        # With a matched load, K=2*10^(-CL/20) gives the specified single
        # sideband conversion loss. Use a separate phasor for LO feedthrough.
        g=4*gain(-c['conversion_loss_db'])/lo
        leak=2*lo*gain(-c['isolation_db'])
        st.append(f"""* 50 ohm doubly balanced mixer behavioral reference
Rin ifp 0 50
Rterm lo 0 50
Vleak leak 0 sin(0 {leak:.12g} {fc:.14g} 0 0 {c['feedthrough_phase_deg']+c['lo_phase_deg']})
Bmix mixdrv 0 V={g:.14g}*V(ifp)*V(lo)+V(leak)
Rsrc mixdrv mix 50""")
    elif kind=='ring':
        # Ideal lossless center-tapped baluns. The F sources reflect the
        # signed secondary currents to their primary, preserving power.
        for p,pri,ct,n in [('l','lo','0',c['ring_nlo']),('r','mix','ifp',c['ring_nrf'])]:
            k=.5*n
            st.append(f"""E{p}p {p}p {ct} {pri} 0 {k}
E{p}n {p}n {ct} {pri} 0 {-k}
F{p}p {pri} 0 E{p}p {-k}
F{p}n {pri} 0 E{p}n {k}""")
        d=1+c['ring_d4_mismatch_pct']*.01
        st.append(f"""* SMS7621 junction data, Table 5, with assumed 0.45 nH lead per branch
.model dm d(is=4e-8 rs=12 n=1.05 tt=10p cjo=.1p m=.35 eg=.69 xti=2 fc=.5 bv=3 ibv=10u vj=.51 tnom=25)
.model dx d(is=4e-8 rs={12*d} n=1.05 tt=10p cjo={.1*d}p m=.35 eg=.69 xti=2 fc=.5 bv=3 ibv=10u vj=.51 tnom=25)
Lpkg1 lp m1 .45n
D1 m1 rp dm
Lpkg2 rp m2 .45n
D2 m2 ln dm
Lpkg3 ln m3 .45n
D3 m3 rn dm
Lpkg4 rn m4 .45n
D4 m4 lp dx""")
    else:
        raise ValueError(kind)
    l,cs,rs,lp,cp,rp=rf_values(c)
    st+=[pi_pad('rf','mix','feed',c['rf_pad_db']),
         f"""* Band-pass resonator equivalents, finite Q. NOT individual RF BOM values.
Rr1 feed x1 {rs:.13g}
Lr1 x1 x2 {l:.13g}
Cr1 x2 mid {cs:.13g}
Lr2 mid 0 {lp:.13g}
Cr2 mid 0 {cp:.13g}
Rr2 mid 0 {rp:.13g}
Rr3 mid x3 {rs:.13g}
Lr3 x3 x4 {l:.13g}
Cr3 x4 rf {cs:.13g}
Rload rf 0 50
.control
set noaskquit
set wr_singlescale
set numdgt=13"""]
    if kind=='macro' and not blank:
        st+=['ac lin 1200 1meg 1200meg','wrdata if_ac.dat v(ifp)']
    st+=[f'tran {c["spice_step_ps"]}p {STOP:.15g} 0 {c["spice_step_ps"]}p',
         'wrdata transient.dat '+NODES,'quit','.endc','.end']
    net='\n'.join(st)+'\n'
    if full:
        return net.split('.control')[0]+f'.save v(ifp) v(rf)\n.tran 2p {stop:.16g} 0 2p\n.end\n'
    return net

def simulate(path,work):
    work.mkdir(exist_ok=True)
    shutil.copyfile(path,work/'case.cir')
    p=subprocess.run(['ngspice','-n','-b','case.cir'],cwd=work,stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT,text=True,timeout=150)
    pathdata=work/'transient.dat'
    if p.returncode!=0 or 'aborted' in p.stdout or not pathdata.exists():
        raise RuntimeError(str(path)+'\n'+p.stdout[-1500:])
    arr=np.loadtxt(pathdata)
    if arr.shape[1]!=9 or not np.all(np.isfinite(arr)) or arr[-1,0]<STOP-1e-12:
        raise RuntimeError('incomplete simulation '+str(path))
    return arr
