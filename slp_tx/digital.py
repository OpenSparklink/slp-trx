from pathlib import Path
import numpy as np
import subprocess,shutil
from slp_tx.model import ROOT,words,events,UI

def verify_rtl(c,work,out,enable=True):
    ns,nc=c['sync_symbols'],c['cts_symbols']
    pairs={k:words(c,k) for k in (2,4,6,8)}
    if enable:
        for file in ('slp_tx.sv','tb.sv'):
            shutil.copyfile(ROOT/'rtl'/file,work/file)
        p=subprocess.run(['verilator','--binary','-j','4','--timing','--top-module','tb',
                          '-GNS='+str(ns),'-GNC='+str(nc),'slp_tx.sv','tb.sv'],cwd=work,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if p.returncode: raise RuntimeError(p.stdout[-2000:])
        subprocess.run([str(work/'obj_dir'/'Vtb')],cwd=work,check=True,stdout=subprocess.PIPE)
        rows=[row.split() for row in (work/'rtl_words.txt').read_text().splitlines()]
        assert len(rows)==4*(ns+nc)*124
        for k,golden in pairs.items():
            lines=[r for r in rows if int(r[0])==k]
            for j,r in enumerate(lines):
                assert int(r[1])==j and int(r[2])==int(j>=ns*124)
            actual=tuple(np.array([int(r[col],16) for r in lines],dtype='<u4') for col in (3,4))
            for x,y in zip(actual,golden):
                np.testing.assert_array_equal(x,y)
            # Use the simulator's output as the circuit stimulus.
            pairs[k]=actual
    for w,(a,b) in pairs.items():
        ev=events(a,b)
        assert len(a)==len(b)==(ns+nc)*124
        assert len(ev)==(ns+nc)*16 and set(x[1] for x in ev)=={w}
        assert (ev[0][0],ev[0][2])==(388.,-1)
        assert not np.any(a&b)
    a,b=pairs[c['width_ui']]
    with (out/'tx_words.csv').open('w') as stream:
        stream.write('word,time_ns,field,symbol,GTX_A_hex,GTX_B_hex\n')
        for j,(av,bv) in enumerate(zip(a,b)):
            stream.write(f'{j},{j*32*UI*1e9:.9f},{"SYNC" if j<ns*124 else "CTS"},{j//124},{av:08X},{bv:08X}\n')
    return pairs
