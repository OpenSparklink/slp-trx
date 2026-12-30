"""Read-only consistency checks on saved results. Run with ./run.sh --verify [root]."""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np
from slp_tx.model import ROOT, UI, words, events, kaiser, mask, carrier
from slp_tx.circuit import deck

def check(root):
    out=root/'results'
    meta=json.loads((out/'metrics.json').read_text())
    assert json.loads((out/'settings.json').read_text())==meta['settings']
    c=meta['settings']
    assert all(meta['checks'].values())
    html=(out/'index.html').read_text()
    assert '@@DATA@@' not in html and '@@SVG@@' not in html
    data=json.loads(html.split('<script id="data" type="application/json">')[1].split('</script>')[0])
    assert data['summary']==meta and len(data['series'])==8
    assert (out/'circuit.svg').read_text() in html
    n=c['sync_symbols']+c['cts_symbols']
    w=c['width_ui']
    a,b=words(c,w)
    with (out/'tx_words.csv').open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==n*124 and len(events(a,b))==n*16
    for j,row in enumerate(rows):
        assert int(row['GTX_A_hex'],16)==a[j] and int(row['GTX_B_hex'],16)==b[j]
        assert row['field']==('SYNC' if j<c['sync_symbols']*124 else 'CTS')
    assert int(np.count_nonzero(a))==n*10 and int(np.count_nonzero(b))==n*6
    # Reference Kaiser -10 dB bandwidth independently from its closed-form FT.
    f=np.arange(-10000,10001)*1e5
    v=np.lib.scimath.sqrt(100-(np.pi*f*6e-9)**2)
    ft=(np.sinh(v)/v*10/np.sinh(10)).real
    bw=mask(f,ft)['bw_mhz']
    assert 520<bw<523
    print(f'Reference Kaiser bandwidth {bw:.4f} MHz. {len(rows)} words per lane.')
    mlist=meta['spice']
    assert len(mlist)==24 and len(meta['skew_tests'])==5
    for name in ('ring','macro'):
        for width in [2,4,6,8]:
            p=root/'spice'/f'{name}_{width}.cir'
            expected=deck(dict(c,width_ui=width),*words(c,width),kind=name)
            assert p.read_text()==expected
        # Integrate stored RF data in physical volts and compare with solver metrics.
        for pulse,sign in enumerate(['plus','minus']):
            r=np.genfromtxt(out/(name+'_'+sign+'.csv'),names=True,delimiter=',')
            d=next(x for x in mlist if x['pulse']==pulse and x['width_ui']==w and x['circuit']==name)
            energy=np.sum((r['rf_signal_mV']*1e-3)**2)*UI/32/50*1e15
            np.testing.assert_allclose(energy,d['energy_fj'],rtol=1e-6)
            assert np.argmax(abs(r['i_mV']))==np.argmax((-1)**pulse*r['i_mV'])
        key='frame' if name=='ring' else 'frame_macro'
        if key not in meta:continue
        fmeta=meta[key]
        p=root/'spice'/f'frame_{name}.cir'
        assert p.read_text()==deck(c,a,b,kind=name,full=True)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==fmeta['netlist_sha256']
        with np.load(out/(key+'_iq.npz')) as z:
            iq,ref,leak=z['iq_V'].astype(complex),z['reference_V'].astype(complex),z['idle_V']
            assert iq.shape==(n,7936) and ref.shape==(7936,) and z['carrier_Hz']==carrier(c)
            sync=int(z['sync_symbols'])
            assert sync==c['sync_symbols']
            for field,s in [('sync',iq[:sync]),('cts',iq[sync:])]:
                for offset,label in [(leak,'idle_subtracted_pct'),(0,'raw_error_pct')]:
                    score=100*np.linalg.norm(s-offset-ref)/(np.linalg.norm(ref)*np.sqrt(len(s)))
                    np.testing.assert_allclose(score,fmeta[field][label],atol=2e-5)
                if name=='macro':
                    e=meta['isolation_estimate']
                    q=e[field]
                    p0=e['ratio']
                    pred=100*np.sqrt(q['mean_square']+p0*p0+2*p0*q['projection'])
                    np.testing.assert_allclose(pred,fmeta[field]['raw_error_pct'],atol=2e-5)
        with (out/(key+'_events.csv')).open() as file:
            rec=list(csv.DictReader(file))
        assert len(rec)==n*16
        for (pos,_,sign),r in zip(events(a,b),rec):
            assert int(r['sign'])==sign and abs(float(r['input_ns'])-pos*UI*1e9)<1e-7
        print(f'{name} full frame. IQ errors, pulse coordinates and deck hash verified.')
    print('PASS. Checks are for data integrity, not hardware conformance.')
if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', nargs='?', type=Path, default=ROOT)
    root = parser.parse_args().root
    if not (root/'results'/'metrics.json').is_file():
        parser.error(f'No simulation results in {root}. Run ./run.sh --quick then ./run.sh --verify trial, or use ./run.sh --test for source-only checks.')
    check(root)
