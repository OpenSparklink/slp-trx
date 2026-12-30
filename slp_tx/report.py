"""Generate a portable HTML viewer of the computed results. No remote assets."""
from pathlib import Path
import json,csv
from slp_tx.model import ROOT

def build(dst):
    out=dst/'results'
    data=json.loads((out/'plotdata.json').read_text())
    with (out/'tolerance.csv').open() as file:
        data['bandwidths']=[float(r['bw_mhz']) for r in csv.DictReader(file)]
    raw=json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    template=(Path(__file__).parent / 'templates' / 'report.html').read_text()
    from slp_tx.schematic import draw
    drawing=draw(data['summary']['settings'])
    (out/'circuit.svg').write_text(drawing)
    template=template.replace('@@SVG@@',drawing)
    dest=out/'index.html'
    dest.write_text(template.replace('@@DATA@@',raw))
    print('Viewer:',dest)
if __name__=='__main__': build(ROOT)
