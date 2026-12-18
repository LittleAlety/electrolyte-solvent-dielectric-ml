#!/usr/bin/env python3
"""WP2309 high-level method check: wB97X-D4/def2-TZVPD vs r2SCAN-3c common shift."""
import csv, re, json
from pathlib import Path
import numpy as np
REPO=Path(r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code")
base=REPO/'work/or_2_3/wp2309'
out=REPO/'outputs/physics_completion/open_research_2_3/wp2309_20261218'
out.mkdir(parents=True,exist_ok=True)
def parse(outf):
    t=outf.read_text(errors='ignore')
    lines=t.splitlines(); st=[i for i,l in enumerate(lines) if l.strip()=='ORBITAL ENERGIES']
    occ=[]; core=[]
    if st:
        for l in lines[st[-1]+1:]:
            s=l.strip()
            if s.startswith('SPIN DOWN'): break
            p=s.split()
            if len(p)==4:
                try:
                    o=float(p[1]); e=float(p[3])
                    if o>0.5: occ.append(e)
                    if o>0.5 and e<-200: core.append(e)
                except: pass
    E=re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)',t)
    return {'homo_ev':occ[-1] if occ else None,
            'core_median_ev':float(np.median(core)) if core else None,
            'energy_eh':float(E[-1]) if E else None,
            'terminated':'ORCA TERMINATED NORMALLY' in t,
            'scf_converged':'SCF CONVERGED AFTER' in t}
rows=[]
for mol in ('DMC','DME'):
    for ctrl in ('A_neutral','E_li_frozen'):
        g=parse(base/f'{mol}_{ctrl}_gas'/'job.out'); w=parse(base/f'{mol}_{ctrl}_water'/'job.out')
        dh=w['homo_ev']-g['homo_ev']; dc=w['core_median_ev']-g['core_median_ev']
        rows.append({'molecule':mol,'control':ctrl,'homo_gas':g['homo_ev'],'homo_water':w['homo_ev'],
                     'dHOMO':dh,'dCore':dc,'dInternal':dh-dc,
                     'terminated':g['terminated'] and w['terminated'],
                     'scf_converged':g['scf_converged'] and w['scf_converged']})
with (out/'wp2309_highlevel.csv').open('w',newline='',encoding='utf-8') as fh:
    w=csv.DictWriter(fh,fieldnames=list(rows[0].keys()),lineterminator='\n'); w.writeheader(); w.writerows(rows)
# compare with 2.2 r2SCAN-3c values
import csv as _csv
low={r['molecule']:r for r in _csv.DictReader(open(REPO/'outputs/physics_completion/open_research_2_2/wp1_20261217/wp1_electrostatic_decomposition.csv',encoding='utf-8')) if r['control']=='E_li_frozen' and r['medium']=='water'}
comp=[]
for r in rows:
    if r['control']!='E_li_frozen': continue
    lowr=low.get(r['molecule'])
    comp.append({'molecule':r['molecule'],'high_dHOMO':r['dHOMO'],'high_dCore':r['dCore'],'high_dInt':r['dInternal'],
                 'low_homo_water':float(lowr['homo_ev']) if lowr else None,
                 'low_dHOMO': (float(lowr['homo_ev'])-float(next(x['homo_ev'] for x in _csv.DictReader(open(REPO/'outputs/physics_completion/open_research_2_2/wp1_20261217/wp1_electrostatic_decomposition.csv',encoding='utf-8')) if x['molecule']==r['molecule'] and x['control']=='E_li_frozen' and x['medium']=='gas'))) if lowr else None})
json.dump({'rows':rows,'comparison':comp,
           'note':'WP2309 high-level (wB97X-D4/def2-TZVPD) vs r2SCAN-3c; DMC/DME; frozen geometry; gas/SMD water.'},
          open(out/'wp2309_summary.json','w',encoding='utf-8'),indent=2)
print(json.dumps(rows,indent=1))
