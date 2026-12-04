"""Bounded review experiment; no Sollab or production-runtime changes."""
from pathlib import Path
import json, shutil
import numpy as np
from scipy.io import loadmat
out=Path('results')
report={}
for case,nforces in [('Single',1),('Echo',2),('DirectEcho',2)]:
    for suffix in ['_res.mat','_info.json','_init.xml']:
        p=Path(case+suffix)
        assert p.is_file(), str(p)
        shutil.copyfile(p,out/p.name)
    mat=loadmat(case+'_res.mat',chars_as_strings=False)
    names=[''.join(c).strip() for c in mat['name'].T]
    ix=dict(zip(names,mat['dataInfo'][:2].T))
    t=mat['data_2'][0]
    def read(n):
        table,row=ix[n]; a=mat['data_'+str(table)][abs(row)-1]*np.sign(row)
        return np.broadcast_to(a[:1] if table==1 else a,t.shape)
    assert t[0]==0 and abs(t[-1]-1)<1e-10
    w=np.sqrt(3/2)
    expected=nforces/3*(1-np.cos(w*t))
    err=float(np.max(abs(read('body.s')-expected)))
    assert err<1e-7,err
    info=json.loads(Path(case+'_info.json').read_text())
    regular=[e for e in info['equations'] if e.get('section')=='regular']
    report[case]={'position_error_m':err,'initial_acceleration_m_s2':float(read('body.a')[0]),'regular_equations':regular}
for name in ['ProbeCases.mo','run.mos','analyze.py']:
    shutil.copyfile(name,out/name)
(out/'result.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
