"""Verify all 1,710 outer and 8,550 inner training sets before prediction."""
import csv
from pathlib import Path
from collections import defaultdict
from run import jobs
def rows(suffix):
    d=[]
    for key in jobs("core"):
        with open('maps/'+key+'_'+suffix+'.csv',newline='') as f:
            t=list(csv.DictReader(f))
            assert all('_'.join([x['id'],x['r']])==key.rsplit('_',1)[0] for x in t)
            d.extend(t)
    with open(suffix+'_all.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow([{'k':'outer_fold','j':'inner_fold'}.get(c,c) for c in d[0].keys()]); w.writerows(x.values() for x in d)
    return d
if __name__=='__main__':
    raw=rows("audit")
    gap=rows("gaps")
    assert len(raw)==1710*6*2 and len(gap)==1710*6*3
    assert all(int(r['minCell'])>int(r['p']) and float(r['minGlobal'])>1e-12 for r in raw)
    assert all(int(r['rank'])==2 and float(r['relGap'])>1e-10 for r in gap)
    groups=defaultdict(list)
    for r in raw: groups[(r['id'],'outer' if r['j']=='0' else 'inner',r['K'])].append(r)
    with open('cell_diagnostics.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['dataset','split','K','fits','H','minN','minCell',
            'maxCondition','minPositiveGap','tiedBoundaryFits','tiedCellFits','tiedCells','rankDeficientFits','zeroWidthFits','zeroWidthPositiveFits'])
        for key,v in sorted(groups.items()):
            def nfits(j):return sum(int(r[j])>0 for r in v)
            if nfits('tiedCells'):print(*key,'positive eigenvalue tie fits',nfits('tiedCells'),'/',len(v))
            w.writerow([*key,len(v),'/'.join(sorted(set(r['H'] for r in v))),min(int(r['n'])for r in v),
                min(int(r['minCell'])for r in v),max(float(r['condition'])for r in v), min(float(r['minGap'])for r in v),
                nfits('ties'),nfits('tiedCells'),sum(int(r['tiedCells'])for r in v),
                nfits('singularCells'),nfits('zeroWidths'),nfits('positiveZeroWidths')])
    print('rank=2 in all fits; min relative 2-3 gap',min(float(r['relGap']) for r in gap))
    for k in ('1','2'):
        t=[r for r in raw if r['K']==k]
        for j in ('ties','tiedCells','singularCells','zeroWidths','positiveZeroWidths'):
            print('K',k,j,sum(int(r[j])>0 for r in t),'/',len(t))


