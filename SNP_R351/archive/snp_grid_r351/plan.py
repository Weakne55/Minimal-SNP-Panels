from pathlib import Path
import hashlib,sys,csv,json
import pipeline as p
from pipeline import req
def check():
    data=Path('reports')/p.RUN
    listed=list(map(tuple,csv.reader((data/'tasks.tsv').open(),delimiter='\t')))
    req(listed==p.manifest() and len(listed)==160,'Changed task list, stopping')
    for k,h in p.ORIGINAL.items():
        req(p.g.sha(Path('snp_grid_r35')/k)==h,'Unexpected R35 source '+k)
    code={k:p.g.sha(p.HERE/k) for k in p.ORIGINAL}
    groups={'done':[],'ready':[],'repair':[]}
    for i,(sp,split,stage) in enumerate(listed):
        path=Path('results')/sp/'08_validation'/p.RUN/split
        for key in ('prepared','grid'):
            q=path/key
            if q.exists():
                req((q/'DONE').read_text().strip()=='COMPLETE','Incomplete committed output '+str(q))
                m=json.loads((q/'parameters.json').read_text())
                req(m['signature']['code'] in [p.ORIGINAL,code],f'Unrecognized source in {q}')
        if (path/'grid').exists():
            req((path/'prepared').exists(),f'Grid missing preparation: {path}')
            key='done'
        elif (path/'prepared').exists():key='ready'
        else:key='repair'
        groups[key].append(i)
    for k,v in groups.items():
        print(k,len(v),' '.join(str(i) for i in v),file=sys.stderr)
    for k in ('ready','repair'):print(','.join(map(str,groups[k])) or '-')
if __name__=='__main__':check()
