from pathlib import Path
import csv,json,collections
D=Path('reports/grid_complete_r35')
stats=collections.defaultdict(collections.Counter)
for sp,split,t in csv.reader((D/'tasks.tsv').open(),delimiter='\t'):
    d=Path('results')/sp/'08_validation'
    q=d/D.name/split; old=d/'grid_reuse_r34'/split
    c=stats[sp,t];c['folds']+=1
    c['source_rank']+=(old/'rank/DONE').is_file()
    c['prepared']+=(q/'prepared/DONE').is_file()
    c['grid']+=(q/'grid/DONE').is_file()
    if (q/'grid/DONE').is_file():
        for row in csv.DictReader((q/'grid/audit.tsv').open(),delimiter='\t'):
            c[row['origin'] if row['status']=='ok' else row['status']]+=int(row['n'])
    elif (q/'checkpoints').is_dir():
        c['partial_packets']+=len(list((q/'checkpoints').glob('*.npz')))
for k,v in stats.items():print(*k,dict(v))
for f in D.glob('*/coverage.json'):
    obj=json.loads(f.read_text());obj.pop('input_hashes',None);print(f.parent.name,obj)
for sp in ['polar_bear','beluga']:
    source=Path('results')/sp/'02_genotypes/s2'
    with (source/'samples.tsv').open() as file:ns=sum(1 for _ in csv.DictReader(file,delimiter='\t'))
    with (source/'splits.tsv').open() as file:n=max(int(r['n_S2']) for r in csv.DictReader(file,delimiter='\t') if r['split']!='full')
    print(sp,'max scratch GiB per preparation task (upper bound):',round(n*(ns+8+8*61)/2**30+.125,2))
if (D/'GRID_STATUS.txt').exists():print((D/'GRID_STATUS.txt').read_text())
