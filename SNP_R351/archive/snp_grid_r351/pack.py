"""Make a compact, verified transfer archive. Run at the end of the Slurm chain."""
from pathlib import Path
import os,tarfile,json,hashlib,tempfile
base=Path('reports/grid_complete_r35')
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    return h.hexdigest()
def verify(path):
    if (path/'DONE').read_text().strip()!='COMPLETE':raise ValueError(path)
    meta=json.loads((path/'parameters.json').read_text())
    return meta
def pack():
    dst=base/'r35_results.tar.gz'; pending=0; verified={}
    with tempfile.NamedTemporaryFile(dir=base,delete=False) as f:tmp=Path(f.name)
    try:
        with tarfile.open(tmp,'w:gz',compresslevel=2) as tar:
            tar.add(base/'tasks.tsv',arcname='tasks.tsv')
            for sp in ['polar_bear','beluga']:
                q=base/sp;meta=verify(q);info=json.loads((q/'coverage.json').read_text())
                pending+=info['missing_grid_rows']
                if len(info['input_hashes'])!=80:raise ValueError('Expected 80 splits per species')
                for name,h in meta['checksums'].items():
                    if digest(q/name)!=h:raise ValueError(q/name)
                    tar.add(q/name,arcname=sp+'/'+name)
                for s,h in info['input_hashes'].items():
                    z=Path('results')/sp/'08_validation'/base.name/s
                    if digest(z/'grid/parameters.json')!=h:raise ValueError('Grid changed')
                    grid=verify(z/'grid')
                    if digest(z/'prepared/parameters.json')!=grid['signature']['inputs']:raise ValueError('Panels changed')
                    diag=z/'prepared/prefix_audit.json'
                    if diag.exists():
                        if digest(diag)!=verify(diag.parent)['checksums'][diag.name]:raise ValueError(diag)
                        tar.add(diag,arcname=f'{sp}/folds/{s}/{diag.name}')
                    for typ,files in [('prepared',['panels.npz','loci.tsv.gz']),('grid',['predictions.npz','metrics.tsv.gz'])]:
                        receipt=verify(z/typ)
                        for name in files:
                            src=z/typ/name
                            if digest(src)!=receipt['checksums'][name]:raise ValueError(src)
                            tar.add(src,arcname=f'{sp}/folds/{s}/{name}')
                            verified[str(src)]=receipt['checksums'][name]
            label='COMPLETE_GRID' if pending==0 else 'PARTIAL_GRID'
            print(label,'missing cells',pending,flush=True)
        tmp.replace(dst)
        (base/'r35_results.tar.gz.sha256').write_text(digest(dst)+'  '+dst.name+'\n')
        (base/'GRID_STATUS.txt').write_text(f'{label}\nmissing_grid_rows={pending}\n')
        print(dst,dst.stat().st_size,'bytes',flush=True)
    finally:tmp.unlink(missing_ok=True)
if __name__=='__main__':pack()
