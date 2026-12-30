"""Audit imported vs freshly evaluated rows without rerunning training."""
from pathlib import Path
import pandas as pd,json,os
import grid
def report(root):
    records=[]
    for sp in grid.SPECIES:
        path=root/'results'/sp/'08_validation'
        for done in sorted((path/grid.RUN).glob('r??_o??_i0[123]/grid/*/*/DONE')):
            tier=done.parent.name;mode=done.parents[1].name;split=done.parents[3].name
            if tier not in ('small','large') or mode not in grid.MODES:continue
            meta=json.loads(done.with_name('parameters.json').read_text())
            n=sum(meta['status_counts'].values()); old=meta.get('reused_rows',0)
            if old:
                src=path/'grid_verified_r32'/split/'grid'/mode/tier/'parameters.json'
                grid.req(grid.sha(src)==meta['source_sha256'],f'Changed cache {src}')
            records.append(dict(species=sp,split=split,ld=mode,tier=tier,total_rows=n,imported_rows=old,other_rows=n-old,valid=meta['status_counts'].get('ok',0)))
    if records:
        f=pd.DataFrame(records)
        dest=root/'reports'/grid.RUN;dest.mkdir(parents=True,exist_ok=True)
        f.to_csv(dest/'transfer.tsv.tmp',sep='\t',index=False)
        os.replace(dest/'transfer.tsv.tmp',dest/'transfer.tsv')
        print(f.groupby(['tier','ld'])[['total_rows','imported_rows','other_rows','valid']].sum())
    else: print('No completed inner grids yet')
if __name__=='__main__':report(Path.cwd())
