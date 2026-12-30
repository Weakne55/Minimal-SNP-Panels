"""Check actual ranking membership, phenotype order and source data identity before releasing grid jobs."""
import grid,engine,extend,json
from pathlib import Path
def main():
    root=Path.cwd()
    for line in Path(__file__).with_name('inner_tasks.tsv').read_text().splitlines():
        sp,split=line.split()
        d=engine.Data(root,sp,split)
        try:
            path,_=extend.original(d,'rank',['candidate_data.npz','rankings.npz','ranking_summary.tsv','score_sample.npz'])
            extend.original(d,'ld',['panels.npz','ld_summary.tsv'])
            for mode in grid.MODES:
                p=path.parent/'grid'/mode/'small'
                grid.req((p/'DONE').is_file(),str(p))
            print('Source OK',sp,split,flush=True)
        finally:d.close()
if __name__=='__main__':main()
