"""Dispatch each fit using the exact program which prepared its inputs."""
import os,sys,json,hashlib
from pathlib import Path
from pipeline import ORIGINAL,req
sp,split=sys.argv[1:]
receipt=Path('results')/sp/'08_validation/grid_complete_r35'/split/'prepared/parameters.json'
if not receipt.is_file():
    sys.exit(f'Preparation missing for {sp} {split}. Inspect the prepare job for this index.')
code=json.loads(receipt.read_text())['signature']['code']
base=Path('snp_grid_r35' if code==ORIGINAL else 'snp_grid_r351')
for name in ['pipeline.py','summary.py']:
    req(hashlib.sha256((base/name).read_bytes()).hexdigest()==code[name],'Mismatched code for '+str(receipt))
os.execv(sys.executable,[sys.executable,str(base/'pipeline.py'),'fit',sp,split])
