from pathlib import Path
import numpy as np,pandas as pd,sys
sys.path.insert(0,str(Path.cwd()))
from src.ranking import score_all
from src.classifiers import predict
from src.config import MODELS
out=Path(__file__).resolve().parent
# Four groups of sizes 8, 10, 12, 14. For each column we specify (n0,n1,n2).
data=[[(7,1,0),(4,5,1),(1,5,6),(0,2,12)],[(4,0,4),(0,10,0),(3,6,3),(7,0,7)],[(8,0,0),(10,0,0),(12,0,0),(13,1,0)],[(8,0,0),(10,0,0),(0,0,12),(0,0,14)]]
x=pd.DataFrame({100+j:np.concatenate([np.repeat([0,1,2],v) for v in group]) for j,group in enumerate(data)})
y=pd.Series(np.repeat(list('ABCD'),[8,10,12,14]))
score_all(x,y).T.to_csv(out/'demo_scores.tsv',sep='\t',index_label='method')
x.assign(population=y).to_csv(out/'demo_genotypes.tsv',sep='\t',index_label='sample_id')
z=pd.DataFrame([[0,1,0,0],[1,1,0,2],[2,0,-1,2],[-1,-1,-1,-1]],columns=x.columns,index=['T1','T2','T3','T4'])
z.to_csv(out/'demo_test.tsv',sep='\t',index_label='sample_id')
pd.DataFrame({m:predict(m,x,y,z) for m in MODELS}).T.to_csv(out/'demo_predictions.tsv',sep='\t',index_label='method')
