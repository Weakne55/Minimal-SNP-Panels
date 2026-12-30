"""From SNP_R351, demonstrate a zero-variance panel. No data are changed."""
import sys,warnings
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path.cwd()))
from src.classifiers import predict
x=pd.DataFrame({1:[1]*12})
y=pd.Series(list('AAABBBCCCDDD'))
t=pd.DataFrame({1:[0,1,2,-1]},index=[12,13,14,15])
for m in ['gaussian_nb','hwe','empirical','hwe_shrink','centroid','knn']:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        print(m,predict(m,x,y,t).tolist(),[str(a.message) for a in w])
