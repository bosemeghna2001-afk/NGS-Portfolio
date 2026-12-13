import sys, glob, numpy as np, pandas as pd
up = '/mnt/user-data/uploads/'
files = {'CD14 Mono':'dddbf4c9-kang_DE_CD14__Monocytes.csv','FCGR3A Mono':'f45e02e9-kang_DE_FCGR3A__Monocytes.csv','B cells':'8b025dc3-kang_DE_B_cells.csv','CD4 T':'180c56b1-kang_DE_CD4_T_cells.csv','CD8 T':'b46eb9c8-kang_DE_CD8_T_cells.csv','NK':'dbd37488-kang_DE_NK_cells.csv','Megakaryocytes':'f96d0306-kang_DE_Megakaryocytes.csv'}
L=[]
for ct,f in files.items():
    d=pd.read_csv(up+f,index_col=0); d['celltype']=ct; d.index.name='gene'; L.append(d.reset_index())
a=pd.concat(L); a.to_csv('/home/user/kang/all.csv',index=False)
print(a.groupby('celltype').agg(n=('gene','size'),minlfc=('avg_log2FC','min'),maxlfc=('avg_log2FC','max'),sig=('p_val_adj',lambda x:(x<0.05).sum())))
for thr in [0.5,1]:
    s=a[(a.p_val_adj<0.05)&(a.avg_log2FC.abs()>thr)]
    print('\nthr',thr); print(s.assign(dir=np.where(s.avg_log2FC>0,'up','down')).groupby(['celltype','dir']).size().unstack())
