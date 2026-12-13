import numpy as np, pandas as pd
a=pd.read_csv('/home/user/kang/all.csv'); order=['CD14 Mono','FCGR3A Mono','B cells','CD4 T','CD8 T','NK','Megakaryocytes']
print(a[a.gene.isin(['CXCL10','CCL8','IL1RN'])][['gene','celltype','avg_log2FC','pct.1','pct.2']].sort_values(['gene','celltype']).to_string())
s=a[(a.p_val_adj<0.05)&(a.avg_log2FC>1)&(a['pct.1']>=0.2)]
m=s.groupby('gene').celltype.apply(set); n=m.apply(len)
print('robust up genes per type', s.groupby('celltype').size().to_dict())
print('robust up in all 7:', (n==7).sum(), ' >=5:', (n>=5).sum())
allsig=a[(a.p_val_adj<0.05)&(a.avg_log2FC>0.25)].groupby('gene').celltype.apply(set)
for ct in order:
    cand=s[s.celltype==ct].copy()
    cand['others']=cand.gene.map(lambda g: len(allsig.get(g,set())-{ct}))
    g=cand[cand.others==0].sort_values('avg_log2FC',ascending=False).head(10)
    print(ct, len(cand[cand.others==0]), list(zip(g.gene,g.avg_log2FC.round(1),g['pct.1'],g['pct.2'])))
# mono-shared: up in both monos but none of lymphoid
mono=s[s.celltype.isin(['CD14 Mono','FCGR3A Mono'])].groupby('gene').size(); mono=mono[mono==2].index
lymph=set(allsig[allsig.apply(lambda x: len(x & {'B cells','CD4 T','CD8 T','NK'})>0)].index)
print('myeloid-only', [g for g in mono if g not in lymph][:40])
