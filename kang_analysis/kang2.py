import numpy as np, pandas as pd, pyreadr
from scipy.stats import hypergeom
a=pd.read_csv('/home/user/kang/all.csv')
order=['CD14 Mono','FCGR3A Mono','B cells','CD4 T','CD8 T','NK','Megakaryocytes']
s=a[(a.p_val_adj<0.05)&(a.avg_log2FC.abs()>0.5)].copy(); s['dir']=np.where(s.avg_log2FC>0,'up','down')
upm=s[s.dir=='up'].groupby('gene').celltype.apply(set)
n=upm.apply(len)
print('up in all 7:',(n==7).sum()); core7=sorted(n[n==7].index); print(core7)
core6=sorted(n[n>=6].index); print('>=6:',len(core6))
print('up in exactly 1:', (n==1).sum())
spec=upm[n==1].apply(lambda x: list(x)[0]).value_counts(); print(spec)
lfc=a.pivot_table(index='gene',columns='celltype',values='avg_log2FC')[order]
# specific examples: up strongly in one type, not sig up elsewhere
for ct in order:
    g=s[(s.celltype==ct)&(s.dir=='up')&(s.gene.isin(upm[n==1].index))].sort_values('avg_log2FC',ascending=False).head(8)
    print(ct,'specific up:',list(zip(g.gene,g.avg_log2FC.round(1),g['pct.1'],g['pct.2'])))
dnm=s[s.dir=='down'].groupby('gene').celltype.apply(set); dn=dnm.apply(len)
print('down shared >=4:', sorted(dn[dn>=4].index)[:40])
for ct in order[:2]:
    g=s[(s.celltype==ct)&(s.dir=='down')].sort_values('avg_log2FC').head(12); print(ct,'top down',list(zip(g.gene,g.avg_log2FC.round(1))))
print(lfc.loc[[g for g in ['ISG15','IFI6','IFIT1','IFIT3','MX1','CXCL10','CCL8','CCL2','IL1RN','TNFSF10','IDO1','APOBEC3A','GBP1','LY6E','IFITM3','SOCS1','CD38','FCER1G'] if g in lfc.index]].round(1).to_string())
s.to_csv('/home/user/kang/sig.csv',index=False); lfc.to_csv('/home/user/kang/lfc_matrix.csv')
pd.Series(core7).to_csv('/home/user/kang/core7.csv',index=False)
