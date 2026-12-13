import numpy as np, pandas as pd, pyreadr
from scipy.stats import hypergeom
def bh(p):
    p=np.asarray(p); n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1)
    q=np.minimum.accumulate(q[::-1])[::-1]; r=np.empty(n); r[o]=np.minimum(q,1); return r
a=pd.read_csv('/home/user/kang/all.csv'); a['gene']=a.gene.str.replace(r'-ENSG\d+','',regex=True)
r=pyreadr.read_r('/home/user/dl/msig.rda'); gs,gg,genes=r['msigdbr_genesets'],r['msigdbr_geneset_genes'],r['msigdbr_genes']
m=gg.merge(genes[['gene_id','human_gene_symbol']],on='gene_id').merge(gs[['gs_id','gs_name','gs_cat','gs_subcat']],on='gs_id')
coll={'Hallmark':m[m.gs_cat=='H'],'Reactome':m[(m.gs_cat=='C2')&(m.gs_subcat=='CP:REACTOME')],'GO_BP':m[(m.gs_cat=='C5')&(m.gs_subcat=='GO:BP')]}
coll={k:v.groupby('gs_name').human_gene_symbol.apply(set) for k,v in coll.items()}
rows=[]
for ct,d in a.groupby('celltype'):
    U=set(d.gene)
    for dirn,S in [('up',set(d[(d.p_val_adj<0.05)&(d.avg_log2FC>0.5)].gene)),('down',set(d[(d.p_val_adj<0.05)&(d.avg_log2FC<-0.5)].gene))]:
        if len(S)<5: continue
        for cn,sets in coll.items():
            rec=[]
            for name,G in sets.items():
                G=G&U
                if not 10<=len(G)<=500: continue
                k=len(G&S)
                if k==0: continue
                rec.append((ct,dirn,cn,name,len(G),k,(k/len(S))/(len(G)/len(U)),hypergeom.sf(k-1,len(U),len(G),len(S)),','.join(sorted(G&S))))
            df=pd.DataFrame(rec,columns=['celltype','direction','collection','term','set_size','overlap','fold_enrich','pvalue','genes']); df['padj']=bh(df.pvalue.values); rows.append(df)
o=pd.concat(rows); o.to_csv('/home/user/kang/ora.csv',index=False)
for (cn,dirn),g in o[o.collection=='Hallmark'].groupby(['collection','direction']):
    p=g.pivot_table(index='term',columns='celltype',values='padj')
    p=p[(p<0.05).any(axis=1)]
    print('\n',cn,dirn); print((-np.log10(p)).round(1).fillna(0).sort_values('CD14 Mono',ascending=False).to_string())
for ct in ['CD14 Mono','CD4 T','B cells']:
    for dirn in ['up','down']:
        g=o[(o.celltype==ct)&(o.direction==dirn)&(o.collection=='Reactome')].sort_values('padj').head(5)
        print(ct,dirn,list(zip(g.term.str.replace('REACTOME_',''),g.padj.map('{:.1e}'.format))))
