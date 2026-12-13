import sys, numpy as np, pandas as pd, pyreadr, gseapy as gp
from scipy.stats import hypergeom
ann, rda, out = sys.argv[1], sys.argv[2], sys.argv[3]
def bh(p):
    p=np.asarray(p); n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1)
    q=np.minimum.accumulate(q[::-1])[::-1]; res=np.empty(n); res[o]=np.minimum(q,1); return res
df = pd.read_csv(ann, index_col=0)
r = pyreadr.read_r(rda)
gs, gg, genes = r['msigdbr_genesets'], r['msigdbr_geneset_genes'], r['msigdbr_genes']
m = gg.merge(genes[['gene_id','human_ensembl_gene']], on='gene_id').dropna()
m = m.merge(gs[['gs_id','gs_name','gs_cat','gs_subcat']], on='gs_id')
coll = {'Hallmark': m[m.gs_cat=='H'], 'GO_BP': m[(m.gs_cat=='C5')&(m.gs_subcat=='GO:BP')], 'Reactome': m[(m.gs_cat=='C2')&(m.gs_subcat=='CP:REACTOME')], 'KEGG': m[(m.gs_cat=='C2')&(m.gs_subcat=='CP:KEGG')]}
t = df.dropna(subset=['padj'])
U = set(t.index)
sets = {'up': set(t[(t.padj<0.05)&(t.log2FoldChange>1)].index), 'down': set(t[(t.padj<0.05)&(t.log2FoldChange<-1)].index)}
sym = df['symbol']
rows=[]
for cname, cm in coll.items():
    d = cm.groupby('gs_name')['human_ensembl_gene'].apply(lambda x: set(x)&U)
    d = d[d.apply(len).between(10,500)]
    for dirn, S in sets.items():
        recs=[]
        for name, G in d.items():
            k=len(G&S)
            if k==0: continue
            p=hypergeom.sf(k-1,len(U),len(G),len(S))
            recs.append((cname,dirn,name,len(G),k,k/len(G),(k/len(S))/(len(G)/len(U)),p,','.join(sorted(str(sym.get(g)) for g in G&S))))
        rr=pd.DataFrame(recs,columns=['collection','direction','term','set_size','overlap','frac','fold_enrich','pvalue','genes'])
        rr['padj']=bh(rr.pvalue.values); rows.append(rr)
ora=pd.concat(rows).sort_values(['collection','direction','padj'])
ora.to_csv(out+'/ora_results.csv',index=False)
for (c,dn),g in ora.groupby(['collection','direction']):
    print(f'\n== {c} {dn}: {(g.padj<0.05).sum()} sig'); print(g.head(10)[['term','set_size','overlap','fold_enrich','padj']].to_string(index=False))
# GSEA prerank on stat with Hallmark (symbols)
rk = t.dropna(subset=['symbol']).sort_values('stat',ascending=False).drop_duplicates('symbol')[['symbol','stat']]
rk = rk.set_index('symbol')['stat']
hm = coll['Hallmark'].merge(genes[['human_ensembl_gene','human_gene_symbol']].drop_duplicates('human_ensembl_gene'),on='human_ensembl_gene')
gmt = hm.groupby('gs_name')['human_gene_symbol'].apply(lambda x: sorted(set(x))).to_dict()
pre = gp.prerank(rnk=rk, gene_sets=gmt, permutation_num=1000, min_size=15, max_size=500, seed=1, threads=4, outdir=None, verbose=False)
g = pre.res2d.sort_values('NES', key=lambda s: -s.astype(float))
g.to_csv(out+'/gsea_hallmark.csv',index=False)
g['FDR q-val']=g['FDR q-val'].astype(float)
print('\n== GSEA Hallmark'); print(g[g['FDR q-val']<0.05][['Term','NES','FDR q-val']].to_string(index=False))
