import sys, numpy as np, pandas as pd, pyreadr
from scipy.stats import hypergeom
res_path, rda, out = sys.argv[1], sys.argv[2], sys.argv[3]
df = pd.read_csv(res_path, index_col=0)
r = pyreadr.read_r(rda)
gs, gg, genes = r['msigdbr_genesets'], r['msigdbr_geneset_genes'], r['msigdbr_genes']
ens2sym = genes.dropna(subset=['human_ensembl_gene']).drop_duplicates('human_ensembl_gene').set_index('human_ensembl_gene')['human_gene_symbol']
df['symbol'] = ens2sym.reindex(df.index).values
print('total', len(df), 'mapped', df.symbol.notna().sum(), 'padj NA', df.padj.isna().sum())
t = df.dropna(subset=['padj'])
s = t[t.padj<0.05]; print('sig', len(s), 'up', (s.log2FoldChange>0).sum(), 'down', (s.log2FoldChange<0).sum())
s2 = s[s.log2FoldChange.abs()>1]; print('sig&|lfc|>1', len(s2), 'up', (s2.log2FoldChange>0).sum(), 'down', (s2.log2FoldChange<0).sum())
s3 = s[s.log2FoldChange.abs()>2]; print('|lfc|>2', len(s3), (s3.log2FoldChange>0).sum(), (s3.log2FoldChange<0).sum())
print('padj<0.01', (t.padj<0.01).sum(), 'padj<1e-10', (t.padj<1e-10).sum())
print('lowest pvalue rows baseMean min among NA padj', df[df.padj.isna()].baseMean.describe().to_dict())
df.to_csv(out+'/annotated.csv')
cols=['symbol','baseMean','log2FoldChange','padj']
print('\nTOP 25 by padj'); print(t.sort_values('padj')[cols].head(25).to_string())
big = s2[s2.baseMean>100]
print('\nTOP UP by LFC (baseMean>100)'); print(big.sort_values('log2FoldChange',ascending=False)[cols].head(15).to_string())
print('\nTOP DOWN by LFC (baseMean>100)'); print(big.sort_values('log2FoldChange')[cols].head(15).to_string())
known=['DUSP1','KLF15','PER1','TSC22D3','FKBP5','ZBTB16','CRISPLD2','SPARCL1','MT2A','GLUL','ERRFI1','KLF9','CEBPD','SAA1','ADAMTS1','VCAM1','IL6','CXCL8','PTGS2','MAOA','CCDC69','DUSP6']
print('\nKNOWN'); print(df[df.symbol.isin(known)][cols].sort_values('padj').to_string())
