import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from adjustText import adjust_text
ann, ora_p, gsea_p, out = sys.argv[1:5]
UP, DN, NS, INK, INK2 = '#f47230', '#257de0', '#cfcfcf', '#191919', '#666666'
plt.rcParams.update({'font.size':10,'axes.edgecolor':INK2,'axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False})
df = pd.read_csv(ann, index_col=0); t = df.dropna(subset=['padj']).copy()
t['cls'] = np.where((t.padj<0.05)&(t.log2FoldChange>1),'up',np.where((t.padj<0.05)&(t.log2FoldChange<-1),'down','ns'))
t['nlp'] = -np.log10(t.padj.clip(lower=1e-140))
label = ['DUSP1','KLF15','PER1','TSC22D3','FKBP5','ZBTB16','SPARCL1','MAOA','CRISPLD2','GLUL','VCAM1','CXCL12','TSLP','WNT2','LIF','KCTD12']
# volcano
fig, ax = plt.subplots(figsize=(8,6), dpi=150)
for c,col,lab in [('ns',NS,'Not significant'),('down',DN,f'Down ({(t.cls=="down").sum()})'),('up',UP,f'Up ({(t.cls=="up").sum()})')]:
    s=t[t.cls==c]; ax.scatter(s.log2FoldChange, s.nlp, s=8 if c!='ns' else 5, c=col, alpha=.75 if c!='ns' else .5, linewidths=0, label=lab)
for x in (-1,1): ax.axvline(x, color=INK2, lw=.6, ls='--')
ax.axhline(-np.log10(0.05), color=INK2, lw=.6, ls='--')
texts=[]
for g in label:
    r=t[t.symbol==g]
    if len(r): r=r.iloc[0]; ax.scatter(r.log2FoldChange, r.nlp, s=22, facecolors='none', edgecolors=INK, lw=.8); texts.append(ax.text(r.log2FoldChange, r.nlp, g, fontsize=8, color=INK))
adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle='-', color=INK2, lw=.5))
ax.set_xlabel('log2 fold change (dexamethasone vs untreated)'); ax.set_ylabel('-log10 adjusted p-value')
ax.set_title('Volcano plot: 999 genes change more than 2-fold (padj < 0.05)', loc='left', color=INK, fontsize=11)
ax.legend(frameon=False, loc='upper left'); fig.tight_layout(); fig.savefig(out+'/1_volcano.png'); plt.close()
# MA
fig, ax = plt.subplots(figsize=(8,5), dpi=150)
sig = t.padj<0.05
ax.scatter(np.log10(t.baseMean[~sig]), t.log2FoldChange[~sig], s=4, c=NS, linewidths=0, alpha=.5, label='Not significant')
ax.scatter(np.log10(t.baseMean[sig&(t.log2FoldChange>0)]), t.log2FoldChange[sig&(t.log2FoldChange>0)], s=5, c=UP, linewidths=0, alpha=.7, label=f'Up, padj<0.05 ({(sig&(t.log2FoldChange>0)).sum()})')
ax.scatter(np.log10(t.baseMean[sig&(t.log2FoldChange<0)]), t.log2FoldChange[sig&(t.log2FoldChange<0)], s=5, c=DN, linewidths=0, alpha=.7, label=f'Down, padj<0.05 ({(sig&(t.log2FoldChange<0)).sum()})')
ax.axhline(0, color=INK2, lw=.6); ax.set_xlabel('log10 average expression (baseMean)'); ax.set_ylabel('log2 fold change')
ax.set_title('MA plot: changes are seen across all expression levels', loc='left', color=INK, fontsize=11)
ax.legend(frameon=False, markerscale=3); fig.tight_layout(); fig.savefig(out+'/2_MA_plot.png'); plt.close()
# enrichment: Hallmark ORA up vs down
o = pd.read_csv(ora_p)
def short(s): return s.replace('HALLMARK_','').replace('GOBP_','').replace('KEGG_','').replace('REACTOME_','').replace('_',' ').lower().capitalize()
fig, axes = plt.subplots(1,2, figsize=(12,5.5), dpi=150)
for ax,(dirn,col) in zip(axes,[('up',UP),('down',DN)]):
    h = o[(o.collection=='Hallmark')&(o.direction==dirn)&(o.padj<0.05)].sort_values('padj').head(10)[::-1]
    ax.barh([short(x) for x in h.term], -np.log10(h.padj), color=col, height=.65)
    for y,(v,k) in enumerate(zip(-np.log10(h.padj), h.overlap)): ax.text(v+.1, y, f'{k} genes', va='center', fontsize=8, color=INK2)
    ax.set_xlabel('-log10 adjusted p-value'); ax.set_title(f'Hallmark pathways, {dirn}-regulated genes', loc='left', fontsize=11, color=INK)
fig.tight_layout(); fig.savefig(out+'/3_hallmark_enrichment.png'); plt.close()
# GO BP up/down top 10
fig, axes = plt.subplots(1,2, figsize=(13,5.5), dpi=150)
for ax,(dirn,col) in zip(axes,[('up',UP),('down',DN)]):
    h = o[(o.collection=='GO_BP')&(o.direction==dirn)].sort_values('padj').head(10)[::-1]
    ax.barh([short(x)[:48] for x in h.term], -np.log10(h.padj), color=col, height=.65)
    ax.set_xlabel('-log10 adjusted p-value'); ax.set_title(f'Top GO biological processes, {dirn}-regulated genes', loc='left', fontsize=11, color=INK)
fig.tight_layout(); fig.savefig(out+'/4_GO_enrichment.png'); plt.close()
# GSEA NES top
g = pd.read_csv(gsea_p); g['NES']=g.NES.astype(float); g['FDR q-val']=g['FDR q-val'].astype(float)
g = g.sort_values('NES'); g = pd.concat([g.head(6), g.tail(10)]).drop_duplicates('Term')
fig, ax = plt.subplots(figsize=(8,6), dpi=150)
cols=[(UP if n>0 else DN) if q<0.05 else NS for n,q in zip(g.NES,g['FDR q-val'])]
ax.barh([short(x) for x in g.Term], g.NES, color=cols, height=.65); ax.axvline(0,color=INK2,lw=.6)
ax.set_xlabel('Normalized enrichment score (NES)'); ax.set_title('GSEA (Hallmark): colored = FDR < 0.05, gray = not significant', loc='left', fontsize=11, color=INK)
fig.tight_layout(); fig.savefig(out+'/5_GSEA_hallmark.png'); plt.close()
