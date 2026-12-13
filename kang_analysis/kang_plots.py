import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
OUT='/mnt/project-files/kang_analysis/'; UP,DN,INK,INK2='#f47230','#257de0','#191919','#666666'
plt.rcParams.update({'font.size':10,'axes.edgecolor':INK2,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False})
order=['CD14 Mono','FCGR3A Mono','B cells','CD4 T','CD8 T','NK','Megakaryocytes']
a=pd.read_csv('/home/user/kang/all.csv'); a['gene']=a.gene.str.replace(r'-ENSG\d+','',regex=True)
s=a[(a.p_val_adj<0.05)&(a.avg_log2FC.abs()>0.5)]
c=s.assign(d=np.where(s.avg_log2FC>0,'up','down')).groupby(['celltype','d']).size().unstack().reindex(order).fillna(0).astype(int)
c.to_csv(OUT+'DE_gene_counts.csv')
fig,ax=plt.subplots(figsize=(9,4.5),dpi=150); x=np.arange(len(order)); w=.38
b1=ax.bar(x-w/2-0.01,c.up,w,color=UP,label='Up in stimulated'); b2=ax.bar(x+w/2+0.01,c.down,w,color=DN,label='Down in stimulated')
for b,v in list(zip(b1,c.up))+list(zip(b2,c.down)): ax.text(b.get_x()+b.get_width()/2,v+15,str(v),ha='center',fontsize=8,color=INK2)
ax.set_xticks(x,order); ax.set_ylabel('Number of genes'); ax.legend(frameon=False)
ax.set_title('Differentially expressed genes per cell type (padj < 0.05, |log2FC| > 0.5)',loc='left',fontsize=11,color=INK)
fig.tight_layout(); fig.savefig(OUT+'1_DE_counts_per_celltype.png'); plt.close()
# gene heatmap
lfc=a.pivot_table(index='gene',columns='celltype',values='avg_log2FC')[order]
core=['ISG15','IFI6','IFIT1','IFIT3','MX1','MX2','OAS1','RSAD2','IRF7','STAT1','XAF1','TRIM22','LY6E','IFITM3','GBP1']
mye=['CD40','IL27','IRG1','CCR1','SERPING1','ANKRD22','AQP9','TNFAIP6','CEBPD','IL10RA']
down=['S100A4','S100A6','CD44','GAPDH','RPL4','EEF1A1']
genes=[g for g in core+mye+down if g in lfc.index]
M=lfc.loc[genes].fillna(0).clip(-5,5)
cm=LinearSegmentedColormap.from_list('d',[DN,'#efefef',UP])
fig,ax=plt.subplots(figsize=(7,10),dpi=150); im=ax.imshow(M.values,cmap=cm,vmin=-5,vmax=5,aspect='auto')
ax.set_xticks(range(len(order)),order,rotation=35,ha='right'); ax.set_yticks(range(len(genes)),genes)
for i,g in enumerate(genes):
    for j,ct in enumerate(order):
        v=lfc.loc[g,ct]; ax.text(j,i,'' if pd.isna(v) else f'{v:.1f}',ha='center',va='center',fontsize=7,color=INK)
for y,lab in [(len(core)-0.5,''),(len(core)+len(mye)-0.5,'')]: ax.axhline(y,color='white',lw=3)
ax.text(len(order)-0.4,len(core)/2-0.5,'Shared core\ninterferon genes',fontsize=8,va='center',color=INK)
ax.text(len(order)-0.4,len(core)+len(mye)/2-0.5,'Not in lymphocytes\n(monocytes, plus\nmegakaryocytes)',fontsize=8,va='center',color=INK)
ax.text(len(order)-0.4,len(core)+len(mye)+len(down)/2-0.5,'Shared down',fontsize=8,va='center',color=INK)
ax.spines[:].set_visible(False); cb=fig.colorbar(im,ax=ax,shrink=.4,pad=0.22); cb.set_label('log2 fold change (stim vs ctrl)')
ax.set_title('Interferon response across cell types (blank gray = gene not tested)',loc='left',fontsize=11,color=INK)
fig.tight_layout(); fig.savefig(OUT+'2_gene_heatmap.png'); plt.close()
# pathway heatmap
o=pd.read_csv('/home/user/kang/ora.csv'); o.to_csv(OUT+'pathway_ORA_by_celltype.csv',index=False)
fig,axes=plt.subplots(1,2,figsize=(17,6.5),dpi=150,gridspec_kw={'width_ratios':[1,1],'wspace':1.1})
seq=LinearSegmentedColormap.from_list('s',['#ffffff','#84b9f3','#257de0','#0e3d7e'])
for ax,dirn in zip(axes,['up','down']):
    p=o[(o.collection=='Hallmark')&(o.direction==dirn)].pivot_table(index='term',columns='celltype',values='padj').reindex(columns=order)
    p=-np.log10(p); p=p[(p>-np.log10(0.05)).sum(axis=1)>=2] if dirn=='up' else p[(p>-np.log10(0.05)).any(axis=1)]
    p=p.loc[p.max(axis=1).sort_values(ascending=False).index].head(12).fillna(0)
    im=ax.imshow(p.clip(upper=20).values,cmap=seq,vmin=0,vmax=20,aspect='auto')
    ax.set_xticks(range(len(order)),order,rotation=35,ha='right'); ax.set_yticks(range(len(p)),[t.replace('HALLMARK_','').replace('_',' ').lower().capitalize() for t in p.index])
    for i in range(p.shape[0]):
        for j in range(p.shape[1]):
            v=p.values[i,j]; ax.text(j,i,f'{v:.0f}' if v>=1.3 else '',ha='center',va='center',fontsize=7,color='white' if v>10 else INK)
    ax.spines[:].set_visible(False); ax.set_title(f'Hallmark pathways, {dirn}-regulated genes',loc='left',fontsize=11,color=INK)
cb=fig.colorbar(im,ax=axes,shrink=.6); cb.set_label('-log10 adjusted p-value (capped at 20; blank = not significant)')
fig.savefig(OUT+'3_pathway_heatmap.png',bbox_inches='tight'); plt.close()
lfc.to_csv(OUT+'log2FC_matrix_all_celltypes.csv')
