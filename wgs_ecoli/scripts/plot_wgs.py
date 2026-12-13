import pandas as pd, matplotlib.pyplot as plt
cols=["sample","pos","ref","alt","effect","impact","gene","protein"]
d=pd.read_csv("annot/mutations_table.tsv",sep="\t",names=cols)
d.groupby(["sample","impact"]).size().unstack(fill_value=0).plot(kind="bar",stacked=True)
plt.ylabel("Variants"); plt.tight_layout(); plt.savefig("figures/1_variants_by_impact.png",dpi=200)
d.groupby(["sample","effect"]).size().unstack(fill_value=0).T.plot(kind="barh",figsize=(8,6))
plt.xlabel("Variants"); plt.tight_layout(); plt.savefig("figures/2_variant_effects.png",dpi=200)
d[d.impact.isin(["HIGH","MODERATE"])].to_csv("results_key_mutations.csv",index=False)
