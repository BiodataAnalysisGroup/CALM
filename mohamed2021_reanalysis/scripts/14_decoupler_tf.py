"""TF activity (decoupler 1.8, CollecTRI human, ULM) on the Mohamed 2021 singlets (SoupX counts, log-normalised),
to test whether the hybrid class names are supported by regulator activity. Outputs per-cell activities and per-class means."""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, decoupler as dc
X = pd.read_csv("scenic/expr_soupx_singlets.csv", index_col=0)          # cells x genes (SoupX counts, pySCENIC gene filter)
meta = pd.read_csv("scenic/cell_meta.tsv", sep="\t").set_index("cell").loc[X.index]
a = ad.AnnData(X.values.astype(np.float32), obs=meta, var=pd.DataFrame(index=X.columns))
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
net = pd.read_csv("decoupler/collectri_human.csv")   # fetched once with env decoupler_fetch (omnipath)
dc.run_ulm(mat=a, net=net, source="source", target="target", weight="weight", use_raw=False, min_n=5, verbose=False)
acts = a.obsm["ulm_estimate"]; acts.to_csv("decoupler/ulm_activity_per_cell.csv")
m = acts.groupby(a.obs["class"]).mean(); m.to_csv("decoupler/ulm_activity_mean_by_class.csv")
print("TFs scored:", acts.shape[1], "| cells:", acts.shape[0], "| CollecTRI edges:", len(net))
