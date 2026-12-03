"""decoupler TF activity (CollecTRI, ULM) on the authors' 4,131 cells (raw counts, log-normalised), summarised by the authors' labels."""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, decoupler as dc
X = pd.read_csv("original/expr_raw_all_cells.csv", index_col=0)
meta = pd.read_csv("original/cells.tsv", sep="\t").set_index("cell").loc[X.index]
a = ad.AnnData(X.values.astype(np.float32), obs=meta, var=pd.DataFrame(index=X.columns))
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
net = pd.read_csv("decoupler/collectri_human.csv")
dc.run_ulm(mat=a, net=net, source="source", target="target", weight="weight", use_raw=False, min_n=5, verbose=False)
acts = a.obsm["ulm_estimate"]; m = acts.groupby(a.obs["celltype"]).mean()
z = (m - m.mean()) / m.std(ddof=0); z.to_csv("original/tf_activity_z_by_author_label.csv"); print(z.shape)
