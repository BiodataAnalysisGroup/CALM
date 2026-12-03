"""Parse La Manno et al. 2016 human embryonic ventral midbrain (GSE76381, CEF format) into a counts matrix + labels.
'Unk' (unassigned by the authors) is dropped; gene-name suffixes (_p1, _loc4, ...) are stripped and summed."""
import gzip, re, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio, os
f = "data/reference_lamanno/GSE76381_EmbryoMoleculeCounts.cef.txt.gz"
with gzip.open(f, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ids = fh.readline().rstrip("\n").split("\t")[2:]; types = fh.readline().rstrip("\n").split("\t")[2:]; tp = fh.readline().rstrip("\n").split("\t")[2:]
    fh.readline()
    genes, rows = [], []
    for line in fh:
        p = line.rstrip("\n").split("\t"); genes.append(p[0]); rows.append(np.array(p[2:2 + len(ids)], dtype=np.int32))
X = np.vstack(rows); obs = pd.DataFrame({"cell": ids, "cell_type": types, "timepoint": tp})
sym = pd.Series(genes).str.replace(r"_(p|loc)\d+$", "", regex=True)
M = pd.DataFrame(X, index=sym).groupby(level=0).sum()
keep = obs.cell_type != "Unk"
M, obs = M.loc[:, keep.values], obs[keep].reset_index(drop=True)
os.makedirs("data/reference_lamanno/parsed", exist_ok=True)
sio.mmwrite("data/reference_lamanno/parsed/matrix.mtx", sp.csr_matrix(M.values))
pd.Series(M.index).to_csv("data/reference_lamanno/parsed/genes.tsv", index=False, header=False)
obs.to_csv("data/reference_lamanno/parsed/cells.tsv", sep="\t", index=False)
print(M.shape); print(obs.cell_type.value_counts().to_string()); print(obs.timepoint.value_counts().to_string())
