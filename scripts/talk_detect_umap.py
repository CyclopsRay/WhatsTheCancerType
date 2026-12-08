"""Picture of the PCA-kNN detect score for the final talk (slide "Detect"): one held-out person.

Refits the D3 leave-one-person-out space for one person (detect_supervised.fit_space: 2,000 HVGs of
the other people's cells, z-scored, 50 PCs; same settings, own subsample), then draws a UMAP of
the 50-PC space for a subsample of the other people's healthy cells (the kNN reference) together
with every cell of the held-out person. UMAP is only the picture: distances are measured in the
50-PC space. Flags come from the SAVED per-cell scores (detect/supervised_cells.tsv.gz, lopo,
pca_knn) with the H1 calibration (other eligible people's healthy cells of the same object,
conformal p <= 0.05), so the flagged share equals h1_units.tsv `frac05`.

Writes OUT/detect_umap_{DONOR}.tsv. Usage (Slurm, CPU):
  python talk_detect_umap.py DATA_DIR CELLS_DIR DERIVED OUT OBJECT DONOR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import umap

sys.path.insert(0, str(Path(__file__).resolve().parent))
from next_common import SEED, load_object  # noqa: E402
from detect_supervised import MAX_TRAIN, eligible, fit_space  # noqa: E402

N_REF = 10000


def main(data_dir, cells_dir, derived, out, obj, donor):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    X, obs, names = load_object(data_dir, cells_dir, obj)
    X = X.tocsr()
    names = pd.Index(names).astype(str)
    pool = np.where((obs.donor_id != donor).to_numpy())[0]
    if len(pool) > MAX_TRAIN:
        pool = np.sort(rng.choice(pool, MAX_TRAIN, replace=False))
    score = fit_space(X[pool], (obs.route.to_numpy()[pool] != "normal").astype(int), names, rng)
    ref = pool[(obs.route.to_numpy()[pool] == "normal")]
    ref = np.sort(rng.choice(ref, min(N_REF, len(ref)), replace=False))
    te = np.where((obs.donor_id == donor).to_numpy())[0]
    _, _, Qr = score(X[ref])
    _, knn_refit, Qt = score(X[te])
    emb = umap.UMAP(n_neighbors=30, min_dist=0.3, random_state=SEED).fit_transform(np.vstack([Qr, Qt]))

    sup = pd.read_csv(Path(derived) / "detect" / "supervised_cells.tsv.gz", sep="\t")
    sup = sup[(sup.setting == "lopo") & (sup.object == obj)]
    keep = set(eligible(obs))
    cal = sup.loc[(sup.route == "normal") & (sup.donor_id != donor) & sup.donor_id.isin(keep), "pca_knn"].to_numpy()
    mine = sup[sup.donor_id == donor].set_index("row").pca_knn.reindex(te).to_numpy()
    cal_sorted = np.sort(cal)
    p = (1 + len(cal) - np.searchsorted(cal_sorted, mine, side="left")) / (1 + len(cal))
    T = pd.DataFrame(dict(group=["reference"] * len(ref) + list(np.where(obs.route.to_numpy()[te] == "normal",
                                                                          "own healthy", "polyp")),
                          specimen=list(obs["HTAN Specimen ID"].to_numpy()[ref]) + list(obs["HTAN Specimen ID"].to_numpy()[te]),
                          route=list(obs.route.to_numpy()[ref]) + list(obs.route.to_numpy()[te]),
                          cell_type=list(obs.Cell_Type.to_numpy()[ref]) + list(obs.Cell_Type.to_numpy()[te]),
                          umap1=emb[:, 0], umap2=emb[:, 1],
                          pca_knn=np.r_[np.full(len(ref), np.nan), mine],
                          pca_knn_refit=np.r_[np.full(len(ref), np.nan), knn_refit],
                          flag=np.r_[np.zeros(len(ref), bool), p <= 0.05]))
    T.to_csv(out / f"detect_umap_{donor}.tsv", sep="\t", index=False, float_format="%.5g")
    t = T[T.group != "reference"]
    print("refit vs saved score Spearman", round(t[["pca_knn", "pca_knn_refit"]].corr("spearman").iloc[0, 1], 3))
    print(t.groupby("specimen").flag.agg(["size", "mean"]))


if __name__ == "__main__":
    main(*sys.argv[1:7])
