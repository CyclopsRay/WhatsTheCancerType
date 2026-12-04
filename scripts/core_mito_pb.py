"""Mito sensitivity input: DIS specimen pseudobulk rebuilt without cells above a mito cut.

Reads raw/X with h5py (functions from build_pseudobulk.py) and the per-cell pct_mito already in
derived/pseudobulk/DIS_cells.tsv.gz (same row order as the H5AD). Writes to OUT_DIR:
DIS_pb_specimen.npz, DIS_pb_specimen_rows.tsv, DIS_specimen_ncells.tsv.

Usage: python core_mito_pb.py DATA_DIR PB_DIR OUT_DIR CUT_PCT
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_pseudobulk import read_raw, group_sum, OBJECTS  # noqa: E402


def main(data_dir, pb_dir, out_dir, cut):
    data_dir, pb_dir, out_dir = Path(data_dir), Path(pb_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cells = pd.read_csv(pb_dir / "DIS_cells.tsv.gz", sep="\t",
                        usecols=["HTAN Specimen ID", "route", "pct_mito"])
    with h5py.File(data_dir / OBJECTS["DIS"], "r") as h:
        X = read_raw(h)
    assert X.shape[0] == len(cells)
    keep = (cells.pct_mito <= cut).to_numpy()
    pb, keys = group_sum(X[keep], cells["HTAN Specimen ID"].to_numpy()[keep])
    sp.save_npz(out_dir / "DIS_pb_specimen.npz", pb)
    pd.Series(keys, name="specimen").to_csv(out_dir / "DIS_pb_specimen_rows.tsv", sep="\t", index=False)
    n = cells.assign(kept=keep).groupby("HTAN Specimen ID").agg(
        n_cells=("kept", "size"), n_cells_kept=("kept", "sum"), route=("route", "first"))
    n.to_csv(out_dir / "DIS_specimen_ncells.tsv", sep="\t")
    print("cut", cut, "cells kept", int(keep.sum()), "of", len(keep), flush=True)
    print(n.assign(frac=1 - n.n_cells_kept / n.n_cells).groupby("route").frac.describe().round(3), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]))
