"""Detect arm: shared loaders that put every saved per-cell score table on one cell index.

All upstream scripts (polyp_anomaly.py, polyp_recon.py, polyp_query.py) score the cells of a
held-out person in load_object order, i.e. the object's cell table (derived/pseudobulk) restricted
to normal / conventional / serrated. `row` below is the position in that restricted table, so
total counts, labels and scores from different runs join on (object, row).

The query runs save only the scored half of each person's healthy cells (`eval`) plus the polyp
cells. The calibration half (`calib`, used to fit the person's query embedding) is not saved, but
it was drawn from one seeded numpy Generator whose draws depend only on cell counts, so it is
reproduced exactly here from the cell table (checked against the saved rows: 44 / 44 person-runs
in both modes).
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROUTES = ["normal", "conventional", "serrated"]
NEW_STATE = {"conventional": "ASC", "serrated": "SSC"}
MIN_NORMAL, MIN_POLYP, SEED = 100, 50, 0


def cell_table(derived, obj):
    c = pd.read_csv(Path(derived) / "pseudobulk" / f"{obj}_cells.tsv.gz", sep="\t",
                    usecols=["HTAN Specimen ID", "donor_id", "route", "Cell_Type", "total_counts"])
    c = c[c.route.isin(ROUTES)].reset_index(drop=True)
    c["object"], c["row"] = obj, np.arange(len(c))
    return c


def eligible(obs):
    counts = obs.groupby(["donor_id", "route"]).size().unstack(fill_value=0)
    return [d for d, r in counts.iterrows() if r.get("normal", 0) >= MIN_NORMAL
            and max(r.get("conventional", 0), r.get("serrated", 0)) >= MIN_POLYP]


def _attach_by_person(tab, obs):
    """Rows for a table holding all cells of each eligible person, people in eligible() order."""
    rows = []
    for p in tab.donor_id.unique():
        rows.append(np.where((obs.donor_id == p).to_numpy())[0])
    rows = np.concatenate(rows)
    assert len(rows) == len(tab), "row count differs from the cell table"
    o = obs.iloc[rows]
    assert (o.Cell_Type.to_numpy() == tab.Cell_Type.to_numpy()).all()
    assert (o.donor_id.to_numpy() == tab.donor_id.to_numpy()).all()
    out = tab.copy()
    out["row"] = rows
    out["total_counts"] = o.total_counts.to_numpy()
    return out


def load_recon(derived, kind, obs_by_obj):
    tabs = []
    for obj, obs in obs_by_obj.items():
        t = pd.read_csv(Path(derived) / "anomaly" / f"recon_cells_{obj}_{kind}.tsv.gz", sep="\t")
        tc = t.pop("total_counts") if "total_counts" in t else None
        t = _attach_by_person(t, obs)
        if tc is not None:
            assert np.allclose(tc.to_numpy(), t.total_counts.to_numpy()), "total_counts mismatch"
        t["setting"] = "lopo"
        tabs.append(t)
    return pd.concat(tabs, ignore_index=True)


def load_anomaly(derived, obs_by_obj):
    tabs = []
    for obj, obs in obs_by_obj.items():
        t = pd.read_csv(Path(derived) / "anomaly" / f"anomaly_cells_{obj}.tsv.gz", sep="\t")
        t = _attach_by_person(t, obs)
        t["setting"] = "lopo"
        tabs.append(t)
    return pd.concat(tabs, ignore_index=True)


def query_split(obs_by_obj, mode):
    """Reproduce polyp_query.py's rng: {(setting, donor): (eval_rows, calib_rows)} in object rows."""
    rng = np.random.default_rng(SEED)
    maxtr = {"healthy": 30000, "all": 60000}[mode]
    out = {}

    def person(obs, p, setting):
        te = np.where((obs.donor_id == p).to_numpy())[0]
        hix = np.where(obs.route.to_numpy()[te] == "normal")[0]
        calib = np.sort(rng.choice(hix, len(hix) // 2, replace=False))
        ev = np.setdiff1d(np.arange(len(te)), calib)
        out[(setting, p)] = (te[ev], te[calib])

    for obj in ["DIS", "VAL"]:
        obs = obs_by_obj[obj]
        for p in eligible(obs):
            pool = np.where((obs.donor_id != p).to_numpy())[0]
            tr = pool[obs.route.to_numpy()[pool] == "normal"] if mode == "healthy" else pool
            if len(tr) > maxtr:
                rng.choice(tr, maxtr, replace=False)
            rng.choice(len(pool), min(30000, len(pool)), replace=False)  # pick_hvg subsample
            person(obs, p, "lopo")
    od, ov = obs_by_obj["DIS"], obs_by_obj["VAL"]
    tr = np.arange(len(od)) if mode == "all" else np.where(od.route.to_numpy() == "normal")[0]
    if len(tr) > maxtr:
        rng.choice(tr, maxtr, replace=False)
    rng.choice(len(od), min(30000, len(od)), replace=False)
    for p in eligible(ov):
        person(ov, p, "transfer")
    return out


def load_query(derived, mode, obs_by_obj):
    t = pd.read_csv(Path(derived) / "query" / f"query_cells_{mode}.tsv.gz", sep="\t")
    split = query_split(obs_by_obj, mode)
    rows = np.empty(len(t), dtype=int)
    for (setting, p), idx in t.groupby(["setting", "donor_id"], sort=False).groups.items():
        ev, _ = split[(setting, p)]
        assert len(ev) == len(idx)
        rows[np.asarray(idx)] = ev
    t["row"] = rows
    tc = []
    for obj, g in t.groupby("object", sort=False):
        o = obs_by_obj[obj].iloc[g.row.to_numpy()]
        assert (o.Cell_Type.to_numpy() == g.Cell_Type.to_numpy()).all()
        tc.append(pd.Series(o.total_counts.to_numpy(), index=g.index))
    t["total_counts"] = pd.concat(tc).reindex(t.index)
    return t, split


def load_supervised(derived, obs_by_obj, test=False):
    f = Path(derived) / "detect" / f"supervised_cells{'_test' if test else ''}.tsv.gz"
    if not f.exists():
        return None
    t = pd.read_csv(f, sep="\t")
    parts = []
    for obj, g in t.groupby("object", sort=False):
        o = obs_by_obj[obj].iloc[g.row.to_numpy()]
        assert (o.Cell_Type.to_numpy() == g.Cell_Type.to_numpy()).all()
        g = g.copy()
        g["total_counts"] = o.total_counts.to_numpy()
        parts.append(g)
    return pd.concat(parts, ignore_index=True)
