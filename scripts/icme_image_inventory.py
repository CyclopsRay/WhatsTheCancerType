"""Inventory HTA11 image files (H&E, MxIF, Visium auxiliary) in the HTAN portal manifest.
Usage: python icme_image_inventory.py PORTAL_JSON OUT_TSV   (needs ~16 GB: run under srun)"""
import json, sys, csv
d = json.load(open(sys.argv[1]))
rows = [f for f in d["files"] if f.get("atlasid") == "HTA11"
        and (f.get("Component","").startswith("Imaging") or "Auxiliary" in f.get("Component",""))]
print(len(rows), "rows; keys of first:", sorted(rows[0].keys()))
keys = ["Component","Filename","FileFormat","assayName","ImagingAssayType","synapseId","downloadSource",
        "level","biospecimenIds","demographicsIds","DataFileID","Imaging Assay Type","viewers"]
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(keys + ["other"])
    for f in rows:
        oth = {k: v for k, v in f.items() if k not in keys and isinstance(v,(str,int,float)) and len(str(v)) < 200}
        w.writerow([json.dumps(f.get(k)) if isinstance(f.get(k),(list,dict)) else f.get(k,"") for k in keys] + [json.dumps(oth)])
