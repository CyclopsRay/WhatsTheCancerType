"""Probe Synapse entities without downloading: name, size, md5, download-URL availability, hold flag.
Usage: python synapse_probe.py @ids.txt > out.tsv   (token from ~/.synapseConfig; never on argv)"""
import configparser, os, json, sys, urllib.request, urllib.error
API = "https://repo-prod.prod.sagebase.org/repo/v1"
cp = configparser.ConfigParser(); cp.read(os.path.expanduser("~/.synapseConfig"))
tok = cp.get("authentication", "authtoken").strip()
def get(p, raw=False):
    q = urllib.request.Request(API + p); q.add_header("Authorization", "Bearer " + tok)
    with urllib.request.urlopen(q, timeout=60) as r: b = r.read()
    return b.decode() if raw else json.loads(b)
ids = sys.argv[1:]
if ids and ids[0].startswith("@"): ids = open(ids[0][1:]).read().split()
print("synid\tname\tbytes\tmd5\turl_ok\thold")
for s in ids:
    try:
        e = get(f"/entity/{s}"); fh = get(f"/entity/{s}/filehandles")["list"][0]
        try: get(f"/entity/{s}/file?redirect=false", raw=True); ok = "yes"
        except urllib.error.HTTPError as x: ok = f"HTTP{x.code}"
        try: hold = "htan-governance-hold" in json.dumps(get(f"/entity/{s}/wiki"))
        except urllib.error.HTTPError: hold = False
        print(s, e["name"], fh.get("contentSize"), fh.get("contentMd5"), ok, hold, sep="\t", flush=True)
    except Exception as x:
        print(s, "FAILED", type(x).__name__, str(x)[:120], "", "", sep="\t", flush=True)
