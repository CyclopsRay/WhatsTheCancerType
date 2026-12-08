import configparser,os,json,sys,hashlib,urllib.request
API="https://repo-prod.prod.sagebase.org/repo/v1"
cp=configparser.ConfigParser(); cp.read(os.path.expanduser("~/.synapseConfig"))
tok=cp.get("authentication","authtoken").strip()
def get(p,raw=False):
    q=urllib.request.Request(API+p); q.add_header("Authorization","Bearer "+tok)
    with urllib.request.urlopen(q,timeout=60) as r: b=r.read()
    return b.decode() if raw else json.loads(b)
out=sys.argv[1]
ids=sys.argv[2:]
if ids and ids[0].startswith("@"): ids=open(ids[0][1:]).read().split()   # @file: one synID per line
def md5(p):
    h=hashlib.md5()
    with open(p,"rb") as f:
        while (c:=f.read(1<<20)): h.update(c)
    return h.hexdigest()
for sid in ids:
  try:
    e=get(f"/entity/{sid}"); fh=get(f"/entity/{sid}/filehandles")["list"][0]
    dst=os.path.join(out,e["name"])
    if os.path.exists(dst) and md5(dst)==fh.get("contentMd5"):
        print(sid,e["name"],"v"+str(e.get("versionNumber")),os.path.getsize(dst),"already present, md5 ok",flush=True); continue
    url=get(f"/entity/{sid}/file?redirect=false",raw=True).strip()
    h=hashlib.md5()
    with urllib.request.urlopen(url,timeout=600) as r, open(dst+".part","wb") as f:
        while (c:=r.read(1<<20)): f.write(c); h.update(c)
    ok=h.hexdigest()==fh.get("contentMd5")
    os.replace(dst+".part",dst) if ok else None
    print(sid,e["name"],"v"+str(e.get("versionNumber")),os.path.getsize(dst if ok else dst+".part"),"md5 ok" if ok else "MD5 MISMATCH",flush=True)
  except Exception as x:
    print(sid,"FAILED",type(x).__name__,str(x)[:200],flush=True)
