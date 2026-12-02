from dense import T,ROOT,read
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
import json,shutil
from pathlib import Path

ids=sorted(set(read(T/"summary.tsv").lead))
def fetch(snp):
    dest=T/f"vep_{snp}.json"
    if dest.exists():return
    snapshot=Path(__file__).resolve().parents[1]/"reference_records"/"ensembl"/dest.name
    if snapshot.is_file():
        shutil.copyfile(snapshot,dest)
        return
    url=f"https://grch37.rest.ensembl.org/vep/human/id/{snp}?regulatory=1;canonical=1;content-type=application/json"
    req=Request(url,headers={"Accept":"application/json","User-Agent":"Research-coloc-annotation"})
    with urlopen(req,timeout=25) as res: data=json.load(res)
    assert isinstance(data,list) and data and data[0]["id"]==snp
    dest.write_text(json.dumps(data),encoding="utf8")
if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(fetch,ids))
