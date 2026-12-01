"""Complete missing FSSC weekly data and independently verify the full ledger."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

from astropy.io import fits

from acquire_lat_weeks import ARCHIVE,objects


def inspect(path,kind):
    ext="EVENTS" if kind=="photon" else "SC_DATA"
    with fits.open(path,memmap=True) as h:
        if ext not in h or h[ext].header["NAXIS2"]==0:
            raise ValueError(f"Missing usable {ext} in {path}")
        end=h.fileinfo(len(h)-1)
        if end["datLoc"]+end["datSpan"]!=path.stat().st_size:
            raise ValueError(f"Truncated or trailing archive data in {path}")
    with path.open("rb") as f:
        return {"bytes":path.stat().st_size,"sha256":hashlib.file_digest(f,"sha256").hexdigest()}


def acquire(raw,entry,previous):
    week,kind,filename=entry
    endpoint=f"{ARCHIVE}/{kind}/{filename}"
    file=raw/filename
    if not file.exists():
        partial=file.with_suffix(".cycle3-part")
        # A query string bypasses stale gateway objects on repeated
        # official archive URLs; it does not change the release version.
        tried=[]
        resume=partial.exists()
        for url in (endpoint+"?download=1",endpoint,endpoint+"?source=fssc"):
            cmd=["curl","-fLsS","--connect-timeout","20","--max-time","1500",
                 "--speed-time","120","--speed-limit","16384"]
            if resume:
                cmd.extend(["--continue-at","-"])
            cmd.extend(["--output",str(partial),url])
            outcome=subprocess.run(cmd,check=False)
            if outcome.returncode==0:
                try:
                    inspect(partial,kind)
                except (OSError,ValueError):
                    resume=False
                else:
                    partial.replace(file)
                    break
            else:
                resume=partial.exists() and outcome.returncode not in (33,36)
            tried.append(outcome.returncode)
        else:
            return {"week":week,"kind":kind,"file":filename,"url":endpoint,"failed_status":tried}
    result=inspect(file,kind)
    if filename in previous and result["sha256"]!=previous[filename]["sha256"]:
        raise ValueError(f"Archive bytes changed for {filename}")
    return {"week":week,"kind":kind,"file":filename,"url":endpoint,**result}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,required=True)
    p.add_argument("--first",type=int,default=114)
    p.add_argument("--last",type=int,default=269)
    p.add_argument("--workers",type=int,default=5)
    a=p.parse_args()
    if a.first>a.last or a.workers<1:
        p.error("Expected ordered weeks and positive worker count")
    a.raw.mkdir(exist_ok=True,parents=True)
    ledger=a.raw/f"lat_weeks_{a.first:03d}_{a.last:03d}.json"
    previous={x["file"]:x for x in json.loads(ledger.read_text()) if "sha256" in x} if ledger.exists() else {}
    entries=list(objects(a.first,a.last))
    # Prioritize missing members so weekly Fermitools reduction proceeds
    # while the separate pass rehashes existing archive members.
    entries.sort(key=lambda item:(a.raw/item[2]).is_file())
    with ThreadPoolExecutor(max_workers=a.workers) as workers:
        records=list(workers.map(lambda entry:acquire(a.raw,entry,previous),entries))
    rows=sorted(records,key=lambda row:(row["week"],row["kind"]))
    staged=ledger.with_suffix(".verified-tmp")
    staged.write_text(json.dumps(rows,indent=2)+"\n")
    staged.replace(ledger)
    failed=[r["file"] for r in rows if "failed_status" in r]
    print(f"Verified {len(rows)-len(failed)}/{len(rows)} weekly archive files",flush=True)
    if failed:
        raise SystemExit("Unacquired members: "+", ".join(failed))


if __name__=="__main__":
    main()
