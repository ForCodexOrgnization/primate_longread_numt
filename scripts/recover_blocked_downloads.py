#!/usr/bin/env python3
"""One-time, opt-in recovery of legacy blocked ENA downloads.

Requires STOP marker and a free controller lock. Dry-run by default.
Only revives HTTP 403 and metadata exit 78 failures. Checksum/gzip errors
(exit 76) remain blocked for forensic review.
"""
import argparse
import fcntl
import json
import os
import shutil
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


def recover(state, apply=False):
    counts=Counter()
    for key, info in state.get("jobs", {}).items():
        if not key.startswith("align:"):
            continue
        status=info.get("status")
        err=info.get("last_error", "")
        code=info.get("last_exit_code")
        if status=="BLOCKED_REMOTE_403":
            reason="remote_403"
        elif status=="BLOCKED_FAILURE" and (code==78 or err=="FAILED:78"):
            reason="metadata_78"
        else:
            continue
        counts[reason]+=1
        print(f"{key}: {status} -> PENDING ({reason})")
        if apply:
            info["status"]="PENDING"
            info["attempts"]=0  # New retry budget after replacing broken policy
            info.pop("jobid",None)
            info.pop("next_retry_time",None)
            info["recovered_from"]=status
            info["recovered_utc"]=datetime.now(timezone.utc).isoformat()
            info["last_error"]="RECOVERED_AFTER_ENA_RETRY_FIX"
    return counts


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--state-dir",default="data/cohort_manager")
    ap.add_argument("--apply",action="store_true")
    args=ap.parse_args()
    root=Path(args.state_dir)
    if not (root/"STOP").exists():
        ap.error("STOP marker required: stop controller and workers first")
    with (root/"controller.lock").open("a") as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            ap.error("cohort manager still running; cannot modify state")
        path=root/"state.json"
        state=json.loads(path.read_text())
        counts=recover(state,apply=args.apply)
        print("Recovery candidates:",dict(counts))
        if args.apply and counts:
            stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            backup=root/f"state.before_ena_recovery_{stamp}.json"
            shutil.copy2(path,backup)
            print("Backup:",backup)
            temp=root/"state.recovery.tmp"
            try:
                with temp.open("w") as fh:
                    json.dump(state,fh,indent=2,sort_keys=True)
                    fh.write("\n")
                    fh.flush()
                    os.fsync(fh.fileno())
                os.replace(temp,path)
            finally:
                if temp.exists():
                    temp.unlink()
            print("Updated:",path)
        elif not args.apply:
            print("DRY RUN: use --apply only after confirming all project workers stopped")


if __name__=="__main__":
    main()
