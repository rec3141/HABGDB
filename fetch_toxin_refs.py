#!/usr/bin/env python3
"""Snapshot the toxin-side reference databases into data/.

  data/mibig_4.0_hab.json      Every MIBiG 4.0 record whose compound list
                               matches a HAB toxin group in toxin_tiers.py
                               (full records, all statuses incl. retired).
  data/toxgdb_inventory.json   TOXGDB's hab_inventory.json (per-reference
                               BGC tier counts), from github.com/rec3141/TOXGDB.
  data/toxin_refs_fetch_log.json

Run it to refresh the snapshot, then re-run toxin_tiers.py.
"""
import argparse
import hashlib
import io
import json
import os
import sys
import tarfile
import time
import urllib.request

import toxin_tiers as tt

USER_AGENT = "HABGDB-fetch/1.0 (https://github.com/rec3141/HABGDB)"
MIBIG_VERSION = "4.0"
MIBIG_URL = f"https://dl.secondarymetabolites.org/mibig/mibig_json_{MIBIG_VERSION}.tar.gz"
TOXGDB_URL = "https://raw.githubusercontent.com/rec3141/TOXGDB/main/hab_inventory.json"


def http(url, timeout=300):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__) or ".", "data"))
    args = ap.parse_args()
    log = {"fetched_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "files": {}}

    print(f"[fetch] MIBiG {MIBIG_VERSION}", file=sys.stderr)
    raw = http(MIBIG_URL)
    kept, n = [], 0
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as tf:
        for m in tf:
            if not (m.isfile() and m.name.endswith(".json")):
                continue
            n += 1
            rec = json.load(tf.extractfile(m))
            if tt.mibig_groups(rec):
                kept.append(rec)
    kept.sort(key=lambda r: r["accession"])
    with open(os.path.join(args.outdir, "mibig_4.0_hab.json"), "w") as f:
        json.dump(kept, f, indent=1)
    log["files"]["mibig_4.0_hab.json"] = {
        "url": MIBIG_URL, "sha256_tarball": hashlib.sha256(raw).hexdigest(),
        "records_scanned": n, "records_kept": len(kept),
        "accessions": [r["accession"] for r in kept]}

    print("[fetch] TOXGDB inventory", file=sys.stderr)
    raw = http(TOXGDB_URL)
    json.loads(raw)
    with open(os.path.join(args.outdir, "toxgdb_inventory.json"), "wb") as f:
        f.write(raw)
    log["files"]["toxgdb_inventory.json"] = {
        "url": TOXGDB_URL, "sha256": hashlib.sha256(raw).hexdigest()}

    with open(os.path.join(args.outdir, "toxin_refs_fetch_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(f"[fetch] MIBiG {len(kept)}/{n} records kept; TOXGDB inventory saved",
          file=sys.stderr)


if __name__ == "__main__":
    main()
