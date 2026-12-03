#!/usr/bin/env python3
"""Snapshot the toxin-side reference databases into data/.

  data/mibig_4.0_hab.json      Every MIBiG 4.0 record whose compound list
                               matches a HAB toxin group in toxin_tiers.py
                               (full records, all statuses incl. retired).
  data/toxgdb_inventory.json   TOXGDB's hab_inventory.json (per-reference
                               BGC tier counts), from github.com/rec3141/TOXGDB.
  data/haedat_syndromes.json   HAEDAT's live syndrome vocabulary and event
                               counts, scraped from its Browse Events filter
                               panel. The IOC Toxins database stores HAEDAT
                               eventSearch.php URLs, which 404 since HAEDAT
                               moved to /browse-events/, so toxin_tiers.py
                               builds its links from this instead.
  data/toxin_refs_fetch_log.json

Run it to refresh the snapshot, then re-run toxin_tiers.py.
"""
import argparse
import hashlib
import io
import json
import html
import os
import re
import sys
import tarfile
import time
import urllib.request

import toxin_tiers as tt

USER_AGENT = "HABGDB-fetch/1.0 (https://github.com/rec3141/HABGDB)"
MIBIG_VERSION = "4.0"
MIBIG_URL = f"https://dl.secondarymetabolites.org/mibig/mibig_json_{MIBIG_VERSION}.tar.gz"
TOXGDB_URL = "https://raw.githubusercontent.com/rec3141/TOXGDB/main/hab_inventory.json"
HAEDAT_BROWSE_URL = "https://haedat.iode.org/browse-events/"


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

    print("[fetch] HAEDAT syndrome vocabulary", file=sys.stderr)
    page = http(HAEDAT_BROWSE_URL).decode("utf-8", "replace")
    syndromes = []
    for m in re.finditer(r'<a href="\?syndrome=(\d+)"[^>]*>(.*?)</a>', page, re.S):
        text = [t for t in (x.strip() for x in
                            re.split(r"<[^>]+>", html.unescape(m.group(2)))) if t]
        label = text[0] if text else ""
        count = next((int(x.replace(",", "")) for x in text[1:]
                      if x.replace(",", "").isdigit()), None)
        if label and not any(s["id"] == int(m.group(1)) for s in syndromes):
            syndromes.append({"id": int(m.group(1)), "label": label, "events": count})
    if len(syndromes) < 5:
        sys.exit(f"parsed only {len(syndromes)} HAEDAT syndromes; the filter panel changed")
    syndromes.sort(key=lambda s: s["id"])
    with open(os.path.join(args.outdir, "haedat_syndromes.json"), "w") as f:
        json.dump({"source": HAEDAT_BROWSE_URL, "syndromes": syndromes}, f, indent=1)
    log["files"]["haedat_syndromes.json"] = {
        "url": HAEDAT_BROWSE_URL, "syndromes": len(syndromes),
        "total_events": sum(s["events"] or 0 for s in syndromes)}

    with open(os.path.join(args.outdir, "toxin_refs_fetch_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(f"[fetch] MIBiG {len(kept)}/{n} records kept; TOXGDB inventory saved; "
          f"{len(syndromes)} HAEDAT syndromes", file=sys.stderr)


if __name__ == "__main__":
    main()
