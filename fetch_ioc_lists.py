#!/usr/bin/env python3
"""Snapshot the IOC-UNESCO harmful-microalgae lists into data/.

A Python port of the three retrievals in SHARK4R's "Retrieve HAB Data From
IOC-UNESCO Databases" vignette
(https://sharksmhi.github.io/SHARK4R/articles/retrieve_hab_data.html),
following SHARK4R's R/hab_api_functions.R so the same endpoints, form fields
and filters are used:

  get_hab_list()                             -> data/ioc_hab_taxlist.tsv
      IOC-UNESCO Taxonomic Reference List of Harmful Microalgae
      (Lundholm et al. 2009 onwards, doi:10.14284/362): POST the
      marinespecies.org/hab export form with every column switched on.
      The file is stored verbatim (all ranks, accepted and unaccepted
      names); the species_only filter is applied downstream.

  get_hab_list(harmful_non_toxic_only=TRUE)  -> data/ioc_harmful_nontoxic.tsv
      Zingone & Escalera (2025) non-toxigenic animal-killing microalgae:
      the WoRMS advanced search on the "Harmful effects and toxins" note,
      first AphiaID of each result, then WoRMS REST AphiaRecordsByAphiaIDs.

  get_toxin_list()                           -> data/ioc_toxins.json.gz
      IOC-UNESCO Toxins database API (https://toxins.hais.ioc-unesco.org/).

  (not in SHARK4R)                           -> data/ioc_hab_note_producers.tsv
      The same WoRMS note search SHARK4R uses for the non-toxic list, run
      once per toxin search term in toxin_tiers.TOXIN_GROUPS: every taxon
      whose IOC "Harmful effects and toxins" note mentions the toxin.

Also writes data/ioc_fetch_log.json (URLs, timestamps, row counts, SHA-256).
Run it to refresh the vendored snapshot, then re-run habgdb_inventory.py.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

USER_AGENT = "HABGDB-fetch/1.0 (https://github.com/rec3141/HABGDB)"

HAB_EXPORT_URL = "https://www.marinespecies.org/hab/aphia.php?p=export&what=taxlist"
HAB_EXPORT_FORM = {
    "output_type": "txt", "id": "1", "dn": "1", "auth": "1", "tu_fossil": "1",
    "RankName": "1", "status_name": "1", "qualitystatus_name": "1",
    "modified": "1", "lsid": "1", "tu_parent": "1", "tu_sp": "1",
    "citation": "1", "Classification": "1", "Environment": "1",
    "Accepted_taxon": "1",
}
NONTOXIC_SEARCH_URL = (
    "https://www.marinespecies.org/aphia.php?p=taxlist"
    "&nType=Harmful+effects+and+toxins&nComp=contains"
    "&nName=Non-toxigenic+marine+microalgal+species&rSkips=0&adv=1"
)
WORMS_RECORDS_URL = "https://www.marinespecies.org/rest/AphiaRecordsByAphiaIDs"
TOXINS_URL = "https://toxins.hais.ioc-unesco.org/api/toxins/"
NOTE_SEARCH_URL = (
    "https://www.marinespecies.org/aphia.php?p=taxlist"
    "&nType=Harmful+effects+and+toxins&nComp=contains&nName={term}&rSkips=0&adv=1"
)

# WoRMS REST field -> column name used by the HAB export (SHARK4R's mapping).
WORMS_COLS = [
    ("AphiaID", "AphiaID"), ("scientificname", "ScientificName"),
    ("authority", "Authority"), ("valid_AphiaID", "AphiaID_accepted"),
    ("valid_name", "ScientificName_accepted"),
    ("valid_authority", "Authority_accepted"), ("isExtinct", "Fossil"),
    ("kingdom", "Kingdom"), ("phylum", "Phylum"), ("class", "Class"),
    ("order", "Order"), ("family", "Family"), ("rank", "taxonRank"),
    ("genus", "Genus"), ("isMarine", "Marine"), ("isBrackish", "Brackish"),
    ("isFreshwater", "Fresh"), ("isTerrestrial", "Terrestrial"),
    ("status", "taxonomicStatus"), ("unacceptreason", "Unacceptreason"),
    ("modified", "DateLastModified"), ("lsid", "LSID"),
    ("parentNameUsageID", "Parent AphiaID"), ("citation", "Citation"),
]


def http(url, data=None, timeout=300):
    body = urllib.parse.urlencode(data).encode() if data else None
    req = urllib.request.Request(url, data=body, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def fetch_hab_list():
    raw = http(HAB_EXPORT_URL, HAB_EXPORT_FORM)
    text = raw.decode("utf-8").replace("\r\n", "\n")
    header = text.split("\n", 1)[0].split("\t")
    for col in ("AphiaID", "ScientificName_accepted", "AphiaID_accepted", "Species"):
        if col not in header:
            sys.exit(f"HAB export is missing column {col!r}; the form may have changed")
    return text


def note_search(url):
    """AphiaID and displayed name of each hit of a WoRMS note search."""
    html = http(url).decode("utf-8", "replace")
    hits = []
    for block in re.findall(r'<li class="list-group-item">.*?</li>', html, re.S):
        m = re.search(r"aphia\.php\?p=taxdetails&id=(\d+)", block)
        if m:
            name = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", block)).strip()
            hits.append((int(m.group(1)), name))
    return hits


def fetch_note_producers():
    import toxin_tiers
    lines = ["toxin_group\tsearch_term\tAphiaID\tdisplay_name"]
    for group, spec in toxin_tiers.TOXIN_GROUPS.items():
        for term in spec.get("notes") or []:
            time.sleep(5)
            hits = note_search(NOTE_SEARCH_URL.format(term=urllib.parse.quote_plus(term)))
            print(f"[fetch]   {group} / {term}: {len(hits)}", file=sys.stderr)
            for aid, name in hits:
                lines.append(f"{group}\t{term}\t{aid}\t{name}")
    return "\n".join(lines) + "\n"


def fetch_nontoxic():
    ids = [aid for aid, _ in note_search(NONTOXIC_SEARCH_URL)]
    if not ids:
        sys.exit("WoRMS non-toxigenic search returned no records; "
                 "the search parameters may have changed")
    records = []
    for i in range(0, len(ids), 50):
        q = "&".join(f"aphiaids[]={a}" for a in ids[i:i + 50])
        records += json.loads(http(f"{WORMS_RECORDS_URL}?{q}&marine_only=false"))
        time.sleep(1)
    lines = ["\t".join(c for _, c in WORMS_COLS)]
    for r in records:
        vals = []
        for k, _ in WORMS_COLS:
            v = r.get(k)
            vals.append("" if v is None else str(v).replace("\t", " ").replace("\n", " "))
        lines.append("\t".join(vals))
    return "\n".join(lines) + "\n", len(ids)


def fetch_toxins():
    raw = http(TOXINS_URL)
    d = json.loads(raw)  # a truncated download fails here rather than being vendored
    if not d.get("toxins"):
        sys.exit("toxin API returned no toxins")
    if d.get("count") is not None and d["count"] != len(d["toxins"]):
        sys.exit(f"toxin API count {d['count']} != {len(d['toxins'])} records")
    return raw, len(d["toxins"])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__) or ".", "data"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    log = {"fetched_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "method": "Python port of SHARK4R R/hab_api_functions.R "
                     "(get_hab_list, get_toxin_list)",
           "files": {}}

    print("[fetch] IOC-UNESCO HAB taxlist", file=sys.stderr)
    hab = fetch_hab_list()
    p = os.path.join(args.outdir, "ioc_hab_taxlist.tsv")
    open(p, "w", encoding="utf-8").write(hab)
    log["files"]["ioc_hab_taxlist.tsv"] = {
        "url": HAB_EXPORT_URL, "method": "POST export form (all columns)",
        "rows": hab.count("\n") - 1, "sha256": sha256(hab.encode())}
    time.sleep(5)  # SHARK4R rate-limits marinespecies.org to one call per 5 s

    print("[fetch] harmful non-toxic list (WoRMS)", file=sys.stderr)
    nt, n_ids = fetch_nontoxic()
    p = os.path.join(args.outdir, "ioc_harmful_nontoxic.tsv")
    open(p, "w", encoding="utf-8").write(nt)
    log["files"]["ioc_harmful_nontoxic.tsv"] = {
        "url": NONTOXIC_SEARCH_URL, "records_url": WORMS_RECORDS_URL,
        "search_hits": n_ids, "rows": nt.count("\n") - 1,
        "sha256": sha256(nt.encode())}

    print("[fetch] IOC HAB list toxin notes (WoRMS)", file=sys.stderr)
    notes = fetch_note_producers()
    p = os.path.join(args.outdir, "ioc_hab_note_producers.tsv")
    open(p, "w", encoding="utf-8").write(notes)
    log["files"]["ioc_hab_note_producers.tsv"] = {
        "url": NOTE_SEARCH_URL, "rows": notes.count("\n") - 1,
        "sha256": sha256(notes.encode())}

    print("[fetch] IOC-UNESCO toxins", file=sys.stderr)
    raw, n = fetch_toxins()
    p = os.path.join(args.outdir, "ioc_toxins.json.gz")
    with gzip.GzipFile(p, "wb", mtime=0) as f:
        f.write(raw)
    log["files"]["ioc_toxins.json.gz"] = {
        "url": TOXINS_URL, "toxins": n, "sha256_uncompressed": sha256(raw)}

    with open(os.path.join(args.outdir, "ioc_fetch_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    for k, v in log["files"].items():
        print(f"[fetch] {k}: {v.get('rows', v.get('toxins'))}", file=sys.stderr)


if __name__ == "__main__":
    main()
