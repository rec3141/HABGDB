#!/usr/bin/env python3
"""IOC-UNESCO harmful microalgae → NCBI → tiered genome inventory.

Reads the vendored IOC-UNESCO snapshots in data/ (written by
fetch_ioc_lists.py, a Python port of SHARK4R's get_hab_list() and
get_toxin_list()), builds one row per accepted species, attaches the toxins
the IOC-UNESCO Toxins database attributes to each species, resolves every
species to an NCBI Taxonomy name and classifies it into the Tier A–E ladder
shared with AISGDB and SARGDB (genomic_inventory.py).

Species list:
  * "Toxic": IOC-UNESCO Taxonomic Reference List of Harmful Microalgae,
    rows with a Species epithet (SHARK4R's species_only = TRUE), collapsed
    onto AphiaID_accepted. Unaccepted names on the list become synonyms.
  * "Harmful non-toxic": Zingone & Escalera (2025) non-toxigenic
    animal-killing species, collapsed the same way. The two lists are meant
    to be mutually exclusive; a species on both is kept as "Toxic".

NCBI name resolution: the IOC accepted name is tried first, then each IOC
synonym, against NCBI Datasets v2 taxonomy (which itself follows NCBI
synonyms, e.g. Anabaena flos-aquae → Dolichospermum flos-aquae). Only hits
at species rank or below are accepted; a species that resolves only to a
genus or not at all is classified under its IOC name and will usually land
in Tier E. The resolved name and how it was found are kept in the outputs.

Writes:
    habgdb_inventory.{tsv,json,html}  one row per species, tiered
    habgdb_toxins.tsv                 one row per IOC toxin with its
                                      producer species and TOXGDB reference
"""
import argparse
import csv
import gzip
import json
import os
import re
import sys
import time
import urllib.parse
from collections import Counter, OrderedDict, defaultdict

import genomic_inventory as gi

HERE = os.path.dirname(os.path.abspath(__file__))

LIST_PRIORITY = ["Toxic", "Harmful non-toxic"]
LIST_COLORS = {"Toxic": "#be123c", "Harmful non-toxic": "#ca8a04"}

# IOC toxin_group → TOXGDB biosynthetic-gene-cluster reference
# (github.com/rec3141/TOXGDB, refs/<ref>/).
TOXGDB_REFS = {
    "Microcystin": "microcystin",
    "Nodularin": "nodularin",
    "Saxitoxin": "saxitoxin",
    "Cylindrospermopsin": "cylindrospermopsin",
    "Anatoxin": "anatoxin_a",
}

SPECIES_RANKS = {"SPECIES", "SUBSPECIES", "VARIETAS", "FORMA", "STRAIN",
                 "ISOLATE", "SEROTYPE", "FORMA_SPECIALIS"}

IOC_HAB_URL = "https://www.marinespecies.org/hab/"
IOC_TOXINS_URL = "https://toxins.hais.ioc-unesco.org/"
SHARK4R_URL = "https://sharksmhi.github.io/SHARK4R/articles/retrieve_hab_data.html"


# ---------------------------------------------------------------------------
# IOC lists
# ---------------------------------------------------------------------------

def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def accepted_resolver(rows):
    """Return resolve(aphia_id) → (accepted_aphia_id, accepted_name).

    AphiaID_accepted can point at a record that is itself unaccepted
    (Gessnerium catenellum → Gessnerium catenella → Alexandrium catenella),
    so the pointer is followed through the list to its end. IDs not on the
    list resolve to themselves with an empty name."""
    link = {}
    for r in rows:
        aid = (r.get("AphiaID") or "").strip()
        if aid:
            link[aid] = ((r.get("AphiaID_accepted") or aid).strip(),
                         (r.get("ScientificName_accepted") or r.get("ScientificName") or "").strip())

    def resolve(aid):
        if aid not in link:
            return aid, ""
        acc, name = link[aid]
        seen = {aid}
        while acc in link and acc not in seen:
            seen.add(acc)
            nxt, nxt_name = link[acc]
            if nxt == acc:
                break
            acc, name = nxt, nxt_name
        return acc, name
    return resolve


def collapse(rows, list_name, species_only=True):
    """Collapse IOC rows onto accepted AphiaIDs → OrderedDict[aphia] = record,
    following accepted-name chains (accepted_resolver)."""
    resolve = accepted_resolver(rows)
    out = OrderedDict()
    for r in rows:
        if species_only and "Species" in r and not (r.get("Species") or "").strip():
            continue
        if species_only and "Species" not in r and r.get("taxonRank") not in (
                "Species", "Subspecies", "Variety", "Forma"):
            continue
        aid = (r.get("AphiaID") or "").strip()
        if not aid:
            continue
        acc, acc_name = resolve(aid)
        if not acc or not acc_name:
            continue
        rec = out.setdefault(acc, {
            "aphia_id": acc, "ioc_name": acc_name,
            "ioc_authority": (r.get("Authority_accepted") or "").strip(),
            "list": list_name, "synonyms": [],
            "kingdom": "", "phylum": "", "class": "", "genus": "",
            "taxon_rank": "", "marine": "", "brackish": "", "fresh": "",
        })
        name = (r.get("ScientificName") or "").strip()
        is_accepted_row = (r.get("AphiaID") or "").strip() == acc
        if name and name != acc_name and name not in rec["synonyms"]:
            rec["synonyms"].append(name)
        if is_accepted_row and (r.get("Authority") or "").strip():
            rec["ioc_authority"] = r["Authority"].strip()
        # Prefer the accepted row's own classification; otherwise fill gaps.
        for k, col in (("kingdom", "Kingdom"), ("phylum", "Phylum"),
                       ("class", "Class"), ("genus", "Genus"),
                       ("taxon_rank", "taxonRank"), ("marine", "Marine"),
                       ("brackish", "Brackish"), ("fresh", "Fresh")):
            v = (r.get(col) or "").strip()
            if v and (is_accepted_row or not rec[k]):
                rec[k] = v
    return out


def load_species(datadir):
    toxic = collapse(read_tsv(os.path.join(datadir, "ioc_hab_taxlist.tsv")), "Toxic")
    nontoxic = collapse(read_tsv(os.path.join(datadir, "ioc_harmful_nontoxic.tsv")),
                        "Harmful non-toxic")
    both = [a for a in nontoxic if a in toxic]
    species = OrderedDict(toxic)
    for a, rec in nontoxic.items():
        if a not in species:
            species[a] = rec
    return species, both


def load_toxins(datadir):
    with gzip.open(os.path.join(datadir, "ioc_toxins.json.gz"), "rt",
                   encoding="utf-8") as fh:
        return json.load(fh)["toxins"]


def attach_toxins(species, toxins):
    """Link each toxin's algal_species (by accepted AphiaID) to the species
    table. Returns (toxin_rows, unmatched) where unmatched lists producer
    taxa that the toxin database names but the species list lacks."""
    by_aphia = defaultdict(list)
    toxin_rows = []
    unmatched = Counter()
    for t in toxins:
        producers = []
        for a in t.get("algal_species") or []:
            tx = a.get("taxon") or {}
            aid = str(tx.get("accepted_aphia_id") or tx.get("aphia_id") or "")
            name = tx.get("scientific_name") or ""
            producers.append((aid, name, tx.get("taxon_rank") or ""))
            if aid in species:
                by_aphia[aid].append(t)
            else:
                unmatched[(name, tx.get("taxon_rank") or "")] += 1
        group = t.get("toxin_group") or ""
        toxin_rows.append({
            "toxin_id": t.get("id"),
            "toxin_group": group,
            "recommended_name": t.get("recommended_name") or "",
            "recommended_acronym": t.get("recommended_acronym") or "",
            "cas_number": t.get("cas_number") or "",
            "formula": t.get("formula") or "",
            "exact_mono_isotopic_mass": t.get("exact_mono_isotopic_mass") or "",
            "inchi_key": t.get("inchi_key") or "",
            "haedat_identifier": t.get("haedat_identifier") or "",
            "human_toxic_syndrome": "; ".join(
                (s.get("name") if isinstance(s, dict) else str(s)) or ""
                for s in t.get("human_toxic_syndrome") or []),
            "producer_aphia_ids": ";".join(p[0] for p in producers),
            "producer_species": "; ".join(p[1] for p in producers),
            "producers_on_hab_list": ";".join(p[0] for p in producers if p[0] in species),
            "toxgdb_ref": TOXGDB_REFS.get(group, ""),
        })
    for aid, ts in by_aphia.items():
        groups = sorted({t.get("toxin_group") or "" for t in ts} - {""})
        species[aid]["toxin_groups"] = groups
        species[aid]["n_toxins"] = len(ts)
        species[aid]["toxin_names"] = sorted({t.get("recommended_name") or "" for t in ts} - {""})
        species[aid]["toxgdb_refs"] = sorted({TOXGDB_REFS[g] for g in groups if g in TOXGDB_REFS})
    return toxin_rows, unmatched


# ---------------------------------------------------------------------------
# NCBI name resolution
# ---------------------------------------------------------------------------

def ncbi_taxon(name):
    url = gi.NCBI_TAXONOMY_URL.format(taxon=urllib.parse.quote(name))
    try:
        d = gi.fetch_json(url)
    except Exception as e:
        return {"error": str(e)}
    for n in d.get("taxonomy_nodes") or []:
        t = n.get("taxonomy") or {}
        if t.get("tax_id"):
            return {"tax_id": int(t["tax_id"]),
                    "name": t.get("organism_name") or name,
                    "rank": (t.get("rank") or "").upper()}
    return {}


def resolve_ncbi(species, cache_path, delay_ms=350, refresh=False):
    cache = {}
    if os.path.exists(cache_path) and not refresh:
        with open(cache_path) as fh:
            cache = json.load(fh)
    n = len(species)
    for i, rec in enumerate(species.values(), 1):
        rec.update(ncbi_name="", ncbi_tax_id="", ncbi_rank="", ncbi_match="")
        for how, name in [("accepted", rec["ioc_name"])] + [
                ("synonym", s) for s in rec["synonyms"]]:
            # Datasets rejects 'var.'/'f.' in some names; try the cleaned
            # form next. Never strip down to a binomial here: that would
            # silently merge a variety into its species.
            for q in dict.fromkeys([name, re.sub(r"\s+(var\.|f\.|subsp\.)\s+", " ", name)]):
                if q not in cache or "error" in cache[q]:
                    cache[q] = ncbi_taxon(q)
                    time.sleep(delay_ms / 1000.0)
                hit = cache[q]
                if hit.get("tax_id") and hit.get("rank") in SPECIES_RANKS:
                    rec.update(ncbi_name=hit["name"], ncbi_tax_id=hit["tax_id"],
                               ncbi_rank=hit["rank"].lower(),
                               ncbi_match=how if q == name else f"{how} (rank word dropped)")
                    break
            if rec["ncbi_name"]:
                break
        if not rec["ncbi_name"]:
            rec["ncbi_match"] = "unresolved"
        if i % 50 == 0:
            with open(cache_path, "w") as fh:
                json.dump(cache, fh)
            print(f"[names] {i}/{n}", file=sys.stderr)
    with open(cache_path, "w") as fh:
        json.dump(cache, fh)


def merge_by_taxid(species):
    """IOC sometimes keeps two accepted AphiaIDs for what NCBI treats as one
    taxon (Nitzschia pungens / Pseudo-nitzschia pungens; duplicate Gonyaulax
    spinifera records). Merge them so each NCBI taxon is classified and
    listed once. The kept record is the one whose IOC name equals the NCBI
    name (else the first seen); the others' AphiaIDs and names are kept."""
    groups = defaultdict(list)
    for aid, rec in species.items():
        groups[rec["ncbi_tax_id"] or f"aphia:{aid}"].append(aid)
    out, merged = OrderedDict(), []
    for aid, rec in species.items():
        key = rec["ncbi_tax_id"] or f"aphia:{aid}"
        members = groups[key]
        keep = next((a for a in members if species[a]["ioc_name"] == rec["ncbi_name"]),
                    members[0])
        if aid != keep:
            continue
        rec = dict(rec)
        rec["merged_aphia_ids"] = [a for a in members if a != keep]
        for other in rec["merged_aphia_ids"]:
            o = species[other]
            merged.append({"aphia_id": other, "ioc_name": o["ioc_name"],
                           "into_aphia_id": keep, "ncbi_name": rec["ncbi_name"]})
            for n in [o["ioc_name"]] + o["synonyms"]:
                if n != rec["ioc_name"] and n not in rec["synonyms"]:
                    rec["synonyms"].append(n)
            if o["list"] == "Toxic":
                rec["list"] = "Toxic"
            groups_ = set(rec.get("toxin_groups") or []) | set(o.get("toxin_groups") or [])
            rec["toxin_groups"] = sorted(groups_)
            rec["toxin_names"] = sorted(set(rec.get("toxin_names") or []) |
                                        set(o.get("toxin_names") or []))
            rec["n_toxins"] = len(rec["toxin_names"])
            rec["toxgdb_refs"] = sorted(set(rec.get("toxgdb_refs") or []) |
                                        set(o.get("toxgdb_refs") or []))
        out[keep] = rec
    return out, merged


# ---------------------------------------------------------------------------

def write_toxins_tsv(path, rows):
    cols = list(rows[0].keys())
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda r: (r["toxin_group"], r["recommended_name"])):
            fh.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ")
                               for c in cols) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.path.join(HERE, "data"))
    ap.add_argument("--out-prefix", default=os.path.join(HERE, "habgdb_inventory"))
    ap.add_argument("--toxins-tsv", default=os.path.join(HERE, "habgdb_toxins.tsv"))
    ap.add_argument("--cache-dir", default=os.path.join(HERE, "build"))
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--delay-ms", type=int, default=350,
                    help="Pause between NCBI calls (350 ms stays under the "
                         "3 requests/s E-utilities limit without an API key).")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    os.makedirs(args.cache_dir, exist_ok=True)

    species, both = load_species(args.data)
    if args.limit:
        species = OrderedDict(list(species.items())[: args.limit])
    toxins = load_toxins(args.data)
    toxin_rows, unmatched = attach_toxins(species, toxins)
    write_toxins_tsv(args.toxins_tsv, toxin_rows)
    lc = Counter(r["list"] for r in species.values())
    print(f"[habgdb] species: {len(species)} {dict(lc)}; on both lists: {len(both)}; "
          f"toxins: {len(toxin_rows)}; species with toxins: "
          f"{sum(1 for r in species.values() if r.get('toxin_groups'))}", file=sys.stderr)

    resolve_ncbi(species, os.path.join(args.cache_dir, "ncbi_names.json"),
                 delay_ms=args.delay_ms, refresh=args.refresh)
    mc = Counter(r["ncbi_match"] for r in species.values())
    print(f"[habgdb] NCBI name resolution: {dict(mc)}", file=sys.stderr)
    species, merged = merge_by_taxid(species)
    lc = Counter(r["list"] for r in species.values())
    print(f"[habgdb] merged {len(merged)} IOC records onto a shared NCBI taxid; "
          f"{len(species)} species remain", file=sys.stderr)

    rows = []
    for rec in species.values():
        query = rec["ncbi_name"] or rec["ioc_name"]
        sub = []
        if rec["ncbi_name"] and rec["ncbi_name"] != rec["ioc_name"]:
            sub.append(f"IOC: {rec['ioc_name']}")
        if not rec["ncbi_name"]:
            sub.append("not in NCBI Taxonomy at species rank")
        rows.append({
            "scientific_name": query,
            "common_name": ", ".join(rec.get("toxin_groups") or []),
            "group": rec["class"] or rec["phylum"] or rec["kingdom"],
            "status": rec["list"],
            "population": "; ".join(sub),
            "aphia_id": rec["aphia_id"],
            "merged_aphia_ids": ";".join(rec.get("merged_aphia_ids") or []),
            "ioc_name": rec["ioc_name"],
            "ioc_authority": rec["ioc_authority"],
            "ioc_rank": rec["taxon_rank"],
            "kingdom": rec["kingdom"], "phylum": rec["phylum"],
            "class": rec["class"], "genus": rec["genus"],
            "marine": rec["marine"], "brackish": rec["brackish"], "fresh": rec["fresh"],
            "ncbi_match": rec["ncbi_match"],
            "toxin_groups": ";".join(rec.get("toxin_groups") or []),
            "n_toxins": rec.get("n_toxins", 0),
            "toxgdb_refs": ";".join(rec.get("toxgdb_refs") or []),
            "synonyms": "; ".join(rec["synonyms"]),
        })

    # Several IOC species can resolve to one NCBI taxon; classify once each.
    results, _ = gi.classify_species(
        rows, cache_path=os.path.join(args.cache_dir, "ncbi_resources.json"),
        delay_ms=args.delay_ms, refresh=args.refresh)
    counts = Counter(r["tier"] for r in results)

    fetch_log = {}
    p = os.path.join(args.data, "ioc_fetch_log.json")
    if os.path.exists(p):
        fetch_log = json.load(open(p))
    fetched = (fetch_log.get("fetched_at") or "")[:10]
    intro = (
        f'Generated {time.strftime("%Y-%m-%d")} &middot; {len(results)} species: '
        f'{lc["Toxic"]} from the <a href="{IOC_HAB_URL}">IOC-UNESCO Taxonomic Reference '
        f'List of Harmful Microalgae</a> (toxin producers) and {lc["Harmful non-toxic"]} '
        f'non-toxigenic harmful species (Zingone &amp; Escalera 2025), snapshot {fetched}, '
        f'retrieved as in <a href="{SHARK4R_URL}">SHARK4R</a>. The line under each name '
        f'lists the toxin groups the <a href="{IOC_TOXINS_URL}">IOC-UNESCO Toxins '
        f'database</a> attributes to it. Sequence resources via the '
        f'<a href="https://api.ncbi.nlm.nih.gov/datasets/">NCBI Datasets v2 API</a> '
        f'and <a href="https://eutils.ncbi.nlm.nih.gov/">Entrez E-utilities</a>. '
        f'Toxin biosynthetic-gene-cluster references are in '
        f'<a href="https://rec3141.github.io/TOXGDB/">TOXGDB</a>.'
    )
    gi.write_outputs(
        results, counts,
        out_tsv=args.out_prefix + ".tsv", out_json=args.out_prefix + ".json",
        out_html=args.out_prefix + ".html",
        source_name="IOC-UNESCO Harmful Microalgae (toxic + harmful non-toxic)",
        html_title="IOC-UNESCO harmful microalgae &rarr; NCBI genome inventory",
        html_intro_html=intro,
        status_priority=LIST_PRIORITY, status_colors=LIST_COLORS,
        status_label="IOC list", group_label="Class",
        extra_cols=[(c, c) for c in (
            "aphia_id", "merged_aphia_ids", "ioc_name", "ioc_authority", "ioc_rank", "kingdom",
            "phylum", "class", "genus", "marine", "brackish", "fresh",
            "ncbi_match", "toxin_groups", "n_toxins", "toxgdb_refs", "synonyms")],
    )
    # Add the provenance gi.write_outputs doesn't know about.
    jp = args.out_prefix + ".json"
    j = json.load(open(jp))
    j["ioc_snapshot"] = fetch_log
    j["on_both_lists"] = both
    j["merged_on_ncbi_taxid"] = merged
    j["ncbi_match_counts"] = dict(mc)
    j["toxin_producers_not_on_species_list"] = [
        {"scientific_name": n, "rank": r, "n_toxins": c}
        for (n, r), c in sorted(unmatched.items())]
    with open(jp, "w") as fh:
        json.dump(j, fh, indent=2)

    print("[habgdb] done. " + "  ".join(f"{t}={counts[t]}" for t in "ABCDE"),
          file=sys.stderr)


if __name__ == "__main__":
    main()
