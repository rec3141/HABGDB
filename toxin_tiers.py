#!/usr/bin/env python3
"""HAB toxin groups × reference databases → toxin tier list.

The species inventory (habgdb_inventory.py) tiers *organisms* by NCBI
sequence. This script tiers *toxins* by how they could be detected in a
metagenome: from the toxin's own biosynthetic genes, or only by proxy
through a producer's genome. It counts per toxin group rather than per
compound, because congeners share one biosynthetic pathway (the 321 IOC
microcystin entries all come from the mcy cluster).

For every group it records what each database holds (the presence matrix):

  IOC Toxins   compounds in the IOC-UNESCO Toxins database, how many carry
               a structure, a formula or a CAS number
  MIBiG 4.0    biosynthetic gene clusters whose compounds match the group
               (data/mibig_4.0_hab.json, from fetch_toxin_refs.py)
  TOXGDB       the toxin's BGC reference and its per-sequence tier counts
               (data/toxgdb_inventory.json)
  IOC HAB list species whose IOC "Harmful effects and toxins" note on WoRMS
               mentions the toxin (data/ioc_hab_note_producers.tsv)
  Producers    union of the producers named by the IOC Toxins database and
               the HAB list notes, with their HABGDB species tier (NCBI
               genome resources)

and derives the toxin tier from it:

  A  Complete gene cluster: an active MIBiG entry marked complete, or a
     TOXGDB reference holding a complete-BGC (tier A) sequence
  B  Gene cluster known but incomplete or unverified: other active MIBiG
     entries, or TOXGDB partial/single-gene sequences only
  C  No gene cluster; at least one named producer species has an
     assembled genome (detect the producer as a proxy)
  D  Producers named, none with an assembled genome
  E  No producer named in the IOC Toxins database or the HAB list notes

Retired MIBiG entries are listed in the matrix but do not count toward a
tier. Guanitoxin and aetokthonotoxin are not in the IOC Toxins database but
have TOXGDB references, so they are included and flagged.

Writes habgdb_toxin_tiers.{tsv,json,html}.
"""
import argparse
import gzip
import html
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict

import habgdb_inventory as hi

HERE = os.path.dirname(os.path.abspath(__file__))

# group → WoRMS "Harmful effects and toxins" note search terms (IOC HAB list
# producers, fetched by fetch_ioc_lists.py), MIBiG compound-name regex
# (matched case-insensitively against the start of each MIBiG compound name)
# and TOXGDB reference. Note searches are substring matches, so the Anatoxin
# terms also catch notes on anatoxin-a(s), the former name of guanitoxin.
TOXIN_GROUPS = {
    "Microcystin":                {"notes": ["microcystin"], "mibig": r"microcystin", "toxgdb": "microcystin"},
    "Nodularin":                  {"notes": ["nodularin"], "mibig": r"nodularin", "toxgdb": "nodularin"},
    "Saxitoxin":                  {"notes": ["saxitoxin", "paralytic shellfish"], "mibig": r"(neo|decarbamoyl)?saxitoxin|gonyautoxin", "toxgdb": "saxitoxin"},
    "Cylindrospermopsin":         {"notes": ["cylindrospermopsin"], "mibig": r"(7-epi-|7-deoxy-)?cylindrospermopsin", "toxgdb": "cylindrospermopsin"},
    "Anatoxin":                   {"notes": ["anatoxin"], "mibig": r"(homo)?anatoxin", "toxgdb": "anatoxin_a"},
    "Lyngbyatoxin":               {"notes": ["lyngbyatoxin"], "mibig": r"lyngbyatoxin"},
    "Domoic Acid":                {"notes": ["domoic"], "mibig": r"(iso)?domoic acid"},
    "β-N-methylamino-L-alanine":  {"notes": ["BMAA", "methylamino"], "mibig": r"(bmaa\b|β-N-methylamino|beta-N-methylamino)"},
    "Azaspiracid":                {"notes": ["azaspiracid"], "mibig": r"azaspiracid"},
    "Brevetoxin":                 {"notes": ["brevetoxin"], "mibig": r"brevetoxin"},
    "Ciguatoxin":                 {"notes": ["ciguatoxin"], "mibig": r"ciguatoxin"},
    "Gambierdiscus-toxins":       {"notes": ["gambierone", "gambieric", "gambierol"], "mibig": r"gambier(one|ic acid|ol)"},
    "Goniodomin":                 {"notes": ["goniodomin"], "mibig": r"goniodomin"},
    "Gymnocin":                   {"notes": ["gymnocin"], "mibig": r"gymnocin"},
    "Gymnodimine":                {"notes": ["gymnodimine"], "mibig": r"gymnodimine"},
    "Karenia brevisulcata toxin": {"notes": ["brevisulc"], "mibig": r"brevisulc"},
    "Maitotoxin":                 {"notes": ["maitotoxin"], "mibig": r"maitotoxin"},
    "Okadaic acid":               {"notes": ["okadaic", "dinophysistoxin"], "mibig": r"okadaic acid|dinophysistoxin"},
    "Palytoxin":                  {"notes": ["palytoxin", "ovatoxin", "ostreocin"], "mibig": r"palytoxin|ovatoxin|ostreocin"},
    "Pectenotoxin":               {"notes": ["pectenotoxin"], "mibig": r"pectenotoxin"},
    "Pinnatoxin":                 {"notes": ["pinnatoxin"], "mibig": r"pinnatoxin"},
    "Polycavernoside":            {"notes": ["polycavernoside"], "mibig": r"polycavernoside"},
    "Portimine":                  {"notes": ["portimine"], "mibig": r"portimine"},
    "Prymnesin":                  {"notes": ["prymnesin"], "mibig": r"prymnesin"},
    "Sterolysins":                {"notes": ["sterolysin"], "mibig": r"sterolysin"},
    "Tetrodotoxin":               {"notes": ["tetrodotoxin"], "mibig": r"tetrodotoxin"},
    "Yessotoxin":                 {"notes": ["yessotoxin"], "mibig": r"(homo)?yessotoxin"},
    # In TOXGDB and MIBiG but not in the IOC Toxins database.
    "Guanitoxin":                 {"notes": ["guanitoxin", "anatoxin-a(s)"], "mibig": r"guanitoxin", "toxgdb": "guanitoxin", "ioc": False},
    "Aetokthonotoxin":            {"notes": ["aetokthonotoxin"], "mibig": r"aetokthonotoxin", "toxgdb": "aetokthonotoxin", "ioc": False},
}

TIER_META = {
    "A": ("Complete gene cluster",             "#047857"),
    "B": ("Partial / unverified gene cluster", "#1d4ed8"),
    "C": ("Producer genome only",              "#7c3aed"),
    "D": ("Producer named, no genome",         "#b45309"),
    "E": ("No producer named",                 "#be123c"),
}
SPECIES_TIER_ORDER = "ABCDE"
MIBIG_URL = "https://mibig.secondarymetabolites.org/repository/{acc}/index.html"

# HAEDAT event search. The IOC Toxins database stores haedat_identifier values
# that are mostly old eventSearch.php URLs, which 404 since HAEDAT moved to
# /browse-events/ (and three of them are truncated at 100 characters by the
# upstream column), so links are built here instead. The syndrome vocabulary
# and event counts come from data/haedat_syndromes.json; the IOC compound
# field human_toxic_syndrome names the syndrome, under slightly different
# wording, and cyanobacterial producers add the CYANO syndrome.
HAEDAT_EVENTS_URL = "https://haedat.iode.org/browse-events/?syndrome={id}"
HAEDAT_SPECIES_URL = "https://haedat.iode.org/browse-events/?q={name}&nature=toxin"
IOC_SYNDROME_TO_HAEDAT = {
    "amnesic shellfish poisoning": 1,
    "ciguatera poisoning": 2,
    "diarrhetic shellfish poisoning": 3,
    "neurotoxic shellfish poisoning": 4,
    "paralytical shellfish poisoning": 6,
    "azaspiracid shellfish poisoning": 7,
}
CYANO_SYNDROME_ID = 8


def mibig_groups(rec):
    """Toxin groups whose regex matches any compound name in a MIBiG record."""
    out = []
    names = [c.get("name") or "" for c in rec.get("compounds") or []]
    for g, spec in TOXIN_GROUPS.items():
        pat = re.compile(r"^(" + spec["mibig"] + r")", re.I)
        if any(pat.search(n.strip()) for n in names):
            out.append(g)
    return out


def mibig_summary(rec):
    loci = rec.get("loci") or {}
    if isinstance(loci, list):
        loci = loci[0] if loci else {}
    return {
        "accession": rec["accession"],
        "status": rec.get("status") or "",
        "completeness": rec.get("completeness") or "",
        "organism": ((rec.get("taxonomy") or {}).get("name") or "").strip(),
        "locus": loci.get("accession") or "",
        "compounds": [c.get("name") for c in rec.get("compounds") or []],
    }


def build(args):
    with gzip.open(os.path.join(args.data, "ioc_toxins.json.gz"), "rt", encoding="utf-8") as fh:
        toxins = json.load(fh)["toxins"]
    mibig = json.load(open(os.path.join(args.data, "mibig_4.0_hab.json")))
    toxgdb = {t["id"]: t for t in json.load(open(os.path.join(args.data, "toxgdb_inventory.json")))["toxins"]}
    inv = json.load(open(args.species_json))
    haedat_syn = {s["id"]: s for s in
                  json.load(open(os.path.join(args.data, "haedat_syndromes.json")))["syndromes"]}

    # AphiaID (incl. merged ones) → species inventory row
    by_aphia = {}
    for s in inv["species"]:
        by_aphia[str(s["aphia_id"])] = s
        for a in str(s.get("merged_aphia_ids") or "").split(";"):
            if a:
                by_aphia[a] = s

    unknown_groups = sorted({t.get("toxin_group") or "" for t in toxins} - set(TOXIN_GROUPS))
    if unknown_groups:
        sys.exit(f"IOC toxin groups not in TOXIN_GROUPS: {unknown_groups}; add them")

    # IOC taxlist: resolve any listed AphiaID (synonyms too) to its accepted one.
    taxlist = hi.read_tsv(os.path.join(args.data, "ioc_hab_taxlist.tsv"))
    resolve = hi.accepted_resolver(taxlist)
    rank_of = {r["AphiaID"]: (r.get("taxonRank") or "").lower() for r in taxlist}
    class_of = {r["AphiaID"]: (r.get("Class") or "").strip() for r in taxlist}
    class_by_name = {}
    for r in taxlist:
        for key in (r.get("ScientificName"), r.get("Genus")):
            if key and (r.get("Class") or "").strip():
                class_by_name.setdefault(key.strip(), r["Class"].strip())

    per = {g: {"compounds": [], "producers": {}, "sources": defaultdict(set),
               "genus_producers": set(), "other_producers": set(),
               "producer_classes": set(), "mibig": []}
           for g in TOXIN_GROUPS}

    def add_producer(g, aid, name, rank, source):
        acc, _ = resolve(aid)
        cls = class_of.get(acc) or class_of.get(aid) or class_by_name.get(name.split()[0] if name else "")
        if cls:
            per[g]["producer_classes"].add(cls)
        s = by_aphia.get(acc) or by_aphia.get(aid)
        if s:
            per[g]["producers"][s["scientific_name"]] = s
            per[g]["sources"][s["scientific_name"]].add(source)
        elif rank in ("species", "subspecies", "variety", "forma"):
            per[g]["other_producers"].add(name)
        elif name:
            per[g]["genus_producers"].add(f"{name} ({rank or 'rank?'})")

    for t in toxins:
        g = t["toxin_group"]
        per[g]["compounds"].append(t)
        for a in t.get("algal_species") or []:
            tx = a.get("taxon") or {}
            add_producer(g, str(tx.get("accepted_aphia_id") or tx.get("aphia_id") or ""),
                         tx.get("scientific_name") or "",
                         (tx.get("taxon_rank") or "").lower(), "toxins_db")
    for r in hi.read_tsv(os.path.join(args.data, "ioc_hab_note_producers.tsv")):
        # display_name is "Genus epithet [var. x] Authority, year": keep the
        # name, i.e. the genus plus the following lower-case words.
        words = r["display_name"].split()
        keep = words[:1]
        for w in words[1:]:
            if not w[:1].islower():
                break
            keep.append(w)
        name = " ".join(keep)
        add_producer(r["toxin_group"], r["AphiaID"], name,
                     rank_of.get(r["AphiaID"], "species" if len(name.split()) > 1 else "genus"),
                     "hab_notes")
    # Producers the toxin sources name at species rank but that are not on
    # the IOC HAB list (Vibrio, Phaeodactylum, ...): tier them with the same
    # NCBI classifier so the proxy tiers (C/D) see their genomes too.
    extra = sorted({n for g in per for n in per[g]["other_producers"]})
    if extra:
        import genomic_inventory as gi
        os.makedirs(args.cache_dir, exist_ok=True)
        res, _ = gi.classify_species(
            [{"scientific_name": n, "group": "", "status": "not on IOC HAB list"} for n in extra],
            cache_path=os.path.join(args.cache_dir, "ncbi_resources.json"), delay_ms=350)
        by_name = {r["scientific_name"]: r for r in res}
        for g in per:
            for n in per[g]["other_producers"]:
                per[g]["producers"][n] = by_name[n]
                per[g]["sources"][n].add("not_on_hab_list")

    for rec in mibig:
        for g in mibig_groups(rec):
            per[g]["mibig"].append(mibig_summary(rec))

    rows = []
    for g, spec in TOXIN_GROUPS.items():
        p = per[g]
        cs = p["compounds"]
        mib_active = [m for m in p["mibig"] if m["status"] == "active"]
        mib_complete = [m for m in mib_active if m["completeness"] == "complete"]
        tg = toxgdb.get(spec.get("toxgdb") or "")
        tg_tiers = (tg or {}).get("tiers") or {}
        prods = sorted(p["producers"].values(), key=lambda s: (s["tier"], s["scientific_name"]))
        prod_tiers = Counter(s["tier"] for s in prods)
        best_prod = prods[0]["tier"] if prods else ""

        if mib_complete or tg_tiers.get("A"):
            tier, why = "A", "; ".join(filter(None, [
                f"MIBiG complete: {', '.join(m['accession'] for m in mib_complete)}" if mib_complete else "",
                f"TOXGDB {spec['toxgdb']}: {tg_tiers['A']} complete-BGC sequences" if tg_tiers.get("A") else ""]))
        elif mib_active or any(tg_tiers.get(k) for k in "BCD"):
            tier, why = "B", "; ".join(filter(None, [
                f"MIBiG {', '.join(m['accession'] + ' (' + (m['completeness'] or '?') + ')' for m in mib_active)}" if mib_active else "",
                f"TOXGDB {spec['toxgdb']} partial only" if tg and not tg_tiers.get("A") else ""]))
        elif prod_tiers.get("A"):
            tier, why = "C", f"{prod_tiers['A']} of {len(prods)} producer species have an assembled genome"
        elif prods:
            tier, why = "D", f"{len(prods)} producer species, none with an assembly"
        else:
            tier, why = "E", ("genus-level producers only: " + ", ".join(sorted(p["genus_producers"]))
                              if p["genus_producers"] else "no producer named")

        syndromes = Counter(s for t in cs for s in (t.get("human_toxic_syndrome") or []))
        raw_haedat = sorted({str(t["haedat_identifier"]).strip()
                             for t in cs if t.get("haedat_identifier")})
        syn_ids, unmapped = set(), []
        for name in syndromes:
            sid = IOC_SYNDROME_TO_HAEDAT.get(name.strip().lower())
            if sid:
                syn_ids.add(sid)
            else:
                unmapped.append(name)
        if unmapped:
            sys.exit(f"{g}: IOC syndrome(s) {unmapped} not in IOC_SYNDROME_TO_HAEDAT")
        # Cyanophyceae among the producers (including the genus-level ones,
        # whose class comes from the IOC taxlist) means HAEDAT's CYANO events.
        if "Cyanophyceae" in p["producer_classes"] or any(
                x.get("group") == "Cyanophyceae" for x in prods):
            syn_ids.add(CYANO_SYNDROME_ID)
        rows.append({
            "tier": tier, "tier_reason": why, "toxin_group": g,
            "in_ioc_toxins": spec.get("ioc", True),
            "ioc_compounds": len(cs),
            "ioc_with_structure": sum(1 for t in cs if t.get("inchi_key")
                                      or t.get("smiles") or t.get("molfile")),
            "ioc_with_formula": sum(1 for t in cs if t.get("formula")),
            "ioc_with_cas": sum(1 for t in cs if t.get("cas_number")),
            "haedat_syndromes": [{"id": i, "label": haedat_syn[i]["label"],
                                  "events": haedat_syn[i]["events"],
                                  "url": HAEDAT_EVENTS_URL.format(id=i)}
                                 for i in sorted(syn_ids) if i in haedat_syn],
            # Event ids the IOC database carries (most values are stale search
            # URLs instead, kept verbatim as provenance in ioc_haedat_raw).
            "haedat_event_ids": [h for h in raw_haedat if not h.startswith("http")],
            "ioc_haedat_raw": raw_haedat,
            "human_syndromes": sorted(syndromes),
            "mibig_active_complete": [m["accession"] for m in mib_complete],
            "mibig_active_other": [m["accession"] for m in mib_active if m not in mib_complete],
            "mibig_retired": [m["accession"] for m in p["mibig"] if m["status"] != "active"],
            "mibig": p["mibig"],
            "toxgdb_ref": (spec.get("toxgdb") or "") if tg else "",
            "toxgdb_tiers": tg_tiers,
            "toxgdb_records": (tg or {}).get("n_records", 0),
            "n_producers": len(prods),
            "n_producers_toxins_db": sum(1 for x in prods if "toxins_db" in p["sources"][x["scientific_name"]]),
            "n_producers_hab_notes": sum(1 for x in prods if "hab_notes" in p["sources"][x["scientific_name"]]),
            "producer_classes": sorted(p["producer_classes"]),
            "producer_tier_counts": {k: prod_tiers.get(k, 0) for k in SPECIES_TIER_ORDER},
            "best_producer_tier": best_prod,
            "producers": [{"scientific_name": s["scientific_name"], "tier": s["tier"],
                           "accession": s.get("accession") or "", "group": s.get("group") or "",
                           "sources": sorted(p["sources"][s["scientific_name"]])}
                          for s in prods],
            "producers_not_in_habgdb": sorted(p["other_producers"]),
            "genus_level_producers": sorted(p["genus_producers"]),
        })
    rows.sort(key=lambda r: ("ABCDE".index(r["tier"]), -r["ioc_compounds"], r["toxin_group"]))
    return rows


def write_tsv(path, rows):
    cols = ["tier", "toxin_group", "in_ioc_toxins", "ioc_compounds", "ioc_with_structure",
            "ioc_with_cas", "ioc_with_formula", "haedat_syndromes", "haedat_event_ids",
            "ioc_haedat_raw", "human_syndromes", "n_producers_toxins_db",
            "n_producers_hab_notes", "mibig_active_complete",
            "mibig_active_other", "mibig_retired", "toxgdb_ref", "toxgdb_tiers",
            "n_producers", "best_producer_tier", "producer_tier_counts", "producers",
            "producers_not_in_habgdb", "genus_level_producers", "tier_reason"]
    def fmt(v):
        if isinstance(v, bool):
            return "yes" if v else "no"
        if isinstance(v, dict):
            return " ".join(f"{k}:{n}" for k, n in v.items() if n)
        if isinstance(v, list):
            return ";".join(
                (x["scientific_name"] + f"[{x['tier']}]" if "scientific_name" in x
                 else f"{acronym(x['label'])}:{x['events']}") if isinstance(x, dict) else str(x)
                for x in v)
        return str(v)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")


def acronym(label):
    """'Paralytic Shellfish Poisoning (PSP)' → 'PSP'; else the label itself."""
    m = re.search(r"\(([A-Z]+)\)\s*$", label)
    return m.group(1) if m else label


def badge(text, color, title=""):
    t = f' title="{html.escape(title)}"' if title else ""
    return f'<span class="badge" style="background:{color}1a;color:{color}"{t}>{text}</span>'


def write_html(path, rows, intro):
    counts = Counter(r["tier"] for r in rows)
    e = html.escape
    pills = " ".join(
        f'<span class="tier-pill" style="background:{c}1a;color:{c}"><b>{k}</b> {lab} &middot; <b>{counts.get(k, 0)}</b></span>'
        for k, (lab, c) in TIER_META.items())
    sp_colors = {"A": "#047857", "B": "#1d4ed8", "C": "#7c3aed", "D": "#b45309", "E": "#be123c"}
    trs = []
    for r in rows:
        lab, col = TIER_META[r["tier"]]
        ioc = (f'{r["ioc_compounds"]}<div class="muted small">{r["ioc_with_structure"]} structure · '
               f'{r["ioc_with_formula"]} formula · {r["ioc_with_cas"]} CAS · '
               f'{r["n_producers_toxins_db"]} producers</div>'
               ) if r["in_ioc_toxins"] else '<span class="muted">not listed</span>'
        notes = str(r["n_producers_hab_notes"]) if r["n_producers_hab_notes"] else ""
        haedat = "".join(
            f'<div><a href="{e(h["url"])}" title="{e(h["label"])}: '
            f'{h["events"]:,} HAEDAT events">{e(acronym(h["label"]))}</a> '
            f'<span class="muted small">{h["events"]:,}</span></div>'
            for h in r["haedat_syndromes"])
        if r["haedat_event_ids"]:
            haedat += ('<div class="muted small">event '
                       + ", ".join(e(i) for i in r["haedat_event_ids"]) + "</div>")
        mib = []
        for m in r["mibig"]:
            colr = ("#047857" if m["status"] == "active" and m["completeness"] == "complete"
                    else "#1d4ed8" if m["status"] == "active" else "#94a3b8")
            mib.append(f'<a href="{MIBIG_URL.format(acc=m["accession"])}" title="{e(m["organism"])} · '
                       f'{e(m["status"])}, {e(m["completeness"] or "completeness unknown")}" '
                       f'style="color:{colr}">{m["accession"]}</a>'
                       + ('' if m["status"] == "active" else ' <span class="muted small">retired</span>')
                       + f'<div class="muted small"><em>{e(m["organism"])}</em></div>')
        tg = ""
        if r["toxgdb_ref"]:
            tt_ = " ".join(f"{k}{n}" for k, n in r["toxgdb_tiers"].items() if n)
            tg = (f'<a href="https://rec3141.github.io/TOXGDB/hab_inventory.html">{e(r["toxgdb_ref"])}</a>'
                  f'<div class="muted small">{r["toxgdb_records"]} seqs · {tt_}</div>')
        pc = r["producer_tier_counts"]
        prod = ""
        if r["n_producers"]:
            prod = (f'{r["n_producers"]} '
                    + " ".join(badge(f"{k}{pc[k]}", sp_colors[k]) for k in SPECIES_TIER_ORDER if pc[k])
                    + '<div class="muted small">'
                    + ", ".join(f'<em>{e(p["scientific_name"])}</em>' for p in r["producers"][:6])
                    + (f' +{r["n_producers"] - 6}' if r["n_producers"] > 6 else "") + "</div>")
        extra = r["genus_level_producers"]
        if extra:
            prod += f'<div class="muted small">above species rank: {e(", ".join(extra[:6]))}{" …" if len(extra) > 6 else ""}</div>'
        trs.append(
            f'<tr><td>{badge(r["tier"], col, lab)}</td>'
            f'<td><b>{e(r["toxin_group"])}</b><div class="muted small">{e("; ".join(r["human_syndromes"]))}</div></td>'
            f'<td class="right">{ioc}</td><td class="right">{notes}</td><td class="small">{haedat}</td>'
            f'<td>{"".join(f"<div>{x}</div>" for x in mib)}</td><td>{tg}</td><td>{prod}</td>'
            f'<td class="small muted">{e(r["tier_reason"])}</td></tr>')
    legend = "".join(f'<tr><td>{badge(k, c)}</td><td>{lab}</td></tr>' for k, (lab, c) in TIER_META.items())
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>HAB toxin tiers</title>
<style>
  body {{ font: 15px/1.5 -apple-system, BlinkMacSystemFont, "Inter", "Segoe UI", Roboto, sans-serif;
         color: #1f2937; background: #fff; max-width: 72rem; margin: 2rem auto; padding: 0 1rem; }}
  h1 {{ font-size: 1.5rem; margin-bottom: 0.25rem; }}
  h2 {{ font-size: 1.1rem; margin-top: 2rem; }}
  .meta {{ color: #475569; font-size: 0.85rem; margin-bottom: 1rem; }}
  .tier-summary {{ margin: 1rem 0 1.5rem; display: flex; flex-wrap: wrap; gap: 0.5rem; }}
  .tier-pill {{ display: inline-block; padding: 0.4rem 0.8rem; border-radius: 6px; font-size: 0.9rem; }}
  .scroll {{ overflow-x: auto; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.9rem; }}
  th, td {{ text-align: left; padding: 0.4rem 0.6rem; border-bottom: 1px solid #e2e8f0; vertical-align: top; }}
  th {{ font-weight: 600; color: #1e40af; background: #f8fafc; position: sticky; top: 0; }}
  .right {{ text-align: right; }} .center {{ text-align: center; }}
  .small {{ font-size: 0.82em; }} .muted {{ color: #64748b; }}
  .badge {{ display: inline-block; padding: 0.05em 0.55em; border-radius: 9999px; font-weight: 600; font-size: 0.85em; margin-right: 0.15em; }}
  a {{ color: #1e40af; text-decoration: none; }} a:hover {{ text-decoration: underline; }}
  footer {{ margin-top: 2rem; color: #475569; font-size: 0.8rem; }}
  table.legend {{ width: auto; }}
</style></head><body>
<h1>HAB toxin groups &rarr; reference databases &rarr; tier</h1>
<div class="meta">{intro}</div>
<div class="tier-summary">{pills}</div>
<div class="scroll"><table>
<thead><tr><th>Tier</th><th>Toxin group</th><th class="right" title="Compounds in the IOC-UNESCO Toxins database">IOC Toxins DB</th><th class="right" title="HAB-list species whose IOC toxin note mentions this toxin">IOC HAB list notes</th><th title="HAEDAT event counts for the syndrome(s) this toxin causes">HAEDAT events</th>
<th>MIBiG 4.0 BGC</th><th>TOXGDB</th><th>Producers (species tier)</th><th>Why this tier</th></tr></thead>
<tbody>{"".join(trs)}</tbody></table></div>
<h2>Tier definitions</h2>
<table class="legend"><tbody>{legend}</tbody></table>
<p class="small muted">A and B mean the toxin's own biosynthetic genes can be searched for in a metagenome.
C and D mean only the producer can be detected, which says nothing about whether that strain makes the toxin.
MIBiG links: green = active and complete, blue = active (completeness partial or unknown),
grey = retired (listed, not counted). The species tier badges count producers by
<a href="habgdb_inventory.html">HABGDB species tier</a> (A assembled genome … E no sequence).</p>
<footer>Built by <a href="https://github.com/rec3141/HABGDB">HABGDB</a> &middot; <code>toxin_tiers.py</code></footer>
</body></html>
"""
    open(path, "w", encoding="utf-8").write(page)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.path.join(HERE, "data"))
    ap.add_argument("--species-json", default=os.path.join(HERE, "habgdb_inventory.json"))
    ap.add_argument("--out-prefix", default=os.path.join(HERE, "habgdb_toxin_tiers"))
    ap.add_argument("--cache-dir", default=os.path.join(HERE, "build"),
                    help="NCBI cache shared with habgdb_inventory.py")
    args = ap.parse_args()

    rows = build(args)
    counts = Counter(r["tier"] for r in rows)
    ioc_log = json.load(open(os.path.join(args.data, "ioc_fetch_log.json")))
    ref_log = json.load(open(os.path.join(args.data, "toxin_refs_fetch_log.json")))
    intro = (
        f'Generated {time.strftime("%Y-%m-%d")} &middot; {len(rows)} toxin groups '
        f'({sum(r["ioc_compounds"] for r in rows)} compounds) from the '
        f'<a href="https://toxins.hais.ioc-unesco.org/">IOC-UNESCO Toxins database</a> '
        f'(snapshot {ioc_log["fetched_at"][:10]}), plus guanitoxin and aetokthonotoxin from '
        f'<a href="https://rec3141.github.io/TOXGDB/">TOXGDB</a>. Each row shows what '
        f'<a href="https://mibig.secondarymetabolites.org/">MIBiG 4.0</a> '
        f'(snapshot {ref_log["fetched_at"][:10]}), TOXGDB and the '
        f'<a href="habgdb_inventory.html">HABGDB species inventory</a> hold for the group. '
        f'Tiers count per group, not per compound, because congeners share a pathway.')
    with open(args.out_prefix + ".json", "w") as fh:
        json.dump({"generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                   "tiers": {k: v[0] for k, v in TIER_META.items()},
                   "tier_counts": {k: counts.get(k, 0) for k in "ABCDE"},
                   "toxin_groups": rows}, fh, indent=2)
    write_tsv(args.out_prefix + ".tsv", rows)
    write_html(args.out_prefix + ".html", rows, intro)
    for r in rows:
        print(f'{r["tier"]} {r["toxin_group"]:28s} ioc={r["ioc_compounds"]:3d} '
              f'mibig={len(r["mibig_active_complete"])}/{len(r["mibig_active_other"])}/{len(r["mibig_retired"])} '
              f'toxgdb={r["toxgdb_ref"] or "-":18s} prod={r["n_producers"]:2d} best={r["best_producer_tier"] or "-"} '
              f'| {r["tier_reason"][:70]}', file=sys.stderr)
    print("[toxins] " + "  ".join(f"{k}={counts.get(k, 0)}" for k in "ABCDE"), file=sys.stderr)


if __name__ == "__main__":
    main()
