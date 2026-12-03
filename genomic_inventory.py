#!/usr/bin/env python3
"""Generic species-list → NCBI tier classifier + HTML/TSV/JSON renderer.

Vendored from SARGDB (github.com/rec3141/SARGDB, genomic_inventory.py), which
ported it from AISGDB's glansis_inventory.py. Only the User-Agent and the HTML
footer differ, so tier counts stay comparable across AISGDB/SARGDB/HABGDB. The
NCBI tier logic and output writers are shared; species-list loaders and
status-column definitions are passed in by the caller.

    Tier A  Chromosome-scale RefSeq or GenBank reference assembly
    Tier B  Scaffold-, contig-, or other draft-level assembly
    Tier C  No assembly, but transcriptome / EST records exist
            (TSA or EST GenBank divisions — precursor to a WGS project)
    Tier D  No assembly or transcriptome — markers only (COI/18S/mtDNA)
    Tier E  No usable public sequence

Each entry-point script (canada_sara_inventory.py, manitoba_sar_inventory.py)
provides:

    species          [{scientific_name, common_name, group, status, ...}]
    status_priority  ordered list of status labels, most severe first
    status_colors    {status: hex} for HTML badges
    source_name      one-line label for JSON / HTML
    html_title       page title
    html_intro_html  page intro paragraph

and calls `classify_species(...)` then `write_outputs(...)`. The NCBI cache
is shared across scripts via a common cache file so overlapping species
(MB ESEA ⊂ SARA Schedule 1 mostly) aren't re-queried.
"""

import csv
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

NCBI_GENOME_URL = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxon}/dataset_report"
)
NCBI_TAXONOMY_URL = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/{taxon}"
)
NCBI_ESEARCH_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    "?db={db}&term={term}&retmode=json&retmax=0"
)
# Linked species names in the rendered HTML point at the NCBI Taxonomy
# Browser by tax_id.
NCBI_TAXONOMY_BROWSER_URL = (
    "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={tax_id}"
)
# nuccore filter for transcribed-region sequence resources deposited as
# assembled sequences: TSA (transcriptome shotgun assemblies) + EST (expressed
# sequence tags). SRA raw RNA-Seq runs are counted separately via the SRA
# Strategy filter; we sum both into the Tier-C "any transcriptome" verdict.
TRANSCRIPTOME_FILTER = "(gbdiv_est[PROP] OR tsa_master[PROP])"

USER_AGENT = "HABGDB-inventory/1.0 (https://github.com/rec3141/HABGDB)"


# ---------------------------------------------------------------------------
# NCBI lookups
# ---------------------------------------------------------------------------

def fetch_json(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", "replace"))


def query_tax_id(taxon):
    """Resolve a scientific name to its NCBI tax_id via Datasets v2
    taxonomy. Returns int or None. Works even when no assembly exists.

    Tries up to four progressively-looser variants:
      1. verbatim name
      2. ASCII-folded (Buchloë → Buchloe)
      3. Hybrid sign × → x (NCBI stores hybrids with ASCII x, not the
         multiplication sign — 'Mentha × piperita' → 'Mentha x piperita')
      4. Trinomial → binomial (NCBI's taxonomy is missing many bird /
         fish subspecies — e.g. 'Calidris canutus rufa' isn't recognised
         but 'Calidris canutus' is — landing on the species page is
         better than no link)

    Datasets v2 auto-resolves synonyms (Wilsonia canadensis →
    Cardellina canadensis's tax_id), so synonym mapping needs no
    explicit fallback. Misspellings in the source list (Erioderma
    pedicallatum vs pedicellatum) aren't auto-corrected — those are
    source-data fixes."""
    import unicodedata
    def _try(name):
        url = NCBI_TAXONOMY_URL.format(taxon=urllib.parse.quote(name))
        try:
            d = fetch_json(url)
            for n in d.get("taxonomy_nodes") or []:
                tid = (n.get("taxonomy") or {}).get("tax_id")
                if tid:
                    return int(tid)
        except Exception:
            pass
        return None

    # 1. verbatim
    tid = _try(taxon)
    if tid:
        return tid
    # 2. ASCII-fold
    folded = "".join(c for c in unicodedata.normalize("NFKD", taxon)
                     if not unicodedata.combining(c))
    if folded != taxon:
        tid = _try(folded)
        if tid:
            return tid
    # 3. × → x (hybrid notation)
    if "×" in folded:
        hybrid = folded.replace("×", "x")
        tid = _try(hybrid)
        if tid:
            return tid
    # 4. trinomial → binomial (subspecies fallback)
    parts = folded.split()
    if (len(parts) >= 3
            and parts[0][:1].isupper()
            and parts[1][:1].islower()
            and parts[2][:1].islower()):
        return _try(f"{parts[0]} {parts[1]}")
    return None


def query_ncbi_genome(taxon):
    url = NCBI_GENOME_URL.format(taxon=urllib.parse.quote(taxon))
    try:
        d = fetch_json(url)
    except Exception as e:
        return None, str(e)
    return d.get("reports") or [], None


def query_entrez_count(term, db="nuccore"):
    """Count Entrez hits for a term in a given db. Returns 0 on definitive
    failure; transparently retries on transient 'Search Backend failed'
    errors (which Entrez emits frequently for db=sra and occasionally for
    nuccore). Backoff: 0.5s, then 1.5s, then give up."""
    url = NCBI_ESEARCH_URL.format(db=db, term=urllib.parse.quote(term))
    for attempt, backoff in [(1, 0.5), (2, 1.5), (3, None)]:
        try:
            d = fetch_json(url)
            res = d.get("esearchresult", {})
            if "ERROR" in res:
                if backoff is not None:
                    time.sleep(backoff)
                    continue
                return 0
            return int(res.get("count", 0))
        except Exception:
            if backoff is not None:
                time.sleep(backoff)
                continue
            return 0
    return 0


def query_nuccore_count(taxon):
    # Quote multi-word taxa: SRA's Entrez parser rejects unquoted multi-word
    # [Organism] terms ("Database is not supported: sra"), and nuccore is
    # tolerant either way. Quoting universally keeps all callers consistent.
    return query_entrez_count(f'"{taxon}"[Organism]', db="nuccore")


def query_transcriptome_count(taxon):
    """TSA + EST records in nuccore (assembled transcriptome sequence)."""
    return query_entrez_count(
        f'"{taxon}"[Organism] AND {TRANSCRIPTOME_FILTER}', db="nuccore"
    )


def query_sra_count(taxon, strategy=None):
    """SRA records for a species, optionally filtered by sequencing strategy.
    Common strategy values: 'WGS' (whole-genome sequencing reads, the
    raw-material precursor to a WGS assembly), 'RNA-Seq' (transcriptome
    reads). With strategy=None returns the total SRA count regardless of
    strategy.

    Strategy values are case-insensitive in Entrez but tokens with hyphens
    must be downcased and space-separated ("RNA-Seq" → "rna seq"[Strategy])
    to match the indexed form."""
    term = f'"{taxon}"[Organism]'
    if strategy:
        normalized = strategy.lower().replace("-", " ")
        term += f' AND "{normalized}"[Strategy]'
    return query_entrez_count(term, db="sra")


def classify_assemblies(reports):
    """Pick the most informative assembly across all reports for one species."""
    if not reports:
        return None
    level_rank = {
        "Chromosome": 4, "Complete Genome": 5,
        "Scaffold": 2, "Contig": 1, None: 0,
    }
    def key(r):
        info = r.get("assembly_info", {}) or {}
        lvl = level_rank.get(info.get("assembly_level"), 0)
        is_refseq = (r.get("accession") or "").startswith("GCF_")
        return (lvl, int(is_refseq))
    best = max(reports, key=key)
    info = best.get("assembly_info", {}) or {}
    stats = best.get("assembly_stats", {}) or {}
    org = best.get("organism", {}) or {}
    return {
        "accession":       best.get("accession"),
        "assembly_name":   info.get("assembly_name"),
        "assembly_level":  info.get("assembly_level"),
        "total_length":    stats.get("total_sequence_length"),
        "organism_name":   org.get("organism_name"),
        # Saves a follow-up taxonomy query for species that have at least
        # one assembly — the tax_id is already carried in the report.
        "tax_id":          org.get("tax_id"),
        "refseq_category": info.get("refseq_category"),
        "n_reports":       len(reports),
    }


def tier_for(genome_info, nuccore_count, transcriptome_count,
             sra_wgs_count=0, sra_rnaseq_count=0):
    """Map sequence-resource signals → A-E tier.

        A  Any assembled WGS reference (chromosome-, scaffold-, or contig-level)
        B  Unassembled WGS: raw SRA WGS reads exist but no assembly yet
           (precursor to a Tier-A reference — the user could assemble these)
        C  Any transcriptome: TSA + EST nuccore records OR SRA RNA-Seq reads
        D  Marker / mitochondrion records only (COI, 18S, mtDNA, etc.)
        E  No usable public sequence

    The earlier scheme split A (chromosome-scale) from B (scaffold/contig),
    but for shotgun-metagenomic mapping any contiguous WGS reference is
    usable; the granular assembly_level survives in its own column."""
    if genome_info:
        lvl = genome_info.get("assembly_level") or "Draft"
        return "A", f"{lvl} assembly"
    if sra_wgs_count and sra_wgs_count > 0:
        return "B", f"SRA WGS reads ({sra_wgs_count} runs), no assembly"
    transcriptome_total = (transcriptome_count or 0) + (sra_rnaseq_count or 0)
    if transcriptome_total > 0:
        parts = []
        if transcriptome_count:
            parts.append(f"{transcriptome_count} TSA/EST")
        if sra_rnaseq_count:
            parts.append(f"{sra_rnaseq_count} SRA RNA-Seq")
        return "C", f"Transcriptome ({'; '.join(parts)})"
    if nuccore_count and nuccore_count > 0:
        if nuccore_count >= 25:
            return "D", f"Marker pool ({nuccore_count} records)"
        return "D", f"Markers only ({nuccore_count} records)"
    return "E", "No public sequence"


# Trinomials like 'Rangifer tarandus caribou' query under both the trinomial
# and the binomial — NCBI Datasets accepts either, but Entrez prefers the
# binomial for transcriptome / marker counts. Caller passes whichever form
# the source list uses; we don't second-guess.

def classify_species(species, *, cache_path, delay_ms=120, refresh=False):
    """Run NCBI Datasets + Entrez lookups for each species record, classify
    into A–E tier, return (results, counts).

    `species` is a list of dicts; each must have `scientific_name`. Other
    fields (common_name, group, status, population, notes, …) are passed
    through to the result row untouched. Caches NCBI responses at
    `cache_path` and shares the cache across scripts.
    """
    cache = {}
    if os.path.exists(cache_path) and not refresh:
        try:
            with open(cache_path) as f:
                cache = json.load(f)
            print(f"[inventory] cache hits available for {len(cache)} species",
                  file=sys.stderr)
        except Exception:
            pass

    results = []
    n = len(species)
    for i, sp in enumerate(species, 1):
        name = sp["scientific_name"]
        entry = cache.get(name) or {}
        if "genome" not in entry:
            reports, err = query_ncbi_genome(name)
            time.sleep(delay_ms / 1000.0)
            entry["genome"] = classify_assemblies(reports) if reports else None
            entry["err"] = err
        # Species WITH an assembly are already Tier A — skip the SRA/nuccore
        # follow-up queries that only affect B-E placement. Species without
        # an assembly need all four signals (SRA WGS for Tier B, SRA RNA-Seq
        # + TSA/EST for Tier C, nuccore total for Tier D).
        if not entry.get("genome"):
            if "sra_wgs_count" not in entry:
                entry["sra_wgs_count"] = query_sra_count(name, "WGS")
                time.sleep(delay_ms / 1000.0)
            if "sra_rnaseq_count" not in entry:
                entry["sra_rnaseq_count"] = query_sra_count(name, "RNA-Seq")
                time.sleep(delay_ms / 1000.0)
            if "transcriptome_count" not in entry:
                entry["transcriptome_count"] = query_transcriptome_count(name)
                time.sleep(delay_ms / 1000.0)
            if "nuccore_count" not in entry:
                entry["nuccore_count"] = query_nuccore_count(name)
                time.sleep(delay_ms / 1000.0)
        else:
            entry.setdefault("transcriptome_count", 0)
            entry.setdefault("nuccore_count", 0)
            entry.setdefault("sra_wgs_count", 0)
            entry.setdefault("sra_rnaseq_count", 0)
        # tax_id: prefer the one carried in the genome report (no extra
        # query); otherwise resolve via Datasets v2 taxonomy. Retry on
        # cached-null too (transient lookup failures got persisted by an
        # earlier classifier version), and re-extract from genome on cache
        # entries that predate the tax_id field on classify_assemblies.
        if not entry.get("tax_id"):
            genome_tax = (entry.get("genome") or {}).get("tax_id")
            if genome_tax:
                entry["tax_id"] = genome_tax
            else:
                entry["tax_id"] = query_tax_id(name)
                time.sleep(delay_ms / 1000.0)
        cache[name] = entry
        if i % 25 == 0:
            with open(cache_path, "w") as f:
                json.dump(cache, f)
            print(f"[inventory] {i}/{n}", file=sys.stderr)
        tier, label = tier_for(
            entry.get("genome"),
            entry.get("nuccore_count") or 0,
            entry.get("transcriptome_count") or 0,
            entry.get("sra_wgs_count") or 0,
            entry.get("sra_rnaseq_count") or 0,
        )
        results.append({
            **sp,
            "tier":              tier,
            "tier_label":        label,
            "tax_id":            entry.get("tax_id"),
            **(entry.get("genome") or {}),
            "transcriptome_count": entry.get("transcriptome_count") or 0,
            "nuccore_count":     entry.get("nuccore_count") or 0,
            "sra_wgs_count":     entry.get("sra_wgs_count") or 0,
            "sra_rnaseq_count":  entry.get("sra_rnaseq_count") or 0,
        })

    with open(cache_path, "w") as f:
        json.dump(cache, f)

    tier_order = {"A": 0, "B": 1, "C": 2, "D": 3, "E": 4}
    results.sort(key=lambda r: (tier_order[r["tier"]], r["scientific_name"]))
    counts = defaultdict(int)
    for r in results:
        counts[r["tier"]] += 1
    return results, counts


# ---------------------------------------------------------------------------
# Output rendering
# ---------------------------------------------------------------------------

def fmt_bp(n):
    if not n or n == "":
        return ""
    try:
        n = int(n)
    except (TypeError, ValueError):
        return str(n)
    if n >= 1e9: return f"{n/1e9:.2f} Gb"
    if n >= 1e6: return f"{n/1e6:.0f} Mb"
    if n >= 1e3: return f"{n/1e3:.0f} kb"
    return str(n)


TIER_META = {
    "A": ("Assembled WGS",                 "#047857"),
    "B": ("Unassembled WGS (SRA reads)",   "#1d4ed8"),
    "C": ("Transcriptome (TSA/EST/RNA-Seq)", "#7c3aed"),
    "D": ("Marker / mitochondrion only",   "#b45309"),
    "E": ("No usable public sequence",     "#be123c"),
}


def write_outputs(results, counts, *, out_tsv, out_json, out_html,
                  source_name, html_title, html_intro_html,
                  status_priority, status_colors,
                  status_label="Status", group_label="Group",
                  extra_cols=()):
    """Render TSV, JSON, and HTML for an inventory.

    `status_priority`  list of status labels, most-severe first. Used as the
                       per-row sort key and as the dropdown filter ordering.
    `status_colors`    {status: hex} for HTML badges.
    `status_label`     column header for the status column (default "Status")
    `group_label`      column header for the taxon-group column (default "Group")
    `extra_cols`       additional (col_name, header) pairs appended after the
                       core columns in the TSV (e.g. ('population', 'Population')).
    """
    core_cols = ["tier", "scientific_name", "tax_id",
                 "common_name", "group", "status",
                 "accession", "assembly_level",
                 "assembly_name", "total_length", "refseq_category",
                 "sra_wgs_count", "sra_rnaseq_count",
                 "transcriptome_count", "nuccore_count"]
    cols = core_cols + [c for c, _ in extra_cols]
    with open(out_tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in results:
            f.write("\t".join(str(r.get(c, "") or "") for c in cols) + "\n")

    summary = {
        "generated_at":  time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source":        source_name,
        "n_species":     len(results),
        "tier_counts":   {k: counts[k] for k in "ABCDE"},
        "status_counts": dict(Counter(r.get("status", "") for r in results)),
        "group_counts":  dict(Counter(r.get("group", "") for r in results)),
        "species":       results,
    }
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    write_html(out_html, results, counts,
               page_title=html_title, intro_html=html_intro_html,
               status_priority=status_priority, status_colors=status_colors,
               status_label=status_label, group_label=group_label)


def write_html(path, results, counts, *,
               page_title, intro_html,
               status_priority, status_colors,
               status_label="Status", group_label="Group"):
    n_total = len(results)
    rows_html = []
    for r in results:
        tier = r["tier"]
        label, color = TIER_META[tier]
        acc = r.get("accession") or ""
        acc_base = acc.split(".", 1)[0]
        # BioProject search rather than /datasets/genome/<acc>/ landing page —
        # the latter has been intermittently 5xx-ing at NCBI through 2026.
        acc_html = (
            f'<a href="https://www.ncbi.nlm.nih.gov/bioproject/?term={acc_base}">{acc}</a>'
            if acc else ""
        )
        tsc = r.get("transcriptome_count") or 0
        nuc = r.get("nuccore_count") or ""
        sra_wgs = r.get("sra_wgs_count") or 0
        sra_rna = r.get("sra_rnaseq_count") or 0
        # Combined transcriptome cell: TSA/EST + SRA RNA-Seq, with a
        # title-tooltip breakdown so the source split is recoverable.
        tsc_total = tsc + sra_rna
        if tsc_total > 0:
            tsc_tip = []
            if tsc:     tsc_tip.append(f"{tsc} TSA/EST")
            if sra_rna: tsc_tip.append(f"{sra_rna} SRA RNA-Seq")
            tsc_cell = f'<span title="{"; ".join(tsc_tip)}">{tsc_total}</span>'
        else:
            tsc_cell = ""
        sra_wgs_cell = str(sra_wgs) if sra_wgs else ""
        grp = r.get("group") or ""
        cname = r.get("common_name") or ""
        population = r.get("population") or ""
        status = r.get("status") or ""
        rc = status_colors.get(status, "#94a3b8")
        status_cell = (
            f'<span class="badge" style="background:{rc}1a;color:{rc}">{status}</span>'
            if status else ""
        )
        # Linked species name → NCBI Taxonomy Browser (opens the taxon's
        # tree, lineage, and links to all sequence resources for that
        # taxid). Falls back to plain italic text if tax_id is missing.
        tax_id = r.get("tax_id")
        if tax_id:
            tax_url = NCBI_TAXONOMY_BROWSER_URL.format(tax_id=tax_id)
            species_cell = (
                f'<a href="{tax_url}" title="NCBI Taxonomy Browser (taxid {tax_id})">'
                f'<em>{r["scientific_name"]}</em></a>'
            )
        else:
            species_cell = f'<em>{r["scientific_name"]}</em>'
        if cname:
            species_cell += f'<br><span class="muted small">{cname}</span>'
        if population:
            species_cell += f'<br><span class="muted small">↳ {population}</span>'

        tier_rank = {"A": 0, "B": 1, "C": 2, "D": 3, "E": 4}[tier]
        status_rank = (status_priority.index(status)
                       if status in status_priority else 99)
        asm_rank = {"Complete Genome": 0, "Chromosome": 1,
                    "Scaffold": 2, "Contig": 3}.get(
                        r.get("assembly_level") or "", 99)
        len_sort = r.get("total_length") or ""
        tsc_sort = tsc_total if tsc_total else ""
        sra_wgs_sort = sra_wgs if sra_wgs else ""
        nuc_sort = nuc if isinstance(nuc, int) else (nuc or "")
        species_sort = r["scientific_name"].lower()
        group_sort = (grp or "").lower()
        acc_sort = (acc or "").lower()

        rows_html.append(f"""
        <tr data-group="{grp}" data-status="{status}">
          <td data-sort="{tier_rank}"><span class="badge" style="background:{color}1a;color:{color}">{tier}</span></td>
          <td data-sort="{species_sort}">{species_cell}</td>
          <td class="small" data-sort="{group_sort}">{grp}</td>
          <td data-sort="{status_rank}">{status_cell}</td>
          <td data-sort="{asm_rank}">{r.get("assembly_level") or ""}</td>
          <td class="mono" data-sort="{acc_sort}">{acc_html}</td>
          <td class="mono right" data-sort="{len_sort}">{fmt_bp(r.get("total_length"))}</td>
          <td class="mono right" data-sort="{sra_wgs_sort}">{sra_wgs_cell}</td>
          <td class="mono right" data-sort="{tsc_sort}">{tsc_cell}</td>
          <td class="mono right" data-sort="{nuc_sort}">{nuc}</td>
        </tr>
        """)

    tier_summary_html = " ".join(
        f'<span class="tier-pill" style="background:{TIER_META[t][1]}1a;color:{TIER_META[t][1]}">'
        f'<b>{t}</b> {TIER_META[t][0]} &middot; <b>{counts[t]}</b> '
        f'({counts[t]/n_total*100:.0f}%)</span>'
        for t in "ABCDE"
    )

    group_counts = Counter(r.get("group", "") for r in results if r.get("group"))
    status_counts = Counter(r.get("status", "") for r in results if r.get("status"))
    group_options = "".join(
        f'<option value="{g}">{g} ({n})</option>'
        for g, n in group_counts.most_common()
    )
    status_options = "".join(
        f'<option value="{s}">{s} ({n})</option>'
        for s, n in sorted(status_counts.items(),
                           key=lambda x: status_priority.index(x[0])
                                         if x[0] in status_priority else 99)
    )

    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{page_title}</title>
<style>
  body {{
    font: 15px/1.5 -apple-system, BlinkMacSystemFont, "Inter", "Segoe UI", Roboto, sans-serif;
    color: #1f2937; max-width: 56rem; margin: 2rem auto; padding: 0 1rem;
  }}
  h1 {{ font-size: 1.5rem; margin-bottom: 0.25rem; }}
  .meta {{ color: #475569; font-size: 0.85rem; margin-bottom: 1rem; }}
  .tier-summary {{ margin: 1rem 0 1.5rem; display: flex; flex-wrap: wrap; gap: 0.5rem; }}
  .tier-pill {{
    display: inline-block; padding: 0.4rem 0.8rem; border-radius: 6px;
    font-size: 0.9rem;
  }}
  .filter-bar {{
    margin: 1rem 0; display: flex; flex-wrap: wrap; gap: 0.5rem; align-items: center;
  }}
  .filter-bar input, .filter-bar select {{
    padding: 0.4rem 0.7rem; font-size: 0.9rem; border: 1px solid #cbd5e1;
    border-radius: 4px;
  }}
  .filter-bar input {{ flex: 1; min-width: 18rem; max-width: 28rem; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.9rem; }}
  th, td {{
    text-align: left; padding: 0.4rem 0.6rem; border-bottom: 1px solid #e2e8f0;
    vertical-align: top;
  }}
  th {{
    font-weight: 600; color: #1e40af; background: #f8fafc; position: sticky; top: 0;
    cursor: pointer; user-select: none;
  }}
  th:hover {{ background: #eef2ff; }}
  th.sorted-asc::after  {{ content: " \\25B2"; opacity: 0.6; font-size: 0.8em; }}
  th.sorted-desc::after {{ content: " \\25BC"; opacity: 0.6; font-size: 0.8em; }}
  .mono {{ font-family: "JetBrains Mono", ui-monospace, monospace; font-size: 0.85em; }}
  .right {{ text-align: right; }}
  .small {{ font-size: 0.85em; }}
  .muted {{ color: #64748b; }}
  .badge {{
    display: inline-block; padding: 0.05em 0.55em; border-radius: 9999px;
    font-weight: 600; font-size: 0.85em;
  }}
  a {{ color: #1e40af; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
  footer {{ margin-top: 2rem; color: #475569; font-size: 0.8rem; }}
</style>
</head><body>
<h1>{page_title}</h1>
<div class="meta">{intro_html}</div>

<div class="tier-summary">{tier_summary_html}</div>

<div class="filter-bar">
  <input id="filter" placeholder="Filter species (substring)" oninput="applyFilters()">
  <select id="groupFilter" onchange="applyFilters()">
    <option value="">All groups</option>
    {group_options}
  </select>
  <select id="statusFilter" onchange="applyFilters()">
    <option value="">All {status_label.lower()}</option>
    {status_options}
  </select>
</div>

<table>
  <thead>
    <tr>
      <th onclick="sortBy(0)">Tier</th>
      <th onclick="sortBy(1)">Species</th>
      <th onclick="sortBy(2)">{group_label}</th>
      <th onclick="sortBy(3)">{status_label}</th>
      <th onclick="sortBy(4)">Assembly level</th>
      <th onclick="sortBy(5)">Accession</th>
      <th class="right" onclick="sortBy(6)">Length</th>
      <th class="right" onclick="sortBy(7)" title="SRA WGS runs (raw genomic reads, no assembly yet)">SRA WGS</th>
      <th class="right" onclick="sortBy(8)" title="TSA + EST nuccore records plus SRA RNA-Seq runs (hover cell for breakdown)">Transcriptome</th>
      <th class="right" onclick="sortBy(9)">nuccore</th>
    </tr>
  </thead>
  <tbody id="rows">
    {''.join(rows_html)}
  </tbody>
</table>

<footer>
  Built by <a href="https://github.com/rec3141/HABGDB">HABGDB</a> &middot;
  sequence status from the NCBI Datasets v2 + Entrez APIs &middot;
  re-run as new assemblies are deposited to refresh tier counts.
</footer>

<script>
  function applyFilters() {{
    const q   = document.getElementById('filter').value.toLowerCase();
    const grp = document.getElementById('groupFilter').value;
    const sts = document.getElementById('statusFilter').value;
    const rows = document.querySelectorAll('#rows tr');
    for (const r of rows) {{
      let show = true;
      if (q   && !r.textContent.toLowerCase().includes(q)) show = false;
      if (grp && r.dataset.group  !== grp) show = false;
      if (sts && r.dataset.status !== sts) show = false;
      r.style.display = show ? '' : 'none';
    }}
  }}

  let sortState = {{ col: null, dir: 1 }};
  function sortBy(col) {{
    if (sortState.col === col) sortState.dir = -sortState.dir;
    else                       {{ sortState.col = col; sortState.dir = 1; }}
    const tbody = document.getElementById('rows');
    const rows = Array.from(tbody.querySelectorAll('tr'));
    rows.sort((a, b) => {{
      const av = a.children[col].dataset.sort ?? '';
      const bv = b.children[col].dataset.sort ?? '';
      if (av === '' && bv !== '') return  1;
      if (bv === '' && av !== '') return -1;
      const an = parseFloat(av), bn = parseFloat(bv);
      if (!isNaN(an) && !isNaN(bn)) return (an - bn) * sortState.dir;
      return av.localeCompare(bv) * sortState.dir;
    }});
    rows.forEach(r => tbody.appendChild(r));
    document.querySelectorAll('th').forEach((th, i) => {{
      th.classList.toggle('sorted-asc',  i === col && sortState.dir > 0);
      th.classList.toggle('sorted-desc', i === col && sortState.dir < 0);
    }});
  }}
</script>

</body></html>
"""
    with open(path, "w") as f:
        f.write(html)


# ---------------------------------------------------------------------------
# Generic TSV loader
# ---------------------------------------------------------------------------

def load_species_tsv(path):
    """Read a vendored species TSV with at minimum a scientific_name column.

    Trinomial / quadrinomial names are kept verbatim — NCBI Datasets handles
    them. Empty scientific_name rows are skipped silently. Returns
    [dict(row), ...] with all columns preserved as strings.
    """
    out = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sci = (row.get("scientific_name") or "").strip()
            if not sci:
                continue
            out.append({k: (v or "").strip() for k, v in row.items()})
    return out
