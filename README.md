# HABGDB

**Harmful Algal Bloom Genomic Database**: the harmful microalgae on the
IOC-UNESCO lists, each tiered by the NCBI sequence resources available for
it, as a starting point for a species reference panel for
shotgun-metagenomic HAB surveillance.

Sibling of [AISGDB](https://github.com/rec3141/AISGDB) (aquatic invasive
species) and [SARGDB](https://github.com/rec3141/SARGDB) (species at risk),
and uses the same A–E tier ladder and inventory code. The toxin
biosynthetic-gene-cluster panel that used this name until 2026-12-03 is now
[TOXGDB](https://github.com/rec3141/TOXGDB).

Browse the rendered docs at **<https://rec3141.github.io/HABGDB/>**.

## Sources

The species and toxin lists are the IOC-UNESCO resources described in
SHARK4R's [Retrieve HAB Data From IOC-UNESCO
Databases](https://sharksmhi.github.io/SHARK4R/articles/retrieve_hab_data.html)
vignette. `fetch_ioc_lists.py` is a Python port of SHARK4R's
`get_hab_list()` and `get_toxin_list()` (`R/hab_api_functions.R`): the
endpoints, form fields and filters are the same.

| Snapshot | SHARK4R equivalent | Source |
|---|---|---|
| `data/ioc_hab_taxlist.tsv` | `get_hab_list(species_only = FALSE)` | [IOC-UNESCO Taxonomic Reference List of Harmful Microalgae](https://www.marinespecies.org/hab/), Lundholm et al. (2009 onwards), doi:[10.14284/362](https://doi.org/10.14284/362) |
| `data/ioc_harmful_nontoxic.tsv` | `get_hab_list(harmful_non_toxic_only = TRUE)` | Zingone & Escalera (2025), non-toxigenic animal-killing microalgae, via a [WoRMS](https://www.marinespecies.org) note search and the WoRMS REST API |
| `data/ioc_toxins.json.gz` | `get_toxin_list()` | [IOC-UNESCO Toxins database](https://toxins.hais.ioc-unesco.org/) API |
| `data/ioc_fetch_log.json` | | Fetch time, URLs, row counts and SHA-256 of each snapshot |

The HAB taxlist is stored verbatim, with all ranks and both accepted and
unaccepted names. The species filter is applied downstream.

## Contents

| File | What it is |
|---|---|
| [`index.html`](index.html) | Landing page for github.io |
| [`habgdb_inventory.html`](habgdb_inventory.html) | Filterable, sortable per-species inventory, tiered against NCBI |
| [`habgdb_inventory.{tsv,json}`](habgdb_inventory.tsv) | Machine-readable versions. The JSON also carries the snapshot log, the NCBI name-match counts and the toxin producers missing from the species list |
| [`habgdb_toxins.tsv`](habgdb_toxins.tsv) | One row per IOC toxin: group, name, CAS, formula, InChIKey, HAEDAT id, syndromes, producer species (AphiaIDs) and the matching TOXGDB reference |
| [`fetch_ioc_lists.py`](fetch_ioc_lists.py) | Refreshes the `data/` snapshots |
| [`habgdb_inventory.py`](habgdb_inventory.py) | Builds the species list from `data/`, links toxins, resolves NCBI names and classifies |
| [`genomic_inventory.py`](genomic_inventory.py) | Copied from SARGDB; only the User-Agent and page footer differ |

## Building the species list

1. **Toxic**: rows of the IOC taxlist that have a species epithet (SHARK4R's
   `species_only = TRUE`), collapsed onto `AphiaID_accepted`. That pointer
   sometimes lands on another unaccepted record (*Gessnerium catenellum* →
   *Gessnerium catenella* → *Alexandrium catenella*), so it is followed
   through the list to its end. Unaccepted names on the list are kept as
   synonyms.
2. **Harmful non-toxic**: collapsed the same way. The two lists are meant to
   be mutually exclusive. A species on both is kept as Toxic and listed
   under `on_both_lists` in the JSON.
3. **Toxins**: each toxin's `algal_species` is matched to the species list
   by accepted AphiaID. That gives the `toxin_groups` / `n_toxins` columns
   and, for microcystin, nodularin, saxitoxin, cylindrospermopsin and
   anatoxin, a `toxgdb_refs` link to the TOXGDB BGC reference.
4. **NCBI names**: the IOC accepted name is tried first, then each IOC
   synonym, against NCBI Datasets v2 taxonomy, which also follows NCBI's own
   synonyms (for example *Anabaena flos-aquae* → *Dolichospermum
   flos-aquae*). Only hits at species rank or below are accepted. The
   `ncbi_match` column records how each name was found
   (`accepted` / `synonym` / `unresolved`). An unresolved species is
   classified under its IOC name and usually ends up in Tier E.
5. **Merge on NCBI taxid**: where IOC keeps two accepted records for one
   NCBI taxon (*Nitzschia pungens* / *Pseudo-nitzschia pungens*), they are
   merged into one row. The other AphiaIDs go in `merged_aphia_ids` and
   are also listed under `merged_on_ncbi_taxid` in the JSON.

### Snapshot of 2026-12-03

345 species (283 toxic, 62 harmful non-toxic), from 905 taxlist rows, 67
non-toxic records and 605 toxins. 314 names resolved directly in NCBI, 2
only through an IOC synonym, and 29 not at all. Tiers: A 67, B 34, C 67,
D 144, E 33. Cyanobacteria are mostly Tier A (53 of 103); dinoflagellates
are mostly C or D (3 of 156 in Tier A). Only 57 species have toxins
attributed in the IOC Toxins database (11 linking to a TOXGDB
reference). Many toxin records name no producer, or name a genus.

## Tier definitions

The same ladder as AISGDB and SARGDB:

| Tier | Definition |
|---|---|
| A | Any assembled WGS reference: chromosome-, scaffold- or contig-level |
| B | Unassembled WGS: SRA WGS runs exist but no assembly yet |
| C | Any transcriptome: TSA + EST nuccore records or SRA RNA-Seq runs |
| D | Marker / organelle records only |
| E | No usable public sequence |

For dinoflagellates, Tier C is common because of MMETSP transcriptomes.
Their very large genomes leave few Tier A assemblies.

## Reproducing

```bash
python3 fetch_ioc_lists.py     # refresh data/ from IOC-UNESCO / WoRMS (optional)
python3 habgdb_inventory.py    # NCBI lookups cached in build/ (gitignored)
```

Without an NCBI API key the default 350 ms delay keeps the run under 3
requests/s. A full run takes about 30–40 minutes cold and seconds from cache.

## Citation

Please cite the underlying resources: Lundholm, N. et al. (Eds) (2009
onwards) IOC-UNESCO Taxonomic Reference List of Harmful Microalgae,
doi:10.14284/362; Zingone, A. & Escalera, L. (2025) for the non-toxigenic
list; the IOC-UNESCO Toxins database; and SHARK4R (Lindh, M. & Torstensson,
A., SMHI) for the retrieval method.
