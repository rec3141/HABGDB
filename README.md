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
| `data/ioc_hab_note_producers.tsv` | (not in SHARK4R) | The same WoRMS note search, run once per toxin term: HAB-list species whose "Harmful effects and toxins" note names the toxin |
| `data/mibig_4.0_hab.json` | | HAB-relevant records from [MIBiG 4.0](https://mibig.secondarymetabolites.org/) |
| `data/toxgdb_inventory.json` | | [TOXGDB](https://github.com/rec3141/TOXGDB)'s `hab_inventory.json` |
| `data/{ioc,toxin_refs}_fetch_log.json` | | Fetch time, URLs, row counts and SHA-256 of each snapshot |

The HAB taxlist is stored verbatim, with all ranks and both accepted and
unaccepted names. The species filter is applied downstream.

## Contents

| File | What it is |
|---|---|
| [`index.html`](index.html) | Landing page for github.io |
| [`habgdb_inventory.html`](habgdb_inventory.html) | Filterable, sortable per-species inventory, tiered against NCBI |
| [`habgdb_inventory.{tsv,json}`](habgdb_inventory.tsv) | Machine-readable versions. The JSON also carries the snapshot log, the NCBI name-match counts and the toxin producers missing from the species list |
| [`habgdb_toxin_tiers.html`](habgdb_toxin_tiers.html) | Per-toxin-group tier list and database presence matrix (see below) |
| [`habgdb_toxin_tiers.{tsv,json}`](habgdb_toxin_tiers.tsv) | Machine-readable versions, with every MIBiG entry and producer per group |
| [`notes_toxin_gene_discovery.html`](notes_toxin_gene_discovery.html) | Hand-written notes: how to find biosynthetic genes for the tier C–E toxin groups (see below) |
| [`toxin_tiers.py`](toxin_tiers.py) | Builds the toxin tier list; `TOXIN_GROUPS` holds the per-group search terms |
| [`fetch_toxin_refs.py`](fetch_toxin_refs.py) | Snapshots MIBiG 4.0 (HAB-relevant records) and TOXGDB's inventory into `data/` |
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

## Toxin tiers

`toxin_tiers.py` asks the same question of the toxins rather than the
organisms: can this toxin be found in a metagenome from its own
biosynthetic genes, or only by proxy through a producer's genome? It counts
per **toxin group**, not per compound, because congeners share one pathway
(all 321 IOC microcystin entries come from the mcy cluster).

[`habgdb_toxin_tiers.html`](habgdb_toxin_tiers.html) is the presence matrix
across the reference databases, one row per group:

| Column | What it holds |
|---|---|
| IOC Toxins DB | compounds in the group, and how many carry a structure, a formula, a CAS number or a named producer |
| IOC HAB list notes | HAB-list species whose IOC "Harmful effects and toxins" note names the toxin, found with the same WoRMS note search SHARK4R uses for the non-toxic list |
| HAEDAT events | event counts and links for the syndrome(s) the toxin causes, built against HAEDAT's current Browse Events interface (see below) |
| MIBiG 4.0 | biosynthetic gene clusters whose compounds match the group, with organism and status; retired entries are shown but not counted |
| TOXGDB | the BGC reference and its per-sequence tier counts |
| Producers | every producer species from both IOC sources, counted by HABGDB species tier |

| Tier | Definition | Groups |
|---|---|---:|
| A | Complete gene cluster: an active, complete MIBiG entry or a complete-BGC sequence in TOXGDB | 8 |
| B | Cluster known but partial or unverified | 1 |
| C | No cluster; at least one producer has an assembled genome | 4 |
| D | Producers named, none with an assembled genome | 13 |
| E | No producer named by either IOC source | 3 |

Tiers A and B mean the toxin's own genes can be searched for. C and D mean
only the producer can be detected, which says nothing about whether that
strain makes the toxin.

### Snapshot of 2026-12-03

29 groups, 605 compounds. Every tier-A group is a cyanobacterial toxin:
microcystin, anatoxin, saxitoxin, nodularin, cylindrospermopsin,
guanitoxin, aetokthonotoxin and lyngbyatoxin. All but lyngbyatoxin already
have a TOXGDB reference, which makes lyngbyatoxin the obvious next
addition there. Domoic acid is the only tier B. The whole
dinoflagellate-toxin set (azaspiracid, ciguatoxin, brevetoxin, okadaic acid,
yessotoxin, palytoxin and the rest) sits in C–E: no gene cluster is known
for any of them, and their producers have few assembled genomes. The IOC
Toxins database names a producer for only 18 groups, so most producer
links come from the HAB-list notes.

### HAEDAT links

The IOC Toxins database's `haedat_identifier` field is unusable as given.
Of its 16 values, 15 are HAEDAT `eventSearch.php` search URLs, which now
404 because HAEDAT has moved to `/browse-events/`, and three of those are
truncated at 100 characters mid-parameter by the upstream column. Only one
value is an actual event id (`NO-19-025`, for the Norwegian
*Chrysochromulina leadbeateri* event).

So the links are generated rather than passed through. `fetch_toxin_refs.py`
snapshots HAEDAT's syndrome vocabulary and event counts from its Browse
Events filter panel into `data/haedat_syndromes.json`, and each toxin group
is linked to the syndromes it causes: the IOC compound field
`human_toxic_syndrome` mapped to HAEDAT's syndrome ids
(`IOC_SYNDROME_TO_HAEDAT` in `toxin_tiers.py`, needed because the wording
differs — IOC's "Paralytical Shellfish Poisoning" is HAEDAT's PSP), plus the
CYANO syndrome for any group with a cyanobacterial producer. The raw
upstream value is kept in the TSV and JSON as `ioc_haedat_raw`.

### Finding the genes for tiers C–E

[`notes_toxin_gene_discovery.html`](notes_toxin_gene_discovery.html) is the
companion to the tier table: 20 of the 29 groups are in C–E, so what would it
take to move them up? Survey notes of 2026-12-04, hand-written rather than
generated. The short answer is that the 2025–2026 co-folding and interaction
models are not the lever — structure-based remote homology search
(ProstT5 → Foldseek → Folddisco, unioned with the HMMs rather than replacing
them) is the useful part of that cohort, and length-unbiased long-read RNA-seq
matters more than any model, since the bottleneck is recovering a full-length
giant-PKS transcript at all. Every claim is graded by provenance, and two open
questions are named: NaPDoS2, and whether the MMETSP libraries were poly-A
selected (which also bears on how much the crowded Tier C of the species
inventory is worth for gene discovery).

Producers the toxin sources name at species rank but that are not on the
IOC HAB list (*Vibrio cholerae*, *Phaeodactylum tricornutum*, …) are tiered
with the same NCBI classifier, so the proxy tiers see their genomes too.

## Species tier definitions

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
