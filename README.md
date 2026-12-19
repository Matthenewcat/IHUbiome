# IHUbiome

IHUbiome reads a microbiome profile and reports two different things. One is the share of abundance whose names are species described by the culturomics program at IHU Méditerranée Infection. The other is the share of sequences that stay unassigned on a baseline reference and become assigned once the culturomics 16S genes or genomes are added. Those fractions are computed in Python. An optional call to the xAI Grok API writes a narrative around the numbers and does not calculate them.

The public GitHub repository is `Matthenewcat/IHUbiome` (formerly `Matthenewcat/grokbiome`).

This is not a clinical tool. Do not use it to diagnose or treat anyone.

Licensed under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). See [License](#license).

## Why

Most reference databases still miss part of the human microbiota that has been isolated and named by culturomics. A profile can therefore look "unknown" for organisms that already have a type strain, a 16S gene, and sometimes a genome. IHUbiome keeps a sourced list of those taxa and measures how much of a sample they explain, on Illumina or Nanopore 16S data and on Illumina or Nanopore shotgun data, including MAGs.

## Author

Matthieu Million

[Grokipedia](https://grokipedia.com/page/Matthieu_Million) · [ORCID](https://orcid.org/0000-0002-5556-6947) · [Google Scholar](https://scholar.google.com/citations?user=f29ZapAAAAAJ) · [ResearchGate](https://www.researchgate.net/profile/Matthieu-Million-2)

## About the author

Matthieu Million, MD, PhD, is PU-PH in infectious diseases at IHU Méditerranée Infection (Aix-Marseille Université, Marseille, France). His work includes the culturomics description of human-associated bacteria. The genus *Millionella* was named for him. LPSN gives the etymology as: *Mil.lio.nel'la.* N.L. fem. dim. n. *Millionella*, in honor of French microbiologist Matthieu Million, who was the pioneer (2010) of the culturomics revolution (Mailhe et al., New Microbes and New Infections 2017;17:11–12, DOI [10.1016/j.nmni.2016.11.016](https://doi.org/10.1016/j.nmni.2016.11.016)). *Pseudomonas millioni* (Sarr et al. 2026, DOI [10.1016/j.nmni.2026.101846](https://doi.org/10.1016/j.nmni.2026.101846)) is likewise named in his honor, for work on the human microbiota and malnutrition. He wrote the *Fournierella* chapter of Bergey's Manual. The current name of that organism in this library is *Allofournierella massiliensis*; *Fournierella massiliensis* is retained as the basonym and is an illegitimate but validly published name (LPSN).

## Install

```bash
pip install -e ".[dev]"
```

Python 3.11 or newer. The core package has no runtime dependencies. `.[demo]` adds Streamlit.

```bash
ihubiome --help
microbiome-annotate annotate profile.tsv --out report.md --offline
```

Set `XAI_API_KEY` to ask Grok for the narrative. The model defaults to `grok-4.7` (xAI's current flagship on the OpenAI-compatible API at `https://api.x.ai/v1`). Override it with `--model` or `IHUBIOME_MODEL`. `grok-4.6` and `grok-4.5` are other text models on the same endpoint. Without a key, or with `--offline` / `IHUBIOME_OFFLINE=1`, the narrative is a local template and no request is sent. Responses are cached under `~/.cache/ihubiome`.

## Quickstart

`data/examples/synthetic_profile.tsv` is a fake abundance table, labeled synthetic. It mixes common gut species, culturomics names, the basonym *Fournierella massiliensis*, a 2026 preprint name, and a made-up genus.

```bash
ihubiome annotate data/examples/synthetic_profile.tsv --out report.md --offline
```

The offline run on that file reports **27.14%** of the abundance in culturomics taxa (4 of 7 names). *Fournierella massiliensis* is rewritten to *Allofournierella massiliensis*. *Clostridium niakharense* is shown as `preprint (not yet effectively published)`. *Exampleomonas syntheticus* is unknown. Gram stain, oxygen, and habitat are filled only where a paper was read; everything else stays `unknown`.

```text
| Input | Normalized | Abundance | Culturomics | Validation | Gram | Oxygen | Habitat |
| Faecalibacterium prausnitzii | Faecalibacterium prausnitzii | 40.0 | no | unknown | unknown | unknown | unknown |
| Escherichia coli | Escherichia coli | 10.0 | no | unknown | unknown | unknown | unknown |
| Millionella massiliensis | Millionella massiliensis | 8.0 | yes | effectively published, not validly published | unknown | unknown | unknown |
| Fournierella massiliensis | Allofournierella massiliensis | 5.0 | yes | validly published | unknown | unknown | unknown |
| Neobacillus camarae | Neobacillus camarae | 4.0 | yes | validly published | positive | facultative anaerobe | breast milk |
| Clostridium niakharense | Clostridium niakharense | 2.0 | yes | preprint (not yet effectively published) | positive | anaerobe | breast milk |
| Exampleomonas syntheticus | Exampleomonas syntheticus | 1.0 | no | unknown | unknown | unknown | unknown |
```

The same command also writes `report.json` and `report.csv`.

## How Grok is used

Grok sees the JSON that the deterministic code already produced. The system prompt tells it not to recompute percentages and to say unknown when a fact is missing. On the first round the API is given one tool, `lookup_taxon`, which reads only the local library and trait table. The final turn asks for a JSON object (`summary`, `culturomics_interpretation`, `unknowns`, `clinical_disclaimer`) through `response_format` JSON schema. If the model names a trait the tool did not return, the prompt requires the word unknown. The numeric blocks in the markdown report are copied from the Python result, not parsed back out of the narrative.

## Resolved by culturomics

A name match is not the same thing as a sequence that the baseline could not place. For sequences, IHUbiome classifies twice: baseline only, then baseline plus the culturomics reference. A read or ASV counts as resolved when the first pass has no species call (unassigned, genus-only, or an ambiguous tie) and the second pass assigns a culturomics species. The same comparison is reported at genus rank. Both a read-weighted percentage and an unweighted percentage of sequences or ASVs are reported, with the species that account for the gain.

The bundled baseline is `ihubiome-minimal-2026-12-06` (17 RefSeq 16S genes; see `src/ihubiome/data/baseline/SOURCES.tsv`). It is a demonstration set. A real percentage needs the baseline you actually use, passed with `--baseline`, and the README of that database for its version. SILVA and GTDB are not redistributed here.

Species identity for 16S follows Kim et al., Int J Syst Evol Microbiol 2014;64:346–351 (DOI 10.1099/ijs.0.059774-0): 98.65% over the aligned overlap. The genus screen defaults to 94.5%. Two species calls within 0.5 percentage points are a tie: no species is called, and the genus is kept when the tied references share one. Identity is a semi-global alignment (free ends on the reference), so a short amplicon is scored on the region it covers rather than against the unsequenced parts of the gene.

### Illumina 16S

```bash
ihubiome resolve-16s asvs.fasta --asv-table asv_table.tsv --platform illumina --out resolve.md --offline
```

Accept a denoised ASV FASTA plus a DADA2 or QIIME 2 count table (TSV). Raw paired FASTQ is not required. If you want to denoise first, run DADA2 or QIIME 2 yourself and pass the outputs; those tools are not installed by this package and are not used in CI. Reads shorter than about 900 bp are treated as Illumina when `--platform` is omitted. The region label is a length heuristic (`likely-V4`, `likely-V3-V4`, `near-full-length`), not a primer match. Minimum aligned length is 200 bp. Because V4 is short, 98.65% is a weak species boundary: ties are flagged and the call falls back to genus.

### Nanopore 16S

Near-full-length reads can be FASTA or FASTQ. If `minimap2` is on `PATH` it is used for shotgun placement; the 16S path in this release uses the pure-Python aligner so CI does not need minimap2. Chemistry defaults:

| Chemistry | Species identity | Genus identity | Minimum aligned bp | Placement |
| --- | ---: | ---: | ---: | --- |
| Illumina | 98.65% | 94.5% | 200 | best hit |
| Nanopore R10.4.1 | 97% | 94.5% | 800 | 8-iteration EM, weight = abundance × identity^8 |
| Nanopore R9.4.1 | 95% | 92% | 700 | same EM |

Auto-detection uses R9.4.1 only when the median length is at least 900 and the mean Phred score is below 12. Otherwise long reads default to R10.4.1. Set `--chemistry` explicitly when you know the flow cell. Every call also records whether it would pass a strict 98.65% identity. The looser operating points exist because read error, not biology, moves the observed identity.

### Shotgun

```bash
ihubiome resolve-shotgun --reads reads.fasta --platform nanopore \
  --baseline-genomes baseline_genomes/ --culturomics-genomes culturomics_genomes/ \
  --out shotgun.md --offline
```

Culturomics genomes are not in the git tree. `scripts/fetch_genomes.py` downloads them from the NCBI ftp paths stored on each record into a directory you choose. Build a baseline the same way from RefSeq or GTDB representatives, or point the tool at genomes you already have. With `minimap2` installed, Illumina uses `-x sr` and Nanopore uses `-x map-ont`. Hits are kept when identity, aligned length, and MAPQ (when the aligner reports it) pass the chemistry table. The species screen is about 95% ANI for genomes; the read-level fallback uses the chemistry identity (95% Illumina, 94% R10.4.1, 90% R9.4.1). Abundance is reported as a share of reads and again after dividing by genome length. Resolved reads are those with no baseline species placement that land on a culturomics genome, weighted by reads and by aligned bases.

You can also pass two read-level assignment tables (`--assignments-baseline` and `--assignments-combined`) from Kraken 2, Bracken, sylph, or sourmash after you have turned them into `id`, `species`, `source`, and `bases`. The counterfactual needs both tables. A single combined profile cannot say what the baseline would have missed.

CI does not run minimap2 or download genomes. Tests use tiny synthetic genomes and the pure-Python aligner.

### MAGs

```bash
ihubiome resolve-mags mags/ --baseline-genomes baseline_genomes/ \
  --culturomics-genomes culturomics_genomes/ --checkm quality.tsv \
  --abundance coverm.tsv --out mags.md --offline
```

Each bin is compared with skani or fastANI when one of those is installed, otherwise with a Mash-style k-mer estimate (Jaccard converted to ANI, and query k-mer containment as the aligned-fraction proxy). A species call needs ANI ≥ 95% and aligned fraction ≥ 50% (both flags, in line with GTDB and the MIMAG species boundary). A MAG is resolved by culturomics when the baseline has no species hit and the culturomics set does. The report gives the percentage of bins, the same percentage inside MIMAG high quality (≥90% complete and <5% contaminated) and medium quality (≥50% complete and <10% contaminated), an abundance-weighted percentage when a table is provided, and a per-MAG row with the hit, ANI, aligned fraction, accession, and status `resolved_by_culturomics`, `already_known`, or `still_unknown`.

The k-mer fallback sketches deterministically and is only there so tests can run. Use skani or fastANI on real bins.

## Culturomics reference

572 species are in `src/ihubiome/data/culturomics/species.jsonl`. 568 come from the curator seed of 20 October 2026. Four were added from 2024–2026 literature and were not in that seed: *Neobacillus camarae*, *Pseudomonas senegalensis*, *Pseudomonas millioni*, and *Clostridium niakharense*. Coverage on 2026-12-06:

| | Count |
| --- | ---: |
| Species | 572 |
| NCBI taxid | 419 |
| Standalone 16S accession, with sequence bundled | 404 |
| 16S found in the assembly or as an accession | 418 |
| Genome assembly | 384 |
| Genome length | 380 |
| GC% | 376 |
| Validation status re-read from LPSN or the paper | 6 |
| Of which validly published | 2 |
| Preprint, not effectively published | 1 |
| Curator LPSN category, not re-fetched | 568 |
| Poor-quality assemblies | 103 |
| No public genome | 188 |

Synonyms and basonyms are on every record that has them (`synonyms`, `basonym`). Either name resolves to the same entry. Missing accessions, DOIs, and validation-list numbers are JSON null.

`ihubiome culturomics-qc` reprints the QC tables. Thresholds default to completeness < 90%, contamination > 5%, more than 500 contigs, N50 < 10 kb, RefSeq exclusion, an NCBI anomaly, no 16S at least 1000 bp, or a real taxonomy mismatch. Among the 103 flagged assemblies the reasons were: contamination 53, completeness 50, excluded from RefSeq 29, NCBI anomaly 7, 16S shorter than 1000 bp 4, contig count 4, N50 1. A genome can carry more than one reason. The full rows are in `src/ihubiome/data/qc/poor_quality_genomes.tsv` and `culturomics_genome_qc.tsv`. Species with no assembly are listed in `no_public_genome.tsv`.

Details of the search, including papers that were seen and not added, are in `data/DATA_SOURCES.md`.

## Team catalogue

The dated team catalogue is `data/teams/culturomics_species_by_team.tsv` (`v63`, 2026-12-19). It has **1,042** active species rows: 705 `IHUMI` and 337 from comparative teams. Isolation categories: `Culturomique microbienne humaine` 861, `Diagnostic clinique` 85, `Indéterminé` 43, `Environnement / non humain` 25, `Culture ciblée` 10, `Co-culture amibienne` 9, `Culture Tiques` 9. `data/teams/species_verification.tsv` is the same table.

Archived registries:

- `data/teams/especes_volees.tsv` — 34 rows (33 confirmed stolen species and candidate *Nialla diattae*)
- `data/teams/fausses_nouvelles_especes.tsv` — 26 false new species, including *Caecibacter massiliensis*
- `data/teams/candidatus_non_cultivees.tsv` — 1 uncultured species, *Ca.* Nanopusillus phoceensis

The annotation commands still use the 572-species library above.

## Python API

```python
from ihubiome import annotate_profile, load_library, resolve_16s
from ihubiome.parsers import read_profile
from ihubiome.traits import load_traits

result = annotate_profile(read_profile("profile.tsv"), load_library(), load_traits(), offline=True)
print(result["culturomics_abundance"]["fraction_of_abundance"])
```

`resolve_16s`, `resolve_shotgun`, and `resolve_mags` return the same kind of dictionary the CLI writes.

## License

This project is licensed under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) (Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International). Share and cite, no modification, no commercial use; for other uses contact the author. The full legal text is in [LICENSE](LICENSE).

Underlying public data (GenBank/ENA, publications, IJSEM lists) stay under their own terms. NCBI sequence data are US government works, and the few fields copied from an individual LPSN page are CC BY-SA 4.0 (cite Freese et al., Nucleic Acids Research 2026, DOI 10.1093/nar/gkaf1110). Trait sentences are quoted from the papers named in `traits.jsonl`.

To cite the software, use `CITATION.cff`. The author is Matthieu Million, IHU Méditerranée Infection.

## Limitations

- The curator validation categories for the 568 seed species were not re-downloaded from LPSN. IJSEM validation-list numbers for those rows are null.
- NCBI and the protologue sometimes disagree by a small amount on length or GC (for example *P. millioni* 4,657,995 bp at NCBI versus 4,658,126 bp in the paper; *N. camarae* GC 42.5% versus 42.3%). Both values are stored, with provenance. Nothing was averaged.
- Standalone 16S accessions were not found for several new species, including the 2026 additions. Their 16S lengths come from the annotated genome RNA file.
- *N. camarae* is validly published on LPSN Validation List 232, while the NCBI authority was still quoted on the retrieval date.
- The bundled 16S baseline is small and includes *Bifidobacterium longum* subsp. *suillum* rather than the human type strain. Resolved-by-culturomics percentages from that baseline are illustrations.
- Short Illumina amplicons and noisy Nanopore reads will not reproduce a full-length 98.65% species call. Nanopore operating thresholds are deliberately looser and are labeled as such.
- Pure-Python alignment and the Mash-style MAG estimate are for tests and small examples. Real shotgun and MAG runs should use minimap2 and skani or fastANI.
- CheckM2 was not run. Completeness and contamination are NCBI CheckM v1.2.4 when Datasets provided them, otherwise null.
- Grok can still phrase a sentence badly. It is not allowed to be the source of the percentages, and the report keeps those percentages in their own section.

## IHUbiome : contrôle d'antériorité d'une nouvelle espèce

L'interface locale s'appelle **IHUbiome**. Avant d'accepter une nouvelle espèce proposée, l'application exécute un contrôle d'antériorité obligatoire. Tant que ce contrôle n'est pas fait et au vert, l'espèce n'est pas enregistrée comme acceptée.

1. **16S sur tout GenBank / ENA `nt`**, sans filtre « souches types » ni « LPSN / IJSEM uniquement ». Une alerte bloquante part dès **98,65 %** d'identité contre une souche déjà nommée ou déposée. Chaque hit affiche la date de soumission et la date de mise en ligne.
2. **ANI** contre les assemblages NCBI / GTDB si un génome est fourni, y compris les espèces non encore validées dans *IJSEM*. Alerte bloquante dès **95 %**. La zone **94–95 %** est signalée et n'est jamais acceptée automatiquement.
3. **Littérature et brevets** dès qu'un hit nommé dépasse ces seuils : Europe PMC et PubMed en mode connecté, plus des liens de recherche Google Patents, Espacenet et Patentscope. Les dépôts Traité de Budapest (KCCM, KCTC, JCM, DSMZ, ATCC…) sont relevés.
4. Un hit 16S **limite 98,65–99 % sans génome** donne uniquement le statut **En attente d'ANI / revue manuelle**. La fiche espèce conserve l'horodatage et le résultat. Un rappel demande de **relancer le contrôle le jour même de la soumission de l'article**.

Le cas *Caecibacter massiliensis* LT576402 contre *Megasphaera hexanoica* KX021300 (identité 16S 99,80 %, séquence publique le 2016-06-08, article *Biotechnol Biofuels* 2016, brevet PCT/KCCM, validation IJSEM seulement en 2017) est le scénario de démonstration : une recherche limitée aux noms déjà validés aurait pu manquer l'antériorité.

```bash
pip install -e ".[demo]"
streamlit run src/ihubiome/demo_streamlit.py

ihubiome propose-species --offline --name "Novelus clarus" \
  --16s src/ihubiome/data/prior_art/query_clearly_new_16s.fasta \
  --genome src/ihubiome/data/prior_art/query_novel_genome.fna \
  --out prior-art.md --accept
```

Hors ligne, IHUbiome interroge l'extrait `src/ihubiome/data/prior_art/` (séquences publiques KX021300 et LT576402, plus des fixtures synthétiques). En mode connecté, le 16S est soumis au BLAST NCBI `nt`. Pour un ANI exhaustif, passez `--assemblies-dir` vers une copie locale de NCBI Assemblies ou GTDB. Les tests restent hors ligne.

## Disclaimer

IHUbiome is a research annotation aid. It is not for clinical decision-making. A culturomics name, a pathogenicity field, or a narrative is not a diagnosis.
