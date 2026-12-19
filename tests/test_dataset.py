"""Integrity checks for the bundled culturomics reference."""

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "ihubiome" / "data"
SPECIES = DATA / "culturomics" / "species.jsonl"
ACC = re.compile(r"^(?:[A-Z]{1,3}_?\d{5,8}|[A-Z]{4,6}\d{8,})$")
ASSEMBLY = re.compile(r"^GC[AF]_\d+\.\d+$")
FORBIDDEN = {"identifiant", "preuves_IHU", "categorie_METAGX", "doublon", "METAGX", "souche_type_METAGX"}


def _records():
    return [json.loads(line) for line in SPECIES.read_text().splitlines() if line.strip()]


def test_library_has_seed_additions_and_no_internal_columns():
    records = _records()
    names = {record["name"] for record in records}
    assert len(records) >= 572
    assert len(names) == len(records)
    assert "Neobacillus camarae" in names
    assert "Pseudomonas senegalensis" in names
    assert "Pseudomonas millioni" in names
    assert "Clostridium niakharense" in names
    assert "Sporosarcina massiliensis" not in names
    additions = [record for record in records if record["included_because"] == "literature_addition_2026"]
    assert {record["name"] for record in additions} == {
        "Neobacillus camarae",
        "Pseudomonas senegalensis",
        "Pseudomonas millioni",
        "Clostridium niakharense",
    }
    by_name = {record["name"]: record for record in records}
    neo = by_name["Neobacillus camarae"]
    assert neo["validation_status"] == "validly published"
    assert neo["validation_list"] == "Validation List no. 232"
    assert neo["validation_list_doi"] == "10.1099/ijsem.0.007303"
    assert neo["validation_status_verified"] is True
    assert neo["genome_assembly_accession"]
    assert ASSEMBLY.match(neo["genome_assembly_accession"])
    pseudo = by_name["Pseudomonas senegalensis"]
    assert pseudo["validation_status"] == "effectively published, not validly published"
    assert pseudo["genome_wgs_accession"].startswith("JBUCKV")
    assert by_name["Pseudomonas millioni"]["protologue_doi"] == "10.1016/j.nmni.2026.101846"
    clostridium = by_name["Clostridium niakharense"]
    assert clostridium["validation_status"] == "preprint (not yet effectively published)"
    assert clostridium["protologue_doi"] == "10.21203/rs.3.rs-11088235/v1"
    assert clostridium["genome_wgs_accession"].startswith("JBSVQM")
    allo = by_name["Allofournierella massiliensis"]
    assert "Fournierella massiliensis" in allo["synonyms"] or allo.get("basonym") == "Fournierella massiliensis"
    assert allo["basonym_status"] == "validly published, illegitimate name"
    assert allo["rrna_16s_accession"] == "LN846908"
    millionella = by_name["Millionella massiliensis"]
    assert millionella["validation_status"] == "effectively published, not validly published"
    assert millionella["protologue_doi"] == "10.1016/j.nmni.2016.11.016"
    assert "pioneer" in (millionella.get("etymology") or "")
    for record in records:
        blob = json.dumps(record)
        for forbidden in FORBIDDEN:
            assert forbidden not in record
        assert "METAGX" not in blob
        if record.get("rrna_16s_accession"):
            assert ACC.match(record["rrna_16s_accession"])
        if record.get("genome_assembly_accession"):
            assert ASSEMBLY.match(record["genome_assembly_accession"])
        assert record["name"]
        assert record.get("retrieved")


def test_qc_tables_match_the_library():
    records = _records()
    with (DATA / "qc" / "culturomics_genome_qc.tsv").open() as handle:
        qc_rows = list(csv.DictReader(handle, delimiter="\t"))
    with (DATA / "qc" / "poor_quality_genomes.tsv").open() as handle:
        poor_rows = list(csv.DictReader(handle, delimiter="\t"))
    with (DATA / "qc" / "no_public_genome.tsv").open() as handle:
        missing = list(csv.DictReader(handle, delimiter="\t"))
    genomes = [record for record in records if record.get("genome_assembly_accession")]
    assert len(qc_rows) == len(genomes)
    assert {row["species"] for row in poor_rows} <= {row["species"] for row in qc_rows}
    assert len(missing) + len(qc_rows) == len(records)
    for row in qc_rows:
        if row["checkm_completeness"]:
            assert float(row["checkm_completeness"]) <= 100
        if row["total_length_bp"]:
            assert int(row["total_length_bp"]) > 100000
    assert all(row["poor_quality"] in {"True", "true", "1"} or row["reasons"] for row in poor_rows)


TEAMS = ROOT / "data" / "teams"
CATALOGUE_COLUMNS = [
    "team",
    "id_all",
    "id_culturomics",
    "culturomics_flag",
    "species",
    "type_strain",
    "16S_accession",
    "date_16S_deposit",
    "date_source",
    "genome_accession",
    "validation_status",
    "reference_doi",
    "culturomics_justification",
    "date_certain",
    "doi_announcement",
    "year_announcement",
    "doi_full_description",
    "year_full_description",
    "doi_validation_list",
    "year_validation_list",
    "doi_other",
    "first_article_date",
    "article_title",
    "article_journal",
    "article_pmid",
    "affiliation",
    "article_16s_accession",
    "ena_first_public",
    "verification_status",
    "verification_note",
    "article_type_strain",
    "accession_comparison",
    "sample_source",
    "whole_sample_cultured",
    "lpsn_standing",
    "csur_url",
    "csur_sku",
    "csur_strain",
    "csur_type_strain",
    "csur_16s",
    "csur_genome",
    "csur_source",
    "csur_country",
    "csur_reference",
    "csur_other_collections",
]
ISOLATION_COUNTS = {
    "Culturomique microbienne humaine": 861,
    "Diagnostic clinique": 85,
    "Indéterminé": 43,
    "Environnement / non humain": 25,
    "Culture ciblée": 10,
    "Co-culture amibienne": 9,
    "Culture Tiques": 9,
}


def _tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def test_v63_team_catalogue_and_registries():
    columns, rows = _tsv(TEAMS / "culturomics_species_by_team.tsv")
    verify_columns, verify_rows = _tsv(TEAMS / "species_verification.tsv")
    assert columns == verify_columns
    assert rows == verify_rows
    assert all(column in columns for column in CATALOGUE_COLUMNS)
    assert "categorie_isolement" in columns
    assert len(rows) == 1042
    assert sum(1 for row in rows if row["team"] == "IHUMI") == 705
    assert sum(1 for row in rows if row["team"] != "IHUMI") == 337
    isolation = {}
    for row in rows:
        isolation[row["categorie_isolement"]] = isolation.get(row["categorie_isolement"], 0) + 1
        assert row["team"]
        assert row["species"]
        assert row["culturomics_flag"] in {"yes", "no", "ambiguous"}
    assert isolation == ISOLATION_COUNTS
    names = {row["species"] for row in rows}
    assert "Caecibacter massiliensis" not in names
    assert "Candidatus Nanopusillus phoceensis" not in names

    stolen_columns, stolen = _tsv(TEAMS / "especes_volees.tsv")
    assert len(stolen) == 34
    assert stolen_columns[:1] == ["nom_IHU"]
    assert {"auteurs_concurrents", "equipe_institution", "ville", "pays"} <= set(stolen_columns)
    candidates = [row for row in stolen if row["statut"] == "candidate_a_verifier"]
    assert [row["nom_IHU"] for row in candidates] == ["Nialla diattae"]
    confirmed = [row for row in stolen if row["statut"] != "candidate_a_verifier"]
    assert len(confirmed) == 33
    for row in confirmed:
        assert row["auteurs_concurrents"]
        assert row["equipe_institution"]
        assert row["ville"]
        assert row["pays"]

    false_columns, false_rows = _tsv(TEAMS / "fausses_nouvelles_especes.tsv")
    assert len(false_rows) == 26
    assert {"auteurs_concurrents", "equipe_institution", "ville", "pays", "doi_validation"} <= set(
        false_columns
    )
    assert false_rows[-1]["nom_propose_IHU"] == "Caecibacter massiliensis"
    for row in false_rows:
        assert row["auteurs_concurrents"]
        assert row["equipe_institution"]
        assert row["ville"]
        assert row["pays"]
        assert row["doi_validation"]

    candidatus_columns, candidatus = _tsv(TEAMS / "candidatus_non_cultivees.tsv")
    assert len(candidatus) == 1
    assert candidatus[0]["nom_candidatus"] == "Candidatus Nanopusillus phoceensis"
    assert candidatus[0]["doi"] == "10.1016/j.isci.2024.109488"
    assert "doi" in candidatus_columns
