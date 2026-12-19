"""Prior-art gate for proposed new species. Offline fixtures only."""

from pathlib import Path

import pytest

from ihubiome.prior_art import (
    STATUS_BLOCKED,
    STATUS_CLEAR,
    STATUS_PENDING,
    load_nt_records,
    search_16s_all_nt,
)
from ihubiome.species_proposal import (
    ProposalGateError,
    accept_proposal,
    create_proposal,
    read_sequence_file,
    run_proposal_checks,
)

DATA = Path(__file__).resolve().parents[1] / "src" / "ihubiome" / "data" / "prior_art"


def _seq(name: str) -> str:
    return read_sequence_file(DATA / name)


def test_clearly_new_species_is_accepted(tmp_path: Path):
    proposal = create_proposal(
        "Novelus clarus",
        sequence_16s=_seq("query_clearly_new_16s.fasta"),
        genome=_seq("query_novel_genome.fna"),
        store=tmp_path,
    )
    run_proposal_checks(proposal, offline=True, store=tmp_path)
    assert proposal.status == STATUS_CLEAR
    assert proposal.prior_art_check is not None
    assert proposal.prior_art_check["can_accept"] is True
    assert proposal.prior_art_check["sixteen_s_type_strains_only"] is False
    assert proposal.prior_art_check["ran_at"]
    accepted = accept_proposal(proposal, tmp_path)
    assert accepted.accepted is True
    assert "soumission" in accepted.reminder_fr


def test_unpublished_16s_duplicate_is_blocked(tmp_path: Path):
    proposal = create_proposal(
        "Syntheticus novus",
        sequence_16s=_seq("query_unpublished_16s.fasta"),
        store=tmp_path,
    )
    run_proposal_checks(proposal, offline=True, store=tmp_path)
    assert proposal.status == STATUS_BLOCKED
    hits = proposal.prior_art_check["sixteen_s_hits"]
    unpublished = [hit for hit in hits if hit["identity"] >= 0.9865 and hit["ijsem_validated"] is False]
    assert unpublished, "un hit 16S ≥ 98,65 % non validé IJSEM doit être visible"
    assert unpublished[0]["submission_date"]
    assert unpublished[0]["public_release_date"]
    assert proposal.prior_art_check["literature_ran"] is True
    assert proposal.prior_art_check["patent_search_links"]["google_patents"]
    with pytest.raises(ProposalGateError, match="refuse"):
        accept_proposal(proposal, tmp_path)
    assert proposal.accepted is False


def test_caecibacter_hits_megasphaera_hexanoica_on_all_nt(tmp_path: Path):
    proposal = create_proposal(
        "Caecibacter massiliensis",
        sequence_16s=_seq("query_caecibacter_16s.fasta"),
        query_accession="LT576402.1",
        store=tmp_path,
    )
    run_proposal_checks(proposal, offline=True, store=tmp_path)
    assert proposal.status == STATUS_BLOCKED
    hits = {hit["accession"]: hit for hit in proposal.prior_art_check["sixteen_s_hits"]}
    assert "KX021300.1" in hits
    assert hits["KX021300.1"]["identity"] >= 0.9865
    assert hits["KX021300.1"]["public_release_date"] == "2016-06-08"
    assert hits["KX021300.1"]["submission_date"] == "2016-04-06"
    # Le clone non type doit rester visible : la recherche n'est pas filtrée souches types.
    assert "SYNENV0001.1" in hits
    assert hits["SYNENV0001.1"]["type_strain"] is False
    titles = " ".join(paper.get("title") or "" for paper in proposal.prior_art_check["literature_hits"])
    assert "Megasphaera" in titles or proposal.prior_art_check["literature_ran"]
    with pytest.raises(ProposalGateError):
        accept_proposal(proposal, tmp_path)


def test_ani_duplicate_is_blocked_even_if_unpublished(tmp_path: Path):
    proposal = create_proposal(
        "Duplicatus genomi",
        sequence_16s=_seq("query_clearly_new_16s.fasta"),
        genome=_seq("query_duplicate_genome.fna"),
        store=tmp_path,
    )
    run_proposal_checks(proposal, offline=True, store=tmp_path)
    assert proposal.status == STATUS_BLOCKED
    ani_hits = proposal.prior_art_check["ani_hits"]
    assert ani_hits[0]["ani"] >= 0.95
    assert ani_hits[0]["ijsem_validated"] is False
    with pytest.raises(ProposalGateError):
        accept_proposal(proposal, tmp_path)


def test_borderline_16s_without_genome_stays_pending(tmp_path: Path):
    proposal = create_proposal(
        "Borderlineus liminis",
        sequence_16s=_seq("query_borderline_16s.fasta"),
        store=tmp_path,
    )
    run_proposal_checks(proposal, offline=True, store=tmp_path)
    assert proposal.status == STATUS_PENDING
    best = max(proposal.prior_art_check["sixteen_s_hits"], key=lambda hit: hit["identity"])
    assert 0.9865 <= best["identity"] < 0.99
    assert proposal.prior_art_check["can_accept"] is False
    with pytest.raises(ProposalGateError, match="En attente"):
        accept_proposal(proposal, tmp_path)


def test_accept_refused_before_checks_run(tmp_path: Path):
    proposal = create_proposal(
        "Novelus clarus",
        sequence_16s=_seq("query_clearly_new_16s.fasta"),
        store=tmp_path,
    )
    with pytest.raises(ProposalGateError, match="n'a pas été exécuté"):
        accept_proposal(proposal, tmp_path)


def test_type_strain_only_filter_is_rejected():
    records = load_nt_records()
    with pytest.raises(ValueError, match="souches types"):
        search_16s_all_nt(_seq("query_caecibacter_16s.fasta"), records, type_strains_only=True)
