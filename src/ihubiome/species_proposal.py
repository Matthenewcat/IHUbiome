"""Parcours de proposition d'une nouvelle espèce dans IHUbiome.

Une espèce proposée n'est enregistrée comme acceptée que si le contrôle
d'antériorité a été exécuté et qu'il est au vert.
"""

from __future__ import annotations

import json
import uuid
from dataclasses import asdict, dataclass, field
from pathlib import Path

from ihubiome.align import clean_sequence
from ihubiome.parsers import read_fasta
from ihubiome.prior_art import (
    RESUBMISSION_REMINDER_FR,
    STATUS_CHECKS_REQUIRED,
    STATUS_CLEAR,
    STATUS_LABELS_FR,
    AssemblyRecord,
    NtRecord,
    PriorArtCheck,
    fetch_insdc_sequence,
    format_percent_fr,
    load_assemblies,
    load_nt_records,
    run_prior_art_check,
    utc_now,
)

DEFAULT_STORE_ENV = "IHUBIOME_STORE"


class ProposalGateError(RuntimeError):
    """Raised when IHUbiome refuses to accept a proposed new species."""


@dataclass
class SpeciesProposal:
    proposal_id: str
    proposed_name: str
    sequence_16s: str
    query_accession: str | None = None
    genome: str | None = None
    assembly_accession: str | None = None
    created_at: str = ""
    status: str = STATUS_CHECKS_REQUIRED
    accepted: bool = False
    accepted_at: str | None = None
    prior_art_check: dict | None = None
    reminder_fr: str = RESUBMISSION_REMINDER_FR
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        payload = asdict(self)
        payload["status_label_fr"] = STATUS_LABELS_FR.get(self.status, self.status)
        return payload


def default_store(path: Path | None = None) -> Path:
    if path is not None:
        return path
    import os

    env = os.environ.get(DEFAULT_STORE_ENV)
    if env:
        return Path(env)
    return Path.home() / ".local" / "share" / "ihubiome" / "proposals"


def _proposal_path(store: Path, proposal_id: str) -> Path:
    return store / f"{proposal_id}.json"


def save_proposal(proposal: SpeciesProposal, store: Path) -> Path:
    store.mkdir(parents=True, exist_ok=True)
    path = _proposal_path(store, proposal.proposal_id)
    path.write_text(json.dumps(proposal.to_dict(), indent=2, ensure_ascii=False) + "\n")
    return path


def load_proposal(proposal_id: str, store: Path) -> SpeciesProposal:
    path = _proposal_path(store, proposal_id)
    if not path.exists():
        raise FileNotFoundError(f"Proposition introuvable : {proposal_id}")
    payload = json.loads(path.read_text())
    payload.pop("status_label_fr", None)
    return SpeciesProposal(**payload)


def read_sequence_file(path: Path) -> str:
    records = read_fasta(path)
    if records:
        return clean_sequence(records[0].sequence)
    return clean_sequence(path.read_text())


def resolve_16s_query(
    *,
    sequence: str | None = None,
    fasta_path: Path | None = None,
    accession: str | None = None,
    offline: bool = True,
    nt_records: list[NtRecord] | None = None,
) -> tuple[str, str | None]:
    if fasta_path is not None:
        return read_sequence_file(fasta_path), accession
    if sequence:
        return clean_sequence(sequence), accession
    if not accession:
        raise ValueError("Fournissez une séquence 16S, un fichier FASTA ou une accession INSDC.")
    pool = nt_records if nt_records is not None else (load_nt_records() if offline else [])
    for record in pool:
        if record.accession == accession or record.accession.split(".")[0] == accession.split(".")[0]:
            return record.sequence, accession
    if offline:
        raise ValueError(
            f"Accession {accession} absente de l'extrait nt hors ligne. Relancez en mode connecté ou fournissez la séquence."
        )
    fetched, _meta = fetch_insdc_sequence(accession)
    return clean_sequence(fetched), accession


def resolve_genome(
    *,
    genome: str | None = None,
    fasta_path: Path | None = None,
) -> str | None:
    if fasta_path is not None:
        return read_sequence_file(fasta_path)
    if genome:
        return clean_sequence(genome)
    return None


def create_proposal(
    proposed_name: str,
    *,
    sequence_16s: str,
    query_accession: str | None = None,
    genome: str | None = None,
    assembly_accession: str | None = None,
    store: Path | None = None,
) -> SpeciesProposal:
    if not proposed_name.strip():
        raise ValueError("Le nom proposé est obligatoire.")
    proposal = SpeciesProposal(
        proposal_id=uuid.uuid4().hex[:12],
        proposed_name=proposed_name.strip(),
        sequence_16s=clean_sequence(sequence_16s),
        query_accession=query_accession,
        genome=clean_sequence(genome) if genome else None,
        assembly_accession=assembly_accession,
        created_at=utc_now(),
        status=STATUS_CHECKS_REQUIRED,
        accepted=False,
        notes=[
            "IHUbiome n'accepte pas une nouvelle espèce tant que le contrôle d'antériorité n'est pas exécuté et au vert."
        ],
    )
    if store is not None:
        save_proposal(proposal, store)
    return proposal


def run_proposal_checks(
    proposal: SpeciesProposal,
    *,
    offline: bool = True,
    nt_records: list[NtRecord] | None = None,
    assemblies: list[AssemblyRecord] | None = None,
    nt_fasta: Path | None = None,
    assemblies_dir: Path | None = None,
    store: Path | None = None,
) -> SpeciesProposal:
    records = nt_records
    if records is None and nt_fasta is not None:
        meta = nt_fasta.with_name("nt_metadata.json")
        records = load_nt_records(nt_fasta, meta if meta.exists() else None)
    pool = assemblies
    if pool is None and assemblies_dir is not None:
        meta = assemblies_dir / "assemblies_metadata.json"
        pool = load_assemblies(assemblies_dir, meta if meta.exists() else None)
    check: PriorArtCheck = run_prior_art_check(
        proposal.sequence_16s,
        genome=proposal.genome,
        query_accession=proposal.query_accession,
        nt_records=records,
        assemblies=pool,
        offline=offline,
    )
    proposal.prior_art_check = check.to_dict()
    proposal.status = check.status
    proposal.accepted = False
    proposal.accepted_at = None
    proposal.reminder_fr = check.reminder_fr
    if store is not None:
        save_proposal(proposal, store)
    return proposal


def accept_proposal(proposal: SpeciesProposal, store: Path | None = None) -> SpeciesProposal:
    check = proposal.prior_art_check
    if not check:
        raise ProposalGateError(
            "IHUbiome refuse d'accepter cette nouvelle espèce : le contrôle d'antériorité "
            "obligatoire n'a pas été exécuté."
        )
    if check.get("status") != STATUS_CLEAR or not check.get("can_accept"):
        label = check.get("status_label_fr") or proposal.status
        reasons = " ".join(check.get("reasons") or [])
        raise ProposalGateError(
            f"IHUbiome refuse d'accepter « {proposal.proposed_name} » : {label}. {reasons} "
            f"{RESUBMISSION_REMINDER_FR}"
        )
    proposal.status = STATUS_CLEAR
    proposal.accepted = True
    proposal.accepted_at = utc_now()
    proposal.notes.append(
        f"Contrôle d'antériorité au vert le {check.get('ran_at')}. {RESUBMISSION_REMINDER_FR}"
    )
    if store is not None:
        save_proposal(proposal, store)
    return proposal


def proposal_report_fr(proposal: SpeciesProposal) -> str:
    check = proposal.prior_art_check or {}
    lines = [
        "# IHUbiome — proposition d'espèce",
        "",
        f"Nom proposé : {proposal.proposed_name}",
        f"Identifiant : {proposal.proposal_id}",
        f"Statut : {STATUS_LABELS_FR.get(proposal.status, proposal.status)}",
        f"Acceptée : {'oui' if proposal.accepted else 'non'}",
        "",
        "## Contrôle d'antériorité",
        "",
    ]
    if not check:
        lines.append("Le contrôle obligatoire n'a pas encore été exécuté. L'espèce ne peut pas être acceptée.")
        lines.append("")
        lines.append(proposal.reminder_fr)
        return "\n".join(lines) + "\n"
    lines.append(f"Horodatage : {check.get('ran_at')}")
    lines.append(f"Résultat : {check.get('status_label_fr')}")
    lines.append(f"Portée 16S : {check.get('sixteen_s_scope')} (filtre souches types : non)")
    if check.get("ani_ran"):
        lines.append(f"Portée ANI : {check.get('ani_scope')}")
    else:
        lines.append("ANI : non exécuté (aucun génome fourni)")
    lines.append("")
    for reason in check.get("reasons") or []:
        lines.append(f"- {reason}")
    lines.append("")
    lines.append("### Hits 16S nt")
    lines.append("")
    for hit in check.get("sixteen_s_hits") or []:
        if hit.get("identity", 0) < 0.90:
            continue
        lines.append(
            f"- {hit.get('species') or 'sans nom'} | {hit.get('accession')} | "
            f"identité {format_percent_fr(hit.get('identity') or 0)} | soumission {hit.get('submission_date')} | "
            f"mise en ligne {hit.get('public_release_date')} | "
            f"IJSEM {'oui' if hit.get('ijsem_validated') else 'non'} | "
            f"souche type {'oui' if hit.get('type_strain') else 'non'}"
        )
    if check.get("ani_hits"):
        lines.append("")
        lines.append("### Hits ANI")
        lines.append("")
        for hit in check["ani_hits"][:10]:
            lines.append(
                f"- {hit.get('species')} | {hit.get('accession')} | ANI {format_percent_fr(hit.get('ani') or 0)} | "
                f"IJSEM {'oui' if hit.get('ijsem_validated') else 'non'}"
            )
    if check.get("literature_ran"):
        lines.append("")
        lines.append("### Littérature et brevets")
        lines.append("")
        for paper in check.get("literature_hits") or []:
            kind = "taxonomique" if paper.get("taxonomic") else "non taxonomique"
            lines.append(f"- [{kind}] {paper.get('title')} ({paper.get('journal')}, {paper.get('year')})")
        for patent in check.get("patent_hits") or []:
            lines.append(f"- [brevet] {patent.get('publication')} — {patent.get('title')}")
        links = check.get("patent_search_links") or {}
        for label, url in links.items():
            lines.append(f"- Recherche {label} : {url}")
        if check.get("budapest_deposits"):
            lines.append("- Dépôts Traité de Budapest repérés : " + ", ".join(check["budapest_deposits"]))
    lines.append("")
    lines.append(check.get("reminder_fr") or proposal.reminder_fr)
    lines.append("")
    return "\n".join(lines)
