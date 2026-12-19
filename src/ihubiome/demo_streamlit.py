"""Interface locale IHUbiome. Installer avec `pip install -e '.[demo]'` puis `streamlit run src/ihubiome/demo_streamlit.py`."""

from __future__ import annotations

import tempfile
from pathlib import Path

import streamlit as st

from ihubiome.annotate import annotate_profile
from ihubiome.culturomics import load_library
from ihubiome.parsers import read_profile
from ihubiome.prior_art import RESUBMISSION_REMINDER_FR, STATUS_LABELS_FR, format_percent_fr
from ihubiome.report import to_markdown
from ihubiome.species_proposal import (
    ProposalGateError,
    SpeciesProposal,
    accept_proposal,
    create_proposal,
    default_store,
    proposal_report_fr,
    resolve_genome,
    run_proposal_checks,
)
from ihubiome.traits import load_traits

DATA = Path(__file__).resolve().parent / "data" / "prior_art"

EXAMPLES = {
    "Saisie manuelle": {"name": "", "accession": "", "sixteen": None, "genome": None},
    "Espèce clairement nouvelle (acceptée si les contrôles sont au vert)": {
        "name": "Novelus clarus",
        "accession": "",
        "sixteen": "query_clearly_new_16s.fasta",
        "genome": "query_novel_genome.fna",
    },
    "Cas Caecibacter massiliensis vs Megasphaera hexanoica (bloqué)": {
        "name": "Caecibacter massiliensis",
        "accession": "LT576402.1",
        "sixteen": "query_caecibacter_16s.fasta",
        "genome": None,
    },
    "Doublon 16S non validé IJSEM (bloqué)": {
        "name": "Syntheticus novus",
        "accession": "",
        "sixteen": "query_unpublished_16s.fasta",
        "genome": None,
    },
    "Hit 16S limite sans génome (en attente d'ANI)": {
        "name": "Borderlineus liminis",
        "accession": "",
        "sixteen": "query_borderline_16s.fasta",
        "genome": None,
    },
    "Doublon ANI ≥ 95 % (bloqué)": {
        "name": "Duplicatus genomi",
        "accession": "",
        "sixteen": "query_clearly_new_16s.fasta",
        "genome": "query_duplicate_genome.fna",
    },
}

PATENT_LABELS = {
    "google_patents": "Google Patents",
    "espacenet": "Espacenet",
    "patentscope": "Patentscope",
}


def _read_fasta_seq(name: str) -> str:
    return "".join(
        line.strip()
        for line in (DATA / name).read_text().splitlines()
        if line and not line.startswith(">")
    )


def _write_upload(upload) -> Path:
    tmp = Path(tempfile.mkdtemp()) / upload.name
    tmp.write_bytes(upload.getvalue())
    return tmp


def _annotation_tab() -> None:
    st.subheader("Annotation d'un profil")
    st.caption("Correspondance hors ligne avec la bibliothèque de culturomique. Pas un outil clinique.")
    upload = st.file_uploader("Profil taxonomique (TSV)", type=["tsv", "txt", "csv"], key="profile")
    if upload is None:
        st.write("Colonnes : `taxon` et `abundance`. Les synonymes comme Fournierella massiliensis sont résolus.")
        return
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / upload.name
        path.write_bytes(upload.getvalue())
        result = annotate_profile(read_profile(path, None), load_library(), load_traits(), offline=True)
    abundance = result["culturomics_abundance"]["fraction_of_abundance"]
    st.metric("Abondance dans les taxons de culturomique", "inconnu" if abundance is None else f"{abundance:.1%}")
    st.markdown(to_markdown(result))


def _format_when(value: str | None) -> str:
    if not value:
        return "date inconnue"
    return value.replace("T", " ").replace("Z", " UTC")


def _block_message(status: str) -> str:
    if status == "pending_ani_manual_review":
        return "Acceptation bloquée : en attente d'ANI / revue manuelle. Une nouvelle espèce n'est jamais acceptée automatiquement dans ce cas."
    if status == "ani_gray_zone":
        return "Acceptation bloquée : ANI dans la zone grise 94–95 %. Revue manuelle obligatoire."
    if status == "blocked":
        return "Acceptation bloquée : antériorité ou doublon détecté."
    if status == "checks_required":
        return "Acceptation bloquée : le contrôle d'antériorité n'a pas été exécuté."
    return "Acceptation bloquée : les contrôles doivent être au vert."


def _proposal_tab() -> None:
    st.subheader("Proposer une nouvelle espèce")
    st.write(
        "IHUbiome n'accepte une nouvelle espèce qu'après le contrôle d'antériorité obligatoire : "
        "BLAST 16S sur tout GenBank / ENA nt (pas seulement les souches types ni LPSN), "
        "ANI sur les assemblages NCBI / GTDB y compris les espèces non encore validées IJSEM, "
        "puis littérature et brevets si un hit nommé dépasse le seuil."
    )
    st.info(RESUBMISSION_REMINDER_FR)

    demo = st.selectbox("Jeu d'exemple", list(EXAMPLES), key="example_choice")
    example = EXAMPLES[demo]
    name = st.text_input(
        "Nom d'espèce proposé",
        value=example["name"],
        placeholder="Genre epithet",
        key=f"name_{demo}",
    )
    accession = st.text_input(
        "Accession INSDC 16S (optionnel)",
        value=example["accession"],
        placeholder="optionnel, par exemple LT576402",
        key=f"acc_{demo}",
    )
    sixteen_s = st.file_uploader(
        "Séquence 16S (FASTA) — ou utilisez un jeu d'exemple",
        type=["fa", "fasta", "fna", "txt"],
        key="sixteen",
    )
    genome = st.file_uploader(
        "Génome ou assemblage (FASTA, optionnel)",
        type=["fa", "fasta", "fna"],
        key="genome",
    )
    offline = st.checkbox(
        "Mode hors ligne : extrait nt de démonstration (KX021300, LT576402, clones non types)",
        value=True,
    )
    if example["sixteen"]:
        st.caption(
            f"Jeu d'exemple chargé : 16S `{example['sixteen']}`"
            + (f", génome `{example['genome']}`" if example["genome"] else ", sans génome")
            + "."
        )

    sequence = _read_fasta_seq(example["sixteen"]) if example["sixteen"] else None
    genome_seq = _read_fasta_seq(example["genome"]) if example["genome"] else None
    query_accession = accession.strip() or None
    if sixteen_s is not None:
        sequence = resolve_genome(fasta_path=_write_upload(sixteen_s))
    if genome is not None:
        genome_seq = resolve_genome(fasta_path=_write_upload(genome))

    run = st.button("Lancer le contrôle d'antériorité", type="primary")
    if run:
        if not name or not sequence:
            st.error("Indiquez un nom proposé et une séquence 16S (ou un jeu d'exemple).")
            return
        store = default_store()
        proposal = create_proposal(
            name,
            sequence_16s=sequence,
            query_accession=query_accession,
            genome=genome_seq,
            store=store,
        )
        try:
            run_proposal_checks(proposal, offline=offline, store=store)
        except (RuntimeError, ValueError) as exc:
            st.error(str(exc))
            return
        st.session_state["ihubiome_proposal"] = proposal.to_dict()
        st.session_state["ihubiome_store"] = str(store)

    payload = st.session_state.get("ihubiome_proposal")
    if not payload:
        st.write("Aucun contrôle n'a encore été exécuté. L'espèce ne peut pas être acceptée.")
        return

    payload = dict(payload)
    payload.pop("status_label_fr", None)
    proposal = SpeciesProposal(**payload)
    check = proposal.prior_art_check or {}
    st.markdown(f"**Statut :** {STATUS_LABELS_FR.get(proposal.status, proposal.status)}")
    if check.get("ran_at"):
        st.write(f"Contrôle exécuté le {_format_when(check['ran_at'])}")
    for reason in check.get("reasons") or []:
        if proposal.status == "clear":
            st.success(reason)
        elif proposal.status in {"pending_ani_manual_review", "ani_gray_zone"}:
            st.warning(reason)
        else:
            st.error(reason)

    hits = [hit for hit in check.get("sixteen_s_hits") or [] if hit.get("identity", 0) >= 0.90]
    st.markdown("**Hits 16S sur nt (toutes les séquences, y compris non types)**")
    if hits:
        st.dataframe(
            [
                {
                    "Espèce": hit.get("species"),
                    "Accession": hit.get("accession"),
                    "Identité": format_percent_fr(hit.get("identity") or 0),
                    "Soumission": hit.get("submission_date"),
                    "Mise en ligne": hit.get("public_release_date"),
                    "Souche type": "oui" if hit.get("type_strain") else "non",
                    "Validé IJSEM": "oui" if hit.get("ijsem_validated") else "non",
                    "Souche": hit.get("strain"),
                }
                for hit in hits
            ],
            hide_index=True,
        )
    else:
        st.write("Aucun hit 16S ≥ 90 % dans la base interrogée.")

    if check.get("ani_ran"):
        st.markdown("**Hits ANI (assemblages, y compris non validés IJSEM)**")
        ani_hits = [hit for hit in check.get("ani_hits") or [] if (hit.get("ani") or 0) >= 0.94]
        if ani_hits:
            st.dataframe(
                [
                    {
                        "Espèce": hit.get("species"),
                        "Assemblage": hit.get("accession"),
                        "ANI": format_percent_fr(hit.get("ani") or 0),
                        "Validé IJSEM": "oui" if hit.get("ijsem_validated") else "non",
                        "Zone grise 94–95 %": "oui" if hit.get("gray_zone") else "non",
                    }
                    for hit in ani_hits
                ],
                hide_index=True,
            )
        else:
            st.write("Aucun hit ANI ≥ 94 % contre les assemblages interrogés, y compris les espèces non validées IJSEM.")
    else:
        if proposal.status == "pending_ani_manual_review":
            st.write("ANI non exécuté : aucun génome n'a été fourni. Un hit 16S limite reste alors en attente d'ANI / revue manuelle.")
        else:
            st.write("ANI non exécuté : aucun génome n'a été fourni.")

    if check.get("literature_ran"):
        st.markdown("**Littérature et brevets**")
        for paper in check.get("literature_hits") or []:
            kind = "article taxonomique" if paper.get("taxonomic") else "article non taxonomique"
            st.write(f"- {kind} : {paper.get('title')} ({paper.get('journal')}, {paper.get('year')})")
        for patent in check.get("patent_hits") or []:
            st.write(f"- brevet {patent.get('publication')} : {patent.get('title')}")
        for key, url in (check.get("patent_search_links") or {}).items():
            st.markdown(f"- [{PATENT_LABELS.get(key, key)}]({url})")
        if check.get("budapest_deposits"):
            st.write("Dépôts Traité de Budapest : " + ", ".join(check["budapest_deposits"]))

    st.warning(proposal.reminder_fr)
    can_accept = bool(check.get("can_accept")) and proposal.status == "clear" and not proposal.accepted
    if proposal.accepted:
        st.success(
            f"IHUbiome a accepté {proposal.proposed_name} le {_format_when(proposal.accepted_at)}. "
            "Relancez le contrôle le jour de la soumission."
        )
    elif st.button("Accepter la nouvelle espèce", disabled=not can_accept):
        store = Path(st.session_state.get("ihubiome_store") or default_store())
        try:
            accept_proposal(proposal, store)
            st.session_state["ihubiome_proposal"] = proposal.to_dict()
            st.rerun()
        except ProposalGateError as exc:
            st.error(str(exc))
    elif not can_accept:
        st.error(_block_message(proposal.status))
    with st.expander("Fiche espèce"):
        st.code(proposal_report_fr(proposal))


def main() -> None:
    st.set_page_config(page_title="IHUbiome", layout="wide")
    st.title("IHUbiome")
    st.caption(
        "Application de l'IHU Méditerranée Infection pour l'annotation de microbiotes "
        "et le contrôle d'antériorité des nouvelles espèces. Pas un outil clinique."
    )
    tab_proposal, tab_annotation = st.tabs(["Nouvelle espèce", "Annotation"])
    with tab_proposal:
        _proposal_tab()
    with tab_annotation:
        _annotation_tab()


if __name__ == "__main__":
    main()
