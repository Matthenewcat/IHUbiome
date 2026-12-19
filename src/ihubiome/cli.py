"""Command line interface."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from ihubiome import __version__
from ihubiome.annotate import annotate_profile
from ihubiome.classify16s import Reference16S
from ihubiome.culturomics import load_library
from ihubiome.mags import GenomeSketch, apply_quality_table, load_mag_dir, resolve_mags
from ihubiome.parsers import read_asv_table, read_fasta, read_fastq, read_profile
from ihubiome.qc import QcThresholds, poor_quality_reasons
from ihubiome.report import write_reports
from ihubiome.resolve16s import resolve_16s
from ihubiome.shotgun import load_genome_dir, resolve_assignment_tables, resolve_shotgun
from ihubiome.species_proposal import (
    ProposalGateError,
    accept_proposal,
    create_proposal,
    default_store,
    load_proposal,
    proposal_report_fr,
    resolve_16s_query,
    resolve_genome,
    run_proposal_checks,
    save_proposal,
)
from ihubiome.traits import load_traits

DATA = Path(__file__).resolve().parent / "data"


def _sequences_with_counts(fasta: Path, table: Path | None, sample: str | None):
    from ihubiome.parsers import SequenceRecord

    records = read_fastq(fasta) if fasta.suffix.lower() in {".fastq", ".fq"} else read_fasta(fasta)
    if table is None:
        return records
    counts = read_asv_table(table, sample)
    return [
        SequenceRecord(record.seq_id, record.sequence, counts.get(record.seq_id, 0.0), record.quality)
        for record in records
    ]


def _load_16s_fasta(path: Path, source: str) -> list[Reference16S]:
    refs = []
    for record in read_fasta(path):
        parts = record.seq_id.split("|")
        accession = parts[0]
        species = parts[1] if len(parts) > 1 else accession
        refs.append(Reference16S.build(accession, record.sequence, species, source, accession))
    return refs


def _baseline_meta() -> tuple[str, str]:
    coverage = DATA / "culturomics" / "coverage.json"
    if coverage.exists():
        payload = json.loads(coverage.read_text())
        return payload.get("baseline_name", "ihubiome-minimal"), payload.get("retrieved", "unknown")
    return "ihubiome-minimal", "unknown"


def cmd_annotate(args: argparse.Namespace) -> None:
    library = load_library()
    traits = load_traits()
    counts = read_profile(args.profile, args.sample)
    result = annotate_profile(counts, library, traits, offline=args.offline, model=args.model)
    write_reports(result, args.out)
    print(f"wrote {args.out}")


def cmd_resolve_16s(args: argparse.Namespace) -> None:
    records = _sequences_with_counts(args.fasta, args.asv_table, args.sample)
    baseline_path = args.baseline or (DATA / "baseline" / "minimal_16s.fasta")
    cult_path = args.culturomics_fasta or (DATA / "culturomics" / "type_16s.fasta")
    name, version = _baseline_meta()
    if args.baseline:
        name, version = f"user:{args.baseline}", "user-supplied"
    result = resolve_16s(
        records,
        _load_16s_fasta(baseline_path, "baseline"),
        _load_16s_fasta(cult_path, "culturomics"),
        platform=args.platform,
        chemistry=args.chemistry,
        region=args.region,
        baseline_name=name,
        baseline_version=version,
    )
    result["input_type"] = "16s"
    result["disclaimer"] = "This report is not for clinical decision-making."
    if not args.no_narrative:
        from ihubiome.grok import explain

        result["narrative"] = explain(result, lambda name: {"name": name}, offline=args.offline, model=args.model)
    write_reports(result, args.out)
    print(f"wrote {args.out}")


def cmd_resolve_shotgun(args: argparse.Namespace) -> None:
    if args.assignments_baseline and args.assignments_combined:
        def rows(path: Path):
            with path.open() as handle:
                return list(csv.DictReader(handle, delimiter="\t"))

        result = resolve_assignment_tables(rows(args.assignments_baseline), rows(args.assignments_combined))
    else:
        reads = _sequences_with_counts(args.reads, None, None)
        result = resolve_shotgun(
            reads,
            load_genome_dir(args.baseline_genomes, "baseline"),
            load_genome_dir(args.culturomics_genomes, "culturomics"),
            platform=args.platform,
            chemistry=args.chemistry,
            mapper=args.mapper,
        )
    result["input_type"] = "shotgun"
    result["disclaimer"] = "This report is not for clinical decision-making."
    if not args.no_narrative:
        from ihubiome.grok import explain

        result["narrative"] = explain(result, lambda name: {"name": name}, offline=args.offline, model=args.model)
    write_reports(result, args.out)
    print(f"wrote {args.out}")


def cmd_resolve_mags(args: argparse.Namespace) -> None:
    mags = load_mag_dir(args.mag_dir)
    if args.checkm:
        with args.checkm.open() as handle:
            quality = list(csv.DictReader(handle, delimiter="\t"))
        mags = apply_quality_table(mags, quality)
    if args.abundance:
        with args.abundance.open() as handle:
            abundance_rows = list(csv.DictReader(handle, delimiter="\t"))
        mags = apply_quality_table(mags, abundance_rows)

    def sketches(directory: Path, source: str) -> list[GenomeSketch]:
        genomes = []
        for genome in load_genome_dir(directory, source):
            genomes.append(GenomeSketch(genome.genome_id, genome.species, source, None, genome.sequence))
        return genomes

    result = resolve_mags(
        mags,
        sketches(args.baseline_genomes, "baseline"),
        sketches(args.culturomics_genomes, "culturomics"),
        min_ani=args.min_ani,
        min_aligned_fraction=args.min_af,
    )
    result["input_type"] = "mags"
    result["disclaimer"] = "This report is not for clinical decision-making."
    if not args.no_narrative:
        from ihubiome.grok import explain

        result["narrative"] = explain(result, lambda name: {"name": name}, offline=args.offline, model=args.model)
    write_reports(result, args.out)
    print(f"wrote {args.out}")


def cmd_qc(args: argparse.Namespace) -> None:
    path = args.table or (DATA / "qc" / "culturomics_genome_qc.tsv")
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    thresholds = QcThresholds(args.min_completeness, args.max_contamination, args.max_contigs, args.min_n50)
    poor = []
    for row in rows:
        reasons = poor_quality_reasons(row, thresholds)
        row["reasons"] = ";".join(reasons)
        row["poor_quality"] = bool(reasons)
        if reasons:
            poor.append(row)
    no_genome = DATA / "qc" / "no_public_genome.tsv"
    n_missing = 0
    if no_genome.exists():
        with no_genome.open() as handle:
            n_missing = max(0, sum(1 for _ in handle) - 1)
    print(f"genomes {len(rows)}")
    print(f"poor_quality {len(poor)}")
    print(f"no_public_genome {n_missing}")
    for row in poor:
        print(f"{row['species']}\t{row['assembly_accession']}\t{row['reasons']}")
    if args.out:
        args.out.write_text(json.dumps({"n_genomes": len(rows), "n_poor": len(poor), "poor": poor}, indent=2) + "\n")


def cmd_propose_species(args: argparse.Namespace) -> None:
    store = default_store(args.store)
    sequence, accession = resolve_16s_query(
        sequence=args.sequence,
        fasta_path=args.sixteen_s,
        accession=args.accession,
        offline=args.offline,
    )
    genome = resolve_genome(fasta_path=args.genome)
    proposal = create_proposal(
        args.name,
        sequence_16s=sequence,
        query_accession=accession,
        genome=genome,
        assembly_accession=args.assembly,
        store=store,
    )
    run_proposal_checks(
        proposal,
        offline=args.offline,
        nt_fasta=args.nt_fasta,
        assemblies_dir=args.assemblies_dir,
        store=store,
    )
    gate_error = None
    if args.accept:
        try:
            accept_proposal(proposal, store)
        except ProposalGateError as exc:
            gate_error = exc
    report = proposal_report_fr(proposal)
    args.out.write_text(report)
    json_path = args.out.with_suffix(".json")
    json_path.write_text(json.dumps(proposal.to_dict(), indent=2, ensure_ascii=False) + "\n")
    print(report)
    print(f"wrote {args.out}")
    if gate_error is not None:
        print(str(gate_error), file=sys.stderr)
        raise SystemExit(2) from gate_error


def cmd_accept_species(args: argparse.Namespace) -> None:
    store = default_store(args.store)
    proposal = load_proposal(args.proposal_id, store)
    try:
        accept_proposal(proposal, store)
    except ProposalGateError as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(2) from exc
    report = proposal_report_fr(proposal)
    if args.out:
        args.out.write_text(report)
    print(report)
    save_proposal(proposal, store)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="ihubiome", description="IHUbiome: annotate microbiome profiles with a culturomics reference.")
    parser.add_argument("--version", action="version", version=f"IHUbiome {__version__}")
    shared = argparse.ArgumentParser(add_help=False)
    shared.add_argument("--offline", action="store_true", help="Do not call external APIs (Grok, BLAST nt, Europe PMC)")
    shared.add_argument("--model", default=None, help="Grok model name (default grok-4.7 or IHUBIOME_MODEL)")
    sub = parser.add_subparsers(dest="command", required=True)

    annotate = sub.add_parser("annotate", parents=[shared], help="Annotate a taxonomic profile")
    annotate.add_argument("profile", type=Path)
    annotate.add_argument("--out", type=Path, required=True)
    annotate.add_argument("--sample", default=None)
    annotate.set_defaults(func=cmd_annotate)

    resolve = sub.add_parser("resolve-16s", parents=[shared], help="16S resolved-by-culturomics fraction")
    resolve.add_argument("fasta", type=Path)
    resolve.add_argument("--asv-table", type=Path)
    resolve.add_argument("--sample", default=None)
    resolve.add_argument("--platform", choices=["illumina", "nanopore"])
    resolve.add_argument("--chemistry", default=None)
    resolve.add_argument("--region", default=None)
    resolve.add_argument("--baseline", type=Path)
    resolve.add_argument("--culturomics-fasta", type=Path)
    resolve.add_argument("--out", type=Path, required=True)
    resolve.add_argument("--no-narrative", action="store_true")
    resolve.set_defaults(func=cmd_resolve_16s)

    shotgun = sub.add_parser("resolve-shotgun", parents=[shared], help="Shotgun resolved-by-culturomics fraction")
    shotgun.add_argument("--reads", type=Path)
    shotgun.add_argument("--platform", choices=["illumina", "nanopore"], default="illumina")
    shotgun.add_argument("--chemistry", default=None)
    shotgun.add_argument("--baseline-genomes", type=Path)
    shotgun.add_argument("--culturomics-genomes", type=Path)
    shotgun.add_argument("--assignments-baseline", type=Path)
    shotgun.add_argument("--assignments-combined", type=Path)
    shotgun.add_argument("--mapper", choices=["auto", "python", "minimap2"], default="auto")
    shotgun.add_argument("--out", type=Path, required=True)
    shotgun.add_argument("--no-narrative", action="store_true")
    shotgun.set_defaults(func=cmd_resolve_shotgun)

    mags = sub.add_parser("resolve-mags", parents=[shared], help="MAG resolved-by-culturomics fraction")
    mags.add_argument("mag_dir", type=Path)
    mags.add_argument("--baseline-genomes", type=Path, required=True)
    mags.add_argument("--culturomics-genomes", type=Path, required=True)
    mags.add_argument("--checkm", type=Path)
    mags.add_argument("--abundance", type=Path)
    mags.add_argument("--min-ani", type=float, default=0.95)
    mags.add_argument("--min-af", type=float, default=0.50)
    mags.add_argument("--out", type=Path, required=True)
    mags.add_argument("--no-narrative", action="store_true")
    mags.set_defaults(func=cmd_resolve_mags)

    qc = sub.add_parser("culturomics-qc", help="Show genome QC flags")
    qc.add_argument("--table", type=Path)
    qc.add_argument("--min-completeness", type=float, default=90.0)
    qc.add_argument("--max-contamination", type=float, default=5.0)
    qc.add_argument("--max-contigs", type=int, default=500)
    qc.add_argument("--min-n50", type=int, default=10_000)
    qc.add_argument("--out", type=Path)
    qc.set_defaults(func=cmd_qc)

    propose = sub.add_parser(
        "propose-species",
        parents=[shared],
        help="Contrôle d'antériorité IHUbiome avant d'accepter une nouvelle espèce",
    )
    propose.add_argument("--name", required=True, help="Nom d'espèce proposé")
    propose.add_argument("--16s", dest="sixteen_s", type=Path, help="FASTA 16S")
    propose.add_argument("--sequence", default=None, help="Séquence 16S brute")
    propose.add_argument("--accession", default=None, help="Accession INSDC 16S")
    propose.add_argument("--genome", type=Path, help="FASTA du génome ou de l'assemblage")
    propose.add_argument("--assembly", default=None, help="Accession d'assemblage, informative")
    propose.add_argument("--nt-fasta", type=Path, help="Copie locale de GenBank/ENA nt")
    propose.add_argument("--assemblies-dir", type=Path, help="Répertoire d'assemblages NCBI/GTDB")
    propose.add_argument("--store", type=Path, help="Dossier des fiches de proposition")
    propose.add_argument("--out", type=Path, required=True)
    propose.add_argument("--accept", action="store_true", help="Accepter seulement si les contrôles sont au vert")
    propose.set_defaults(func=cmd_propose_species)

    accept = sub.add_parser("accept-species", help="Accepter une proposition déjà contrôlée")
    accept.add_argument("--proposal-id", required=True)
    accept.add_argument("--store", type=Path)
    accept.add_argument("--out", type=Path)
    accept.set_defaults(func=cmd_accept_species)
    return parser


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        args.func(args)
    except (FileNotFoundError, ValueError, RuntimeError) as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(2) from exc
