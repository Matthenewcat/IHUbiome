"""Contrôle d'antériorité avant d'accepter une nouvelle espèce proposée.

Le BLAST 16S porte sur tout nt (GenBank / ENA), sans filtre « souches types »
ni « LPSN / IJSEM uniquement ». L'ANI compare le génome aux assemblages NCBI /
GTDB, y compris les espèces non encore validement publiées. Un hit nommé
déclenche la recherche de littérature et de brevets.
"""

from __future__ import annotations

import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from pathlib import Path

from ihubiome.align import clean_sequence, sequence_identity
from ihubiome.mags import compare as compare_ani
from ihubiome.names import binomial
from ihubiome.parsers import read_fasta
from ihubiome.thresholds import SPECIES_16S_IDENTITY, SPECIES_ANI

DATA_DIR = Path(__file__).resolve().parent / "data" / "prior_art"
NT_FASTA = DATA_DIR / "nt_snapshot.fasta"
NT_METADATA = DATA_DIR / "nt_metadata.json"
ASSEMBLIES_DIR = DATA_DIR / "assemblies"
ASSEMBLIES_METADATA = DATA_DIR / "assemblies_metadata.json"
LITERATURE_FIXTURE = DATA_DIR / "literature.json"

# Kim et al. 2014 species boundary, already used elsewhere in the package.
SIXTEEN_S_SPECIES = SPECIES_16S_IDENTITY
# Hits between the species cutoff and 99% without a genome stay in manual review.
SIXTEEN_S_BORDERLINE_HIGH = 0.99
ANI_SPECIES = SPECIES_ANI
ANI_GRAY_LOW = 0.94
MIN_16S_ALIGNED_BP = 200

STATUS_CHECKS_REQUIRED = "checks_required"
STATUS_CLEAR = "clear"
STATUS_BLOCKED = "blocked"
STATUS_PENDING = "pending_ani_manual_review"
STATUS_ANI_GRAY = "ani_gray_zone"

STATUS_LABELS_FR = {
    STATUS_CHECKS_REQUIRED: "Contrôles d'antériorité non exécutés",
    STATUS_CLEAR: "Contrôles au vert",
    STATUS_BLOCKED: "Bloqué : antériorité ou doublon détecté",
    STATUS_PENDING: "En attente d'ANI / revue manuelle",
    STATUS_ANI_GRAY: "Zone grise ANI 94–95 % : revue manuelle",
}

RESUBMISSION_REMINDER_FR = (
    "Relancez le contrôle d'antériorité IHUbiome le jour même de la soumission "
    "de l'article, afin de détecter les séquences, génomes ou brevets sortis "
    "d'embargo entre l'isolement et la soumission."
)

BUDAPEST_IDA = (
    "KCCM",
    "KCTC",
    "JCM",
    "DSMZ",
    "DSM",
    "ATCC",
    "CSUR",
    "CCUG",
    "LMG",
    "NCTC",
    "CIP",
    "CECT",
    "NBRC",
    "KFCC",
    "KACC",
)

_IDA_RE = re.compile(
    r"\b(" + "|".join(BUDAPEST_IDA) + r")\b[\s:_-]*[A-Z]{0,3}\s*\d+[A-Z]?",
    re.IGNORECASE,
)
_USER_AGENT = "IHUbiome-prior-art/0.1 (research; mailto:matthieumillion@gmail.com)"


@dataclass(frozen=True)
class NtRecord:
    accession: str
    sequence: str
    species: str
    strain: str
    type_strain: bool
    named_or_deposited: bool
    ijsem_validated: bool
    submission_date: str
    public_release_date: str
    source: str
    title: str = ""
    budapest_ida: tuple[str, ...] = ()


@dataclass(frozen=True)
class AssemblyRecord:
    accession: str
    sequence: str
    species: str
    strain: str
    ijsem_validated: bool
    named_or_deposited: bool
    source: str


@dataclass
class SixteenSHit:
    accession: str
    species: str
    strain: str
    identity: float
    aligned_bp: int
    type_strain: bool
    named_or_deposited: bool
    ijsem_validated: bool
    submission_date: str
    public_release_date: str
    source: str
    title: str = ""
    budapest_ida: tuple[str, ...] = ()

    @property
    def blocking(self) -> bool:
        return (
            self.identity >= SIXTEEN_S_SPECIES
            and self.aligned_bp >= MIN_16S_ALIGNED_BP
            and self.named_or_deposited
        )


@dataclass
class AniHit:
    accession: str
    species: str
    strain: str
    ani: float
    aligned_fraction: float
    method: str
    ijsem_validated: bool
    named_or_deposited: bool
    source: str

    @property
    def blocking(self) -> bool:
        return self.ani >= ANI_SPECIES and self.named_or_deposited

    @property
    def gray_zone(self) -> bool:
        return ANI_GRAY_LOW <= self.ani < ANI_SPECIES


@dataclass
class PriorArtCheck:
    ran_at: str
    status: str
    status_label_fr: str
    can_accept: bool
    sixteen_s_scope: str
    sixteen_s_type_strains_only: bool
    sixteen_s_hits: list[dict] = field(default_factory=list)
    ani_scope: str | None = None
    ani_ran: bool = False
    ani_hits: list[dict] = field(default_factory=list)
    ani_gray_zone: bool = False
    literature_ran: bool = False
    literature_hits: list[dict] = field(default_factory=list)
    patent_hits: list[dict] = field(default_factory=list)
    patent_search_links: dict[str, str] = field(default_factory=dict)
    budapest_deposits: list[str] = field(default_factory=list)
    reasons: list[str] = field(default_factory=list)
    reminder_fr: str = RESUBMISSION_REMINDER_FR
    query_accession: str | None = None
    genome_provided: bool = False

    def to_dict(self) -> dict:
        return asdict(self)


def utc_now() -> str:
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _http_get(url: str, timeout: int = 60) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def _http_post(url: str, data: dict[str, str], timeout: int = 60) -> bytes:
    encoded = urllib.parse.urlencode(data).encode()
    request = urllib.request.Request(
        url,
        data=encoded,
        headers={"User-Agent": _USER_AGENT, "Content-Type": "application/x-www-form-urlencoded"},
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def load_nt_records(
    fasta_path: Path | None = None,
    metadata_path: Path | None = None,
) -> list[NtRecord]:
    fasta_path = fasta_path or NT_FASTA
    if metadata_path is None:
        sibling = fasta_path.with_name("nt_metadata.json")
        metadata_path = sibling if sibling.exists() else (NT_METADATA if fasta_path == NT_FASTA else None)
    metadata = json.loads(metadata_path.read_text()) if metadata_path and metadata_path.exists() else {"records": {}}
    records_meta = metadata.get("records") or {}
    loaded: list[NtRecord] = []
    for record in read_fasta(fasta_path):
        accession = record.seq_id.split("|")[0]
        meta = records_meta.get(accession) or records_meta.get(accession.split(".")[0]) or {}
        species = str(meta.get("species") or "")
        strain = str(meta.get("strain") or "")
        named = bool(meta.get("named_or_deposited", bool(species or strain)))
        loaded.append(
            NtRecord(
                accession=accession,
                sequence=clean_sequence(record.sequence),
                species=species,
                strain=strain,
                type_strain=bool(meta.get("type_strain", False)),
                named_or_deposited=named,
                ijsem_validated=bool(meta.get("ijsem_validated", False)),
                submission_date=str(meta.get("submission_date") or "unknown"),
                public_release_date=str(meta.get("public_release_date") or "unknown"),
                source=str(meta.get("source") or "nt"),
                title=str(meta.get("title") or record.seq_id),
                budapest_ida=tuple(meta.get("budapest_ida") or ()),
            )
        )
    return loaded


def load_assemblies(
    directory: Path | None = None,
    metadata_path: Path | None = None,
) -> list[AssemblyRecord]:
    directory = directory or ASSEMBLIES_DIR
    if metadata_path is None:
        sibling = directory / "assemblies_metadata.json"
        metadata_path = sibling if sibling.exists() else (ASSEMBLIES_METADATA if directory == ASSEMBLIES_DIR else None)
    metadata = json.loads(metadata_path.read_text()) if metadata_path and metadata_path.exists() else {"records": {}}
    records_meta = metadata.get("records") or {}
    loaded: list[AssemblyRecord] = []
    if not directory.exists():
        return loaded
    paths = sorted(directory.glob("*.fna")) + sorted(directory.glob("*.fa")) + sorted(directory.glob("*.fasta"))
    for path in paths:
        sequence = "".join(line.strip() for line in path.read_text().splitlines() if line and not line.startswith(">"))
        accession = path.stem
        meta = records_meta.get(accession) or {}
        species = str(meta.get("species") or accession)
        strain = str(meta.get("strain") or "")
        loaded.append(
            AssemblyRecord(
                accession=str(meta.get("assembly_accession") or accession),
                sequence=clean_sequence(sequence),
                species=species,
                strain=strain,
                ijsem_validated=bool(meta.get("ijsem_validated", False)),
                named_or_deposited=bool(meta.get("named_or_deposited", bool(species or strain))),
                source=str(meta.get("source") or "assemblies"),
            )
        )
    return loaded


def search_16s_all_nt(
    query: str,
    records: list[NtRecord],
    *,
    query_accession: str | None = None,
    type_strains_only: bool = False,
) -> list[SixteenSHit]:
    """Search every nt record. ``type_strains_only`` is rejected: prior-art must see all of nt."""
    if type_strains_only:
        raise ValueError(
            "Le contrôle d'antériorité IHUbiome refuse le filtre « souches types uniquement ». "
            "La recherche 16S doit porter sur tout GenBank / ENA nt."
        )
    cleaned = clean_sequence(query)
    hits: list[SixteenSHit] = []
    self_keys = set()
    if query_accession:
        self_keys.add(query_accession)
        self_keys.add(query_accession.split(".")[0])
    for record in records:
        if record.accession in self_keys or record.accession.split(".")[0] in self_keys:
            continue
        identity, _matches, aligned = sequence_identity(cleaned, record.sequence)
        if aligned < MIN_16S_ALIGNED_BP:
            continue
        hits.append(
            SixteenSHit(
                accession=record.accession,
                species=record.species,
                strain=record.strain,
                identity=identity,
                aligned_bp=aligned,
                type_strain=record.type_strain,
                named_or_deposited=record.named_or_deposited,
                ijsem_validated=record.ijsem_validated,
                submission_date=record.submission_date,
                public_release_date=record.public_release_date,
                source=record.source,
                title=record.title,
                budapest_ida=record.budapest_ida,
            )
        )
    hits.sort(key=lambda hit: hit.identity, reverse=True)
    return hits


def search_ani_assemblies(query_genome: str, assemblies: list[AssemblyRecord]) -> list[AniHit]:
    hits: list[AniHit] = []
    for assembly in assemblies:
        ani, aligned, method = compare_ani(query_genome, assembly.sequence)
        hits.append(
            AniHit(
                accession=assembly.accession,
                species=assembly.species,
                strain=assembly.strain,
                ani=ani,
                aligned_fraction=aligned,
                method=method,
                ijsem_validated=assembly.ijsem_validated,
                named_or_deposited=assembly.named_or_deposited,
                source=assembly.source,
            )
        )
    hits.sort(key=lambda hit: hit.ani, reverse=True)
    return hits


def patent_search_links(query: str) -> dict[str, str]:
    encoded = urllib.parse.quote(query)
    return {
        "google_patents": f"https://patents.google.com/?q={encoded}",
        "espacenet": f"https://worldwide.espacenet.com/patent/search?q={encoded}",
        "patentscope": f"https://patentscope.wipo.int/search/en/result.jsf?query={encoded}",
    }


def format_percent_fr(value: float) -> str:
    return f"{value * 100:.2f} %".replace(".", ",")


def budapest_mentions(*texts: str) -> list[str]:
    found: list[str] = []
    for text in texts:
        for match in _IDA_RE.finditer(text or ""):
            token = re.sub(r"\s+", " ", match.group(0).strip())
            if token not in found:
                found.append(token)
    numbered_idas = {re.split(r"[\s:_-]", item, maxsplit=1)[0].upper() for item in found}
    for text in texts:
        for ida in BUDAPEST_IDA:
            if ida in numbered_idas:
                continue
            if re.search(rf"\b{ida}\b", text or "", re.IGNORECASE) and ida not in found:
                found.append(ida)
    return found


def _offline_literature(names: list[str]) -> tuple[list[dict], list[dict]]:
    payload = json.loads(LITERATURE_FIXTURE.read_text()) if LITERATURE_FIXTURE.exists() else {}
    papers: list[dict] = []
    patents: list[dict] = []
    queries = payload.get("queries") or {}
    patent_map = payload.get("patents") or {}
    for name in names:
        for key, rows in queries.items():
            if key.casefold() in name.casefold() or name.casefold() in key.casefold():
                papers.extend(rows)
        for key, rows in patent_map.items():
            if key.casefold() in name.casefold() or name.casefold() in key.casefold():
                patents.extend(rows)
    return papers, patents


def search_europe_pmc(query: str, page_size: int = 8) -> list[dict]:
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
        + urllib.parse.urlencode({"query": query, "format": "json", "pageSize": str(page_size)})
    )
    payload = json.loads(_http_get(url).decode())
    hits = []
    for row in payload.get("resultList", {}).get("result", []):
        journal = str(row.get("journalTitle") or "")
        hits.append(
            {
                "source": "europepmc",
                "pmid": row.get("pmid"),
                "doi": row.get("doi"),
                "title": row.get("title"),
                "journal": journal,
                "year": row.get("pubYear"),
                "taxonomic": "syst" in journal.casefold() or "ijsem" in journal.casefold(),
            }
        )
    return hits


def search_pubmed(query: str, retmax: int = 8) -> list[dict]:
    search_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": query, "retmax": str(retmax), "retmode": "json"}
    )
    ids = json.loads(_http_get(search_url).decode()).get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []
    summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "id": ",".join(ids), "retmode": "json"}
    )
    summary = json.loads(_http_get(summary_url).decode()).get("result", {})
    hits = []
    for pmid in ids:
        row = summary.get(pmid) or {}
        journal = str(row.get("fulljournalname") or row.get("source") or "")
        hits.append(
            {
                "source": "pubmed",
                "pmid": pmid,
                "doi": next((item.get("value") for item in row.get("articleids") or [] if item.get("idtype") == "doi"), None),
                "title": row.get("title"),
                "journal": journal,
                "year": str(row.get("pubdate") or "")[:4],
                "taxonomic": "syst" in journal.casefold(),
            }
        )
    return hits


def literature_and_patents(names: list[str], *, offline: bool) -> tuple[list[dict], list[dict], dict[str, str]]:
    unique = [name for name in dict.fromkeys(names) if name]
    query = " OR ".join(f'"{name}"' for name in unique) if unique else ""
    links = patent_search_links(" ".join(unique)) if unique else {}
    if not unique:
        return [], [], links
    if offline:
        papers, patents = _offline_literature(unique)
        return papers, patents, links
    papers: list[dict] = []
    errors: list[str] = []
    try:
        papers.extend(search_europe_pmc(query))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, KeyError) as exc:
        errors.append(f"Europe PMC: {exc}")
    try:
        papers.extend(search_pubmed(query))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, KeyError) as exc:
        errors.append(f"PubMed: {exc}")
    if errors and not papers:
        papers.append({"source": "error", "title": "; ".join(errors), "taxonomic": False})
    # Les brevets n'ont pas d'API libre unique : les liens pré-construits sont le livrable.
    return papers, [], links


def fetch_insdc_sequence(accession: str) -> tuple[str, dict]:
    fasta_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    )
    fasta = _http_get(fasta_url).decode()
    sequence = "".join(line.strip() for line in fasta.splitlines() if line and not line.startswith(">"))
    if not sequence:
        raise ValueError(f"Séquence INSDC introuvable pour {accession}")
    summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "nuccore", "term": accession, "retmode": "json"}
    )
    ids = json.loads(_http_get(summary_url).decode()).get("esearchresult", {}).get("idlist", [])
    meta = {
        "accession": accession,
        "submission_date": "unknown",
        "public_release_date": "unknown",
        "title": fasta.splitlines()[0][1:] if fasta.startswith(">") else accession,
    }
    if ids:
        esummary = json.loads(
            _http_get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
                + urllib.parse.urlencode({"db": "nuccore", "id": ids[0], "retmode": "json"})
            ).decode()
        )
        row = esummary.get("result", {}).get(ids[0], {})
        meta["submission_date"] = str(row.get("createdate") or "unknown").replace("/", "-")
        meta["public_release_date"] = str(row.get("updatedate") or meta["submission_date"]).replace("/", "-")
        meta["title"] = row.get("title") or meta["title"]
        meta["species"] = row.get("organism") or ""
    try:
        ena_url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(
            {
                "accession": accession.split(".")[0],
                "result": "sequence",
                "fields": "accession,first_public,last_updated,strain,scientific_name,description",
                "format": "json",
            }
        )
        ena_rows = json.loads(_http_get(ena_url).decode())
        if ena_rows:
            meta["public_release_date"] = ena_rows[0].get("first_public") or meta["public_release_date"]
            meta["strain"] = ena_rows[0].get("strain") or ""
            meta["species"] = ena_rows[0].get("scientific_name") or meta.get("species") or ""
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, IndexError):
        pass
    return sequence, meta


def blast_nt_ncbi(sequence: str, *, hitlist: int = 40, poll_seconds: int = 8, timeout_seconds: int = 600) -> list[SixteenSHit]:
    """BLASTN against NCBI nt. Used when IHUbiome is online and no local nt dump is supplied."""
    put = _http_post(
        "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
        {
            "CMD": "Put",
            "PROGRAM": "blastn",
            "DATABASE": "nt",
            "QUERY": sequence,
            "HITLIST_SIZE": str(hitlist),
            "MEGABLAST": "on",
        },
    ).decode(errors="replace")
    rid_match = re.search(r"^RID = (\S+)", put, re.MULTILINE)
    if not rid_match:
        raise RuntimeError("NCBI BLAST n'a pas renvoyé de RID. Le contrôle 16S nt n'est pas exécuté.")
    rid = rid_match.group(1)
    deadline = time.time() + timeout_seconds
    xml_text = ""
    while time.time() < deadline:
        time.sleep(poll_seconds)
        status_page = _http_get(
            "https://blast.ncbi.nlm.nih.gov/Blast.cgi?"
            + urllib.parse.urlencode({"CMD": "Get", "RID": rid, "FORMAT_OBJECT": "SearchInfo"})
        ).decode(errors="replace")
        if "Status=WAITING" in status_page:
            continue
        if "Status=FAILED" in status_page:
            raise RuntimeError("NCBI BLAST a échoué. L'espèce proposée ne peut pas être acceptée.")
        if "Status=UNKNOWN" in status_page:
            raise RuntimeError("NCBI BLAST RID inconnu. Relancez le contrôle d'antériorité.")
        if "Status=READY" in status_page:
            xml_text = _http_get(
                "https://blast.ncbi.nlm.nih.gov/Blast.cgi?"
                + urllib.parse.urlencode({"CMD": "Get", "RID": rid, "FORMAT_TYPE": "XML"})
            ).decode(errors="replace")
            break
    if not xml_text:
        raise RuntimeError("NCBI BLAST a dépassé le délai. Le contrôle 16S nt est incomplet.")
    return _parse_blast_xml(xml_text)


def _parse_blast_xml(xml_text: str) -> list[SixteenSHit]:
    root = ET.fromstring(xml_text)
    hits: list[SixteenSHit] = []
    for hit in root.findall(".//Hit"):
        accession = (hit.findtext("Hit_accession") or hit.findtext("Hit_id") or "").split("|")[-1]
        title = hit.findtext("Hit_def") or ""
        hsp = hit.find("Hit_hsps/Hsp")
        if hsp is None:
            continue
        identity_pct = float(hsp.findtext("Hsp_identity") or 0)
        align_len = int(float(hsp.findtext("Hsp_align-len") or 0))
        identity = identity_pct / align_len if align_len else 0.0
        species = binomial(title) if title else ""
        named = bool(species) and "uncultured" not in title.casefold()
        hits.append(
            SixteenSHit(
                accession=accession,
                species=species,
                strain="",
                identity=identity,
                aligned_bp=align_len,
                type_strain="type strain" in title.casefold(),
                named_or_deposited=named or bool(accession),
                ijsem_validated=False,
                submission_date="unknown",
                public_release_date="unknown",
                source="NCBI BLAST nt",
                title=title,
            )
        )
    hits.sort(key=lambda item: item.identity, reverse=True)
    return hits


def enrich_hit_dates(hits: list[SixteenSHit]) -> list[SixteenSHit]:
    enriched: list[SixteenSHit] = []
    for hit in hits[:15]:
        if hit.submission_date != "unknown" and hit.public_release_date != "unknown":
            enriched.append(hit)
            continue
        try:
            _sequence, meta = fetch_insdc_sequence(hit.accession)
            hit.submission_date = str(meta.get("submission_date") or hit.submission_date)
            hit.public_release_date = str(meta.get("public_release_date") or hit.public_release_date)
            if meta.get("species") and not hit.species:
                hit.species = str(meta["species"])
            if meta.get("strain"):
                hit.strain = str(meta["strain"])
        except (urllib.error.URLError, TimeoutError, ValueError, json.JSONDecodeError):
            pass
        enriched.append(hit)
        time.sleep(0.35)
    enriched.extend(hits[15:])
    return enriched


def evaluate_gate(
    *,
    sixteen_s_hits: list[SixteenSHit],
    ani_hits: list[AniHit] | None,
    genome_provided: bool,
    literature_ran: bool,
    literature_hits: list[dict],
    patent_hits: list[dict],
) -> tuple[str, list[str]]:
    reasons: list[str] = []
    blocking_16s = [hit for hit in sixteen_s_hits if hit.blocking]
    high_16s = [hit for hit in blocking_16s if hit.identity >= SIXTEEN_S_BORDERLINE_HIGH]
    borderline_16s = [
        hit for hit in blocking_16s if SIXTEEN_S_SPECIES <= hit.identity < SIXTEEN_S_BORDERLINE_HIGH
    ]
    blocking_ani = [hit for hit in (ani_hits or []) if hit.blocking]
    gray_ani = [hit for hit in (ani_hits or []) if hit.gray_zone]
    named_needed = bool(blocking_16s or blocking_ani)

    if named_needed and not literature_ran:
        reasons.append("La vérification littérature et brevets n'a pas été exécutée alors qu'un hit nommé dépasse le seuil.")
        return STATUS_CHECKS_REQUIRED, reasons

    if blocking_ani:
        best = blocking_ani[0]
        reasons.append(
            f"ANI {format_percent_fr(best.ani)} ≥ 95 % contre {best.species} ({best.accession}), "
            f"y compris si l'espèce n'est pas encore validée IJSEM."
        )
        return STATUS_BLOCKED, reasons

    if high_16s:
        best = high_16s[0]
        reasons.append(
            f"Identité 16S {format_percent_fr(best.identity)} ≥ 99 % contre {best.species or best.accession} "
            f"({best.accession}), soumission {best.submission_date}, mise en ligne {best.public_release_date}."
        )
        if not best.ijsem_validated:
            reasons.append(
                f"{best.species or best.accession} n'est pas validé IJSEM, mais la séquence est déjà nommée ou déposée dans nt."
            )
        return STATUS_BLOCKED, reasons

    if borderline_16s and not genome_provided:
        best = borderline_16s[0]
        reasons.append(
            f"Hit 16S limite {format_percent_fr(best.identity)} (98,65–99 %) contre {best.species or best.accession} "
            f"sans génome : statut « En attente d'ANI / revue manuelle », jamais accepté automatiquement."
        )
        return STATUS_PENDING, reasons

    if borderline_16s and genome_provided:
        best = borderline_16s[0]
        reasons.append(
            f"Identité 16S {format_percent_fr(best.identity)} ≥ 98,65 % contre {best.species or best.accession}. "
            "L'ANI n'a pas confirmé un doublon ≥ 95 %, revue manuelle obligatoire."
        )
        return STATUS_PENDING, reasons

    if gray_ani:
        best = gray_ani[0]
        reasons.append(
            f"ANI {format_percent_fr(best.ani)} dans la zone grise 94–95 % contre {best.species} ({best.accession})."
        )
        return STATUS_ANI_GRAY, reasons

    if literature_hits or patent_hits:
        reasons.append("Une publication ou un brevet antérieur a été trouvé pour un hit nommé.")
        # Sequence thresholds were not crossed; literature alone does not block a clearly distant 16S.
    reasons.append("Aucun hit 16S ≥ 98,65 % ni ANI ≥ 95 % sur une souche nommée ou déposée.")
    return STATUS_CLEAR, reasons


def run_prior_art_check(
    sequence_16s: str,
    *,
    genome: str | None = None,
    query_accession: str | None = None,
    nt_records: list[NtRecord] | None = None,
    assemblies: list[AssemblyRecord] | None = None,
    offline: bool = True,
    sixteen_s_hits_override: list[SixteenSHit] | None = None,
) -> PriorArtCheck:
    if not clean_sequence(sequence_16s):
        raise ValueError("Une séquence 16S ou une accession INSDC est obligatoire pour le contrôle d'antériorité.")

    if sixteen_s_hits_override is not None:
        hits = sixteen_s_hits_override
        scope = "injected_hits"
    elif nt_records is not None:
        hits = search_16s_all_nt(sequence_16s, nt_records, query_accession=query_accession)
        scope = "local_nt_all_records"
    elif offline:
        hits = search_16s_all_nt(sequence_16s, load_nt_records(), query_accession=query_accession)
        scope = "bundled_nt_demo_all_records"
    else:
        hits = enrich_hit_dates(blast_nt_ncbi(sequence_16s))
        scope = "ncbi_blast_nt_all_records"

    genome_provided = bool(genome and clean_sequence(genome))
    ani_hits: list[AniHit] | None = None
    ani_scope = None
    if genome_provided:
        pool = assemblies if assemblies is not None else load_assemblies()
        if not pool:
            raise RuntimeError(
                "Un génome a été fourni mais aucun assemblage NCBI / GTDB n'est disponible pour l'ANI. "
                "L'espèce proposée ne peut pas être acceptée."
            )
        ani_hits = search_ani_assemblies(genome or "", pool)
        ani_scope = "ncbi_assemblies_gtdb_including_unpublished"

    named_hits = [hit for hit in hits if hit.blocking]
    named_ani = [hit for hit in (ani_hits or []) if hit.blocking or hit.gray_zone]
    names = [hit.species for hit in named_hits if hit.species] + [hit.species for hit in named_ani if hit.species]
    strains = [hit.strain for hit in named_hits if hit.strain]
    literature_ran = False
    literature_hits: list[dict] = []
    patent_hits: list[dict] = []
    links: dict[str, str] = {}
    if names or strains:
        literature_hits, patent_hits, links = literature_and_patents(names + strains, offline=offline)
        literature_ran = True
    deposits = budapest_mentions(*(strains + [hit.species for hit in named_hits] + names))

    status, reasons = evaluate_gate(
        sixteen_s_hits=hits,
        ani_hits=ani_hits,
        genome_provided=genome_provided,
        literature_ran=literature_ran or not (named_hits or named_ani),
        literature_hits=literature_hits,
        patent_hits=patent_hits,
    )
    return PriorArtCheck(
        ran_at=utc_now(),
        status=status,
        status_label_fr=STATUS_LABELS_FR[status],
        can_accept=status == STATUS_CLEAR,
        sixteen_s_scope=scope,
        sixteen_s_type_strains_only=False,
        sixteen_s_hits=[asdict(hit) | {"blocking": hit.blocking} for hit in hits[:25]],
        ani_scope=ani_scope,
        ani_ran=genome_provided,
        ani_hits=[asdict(hit) | {"blocking": hit.blocking, "gray_zone": hit.gray_zone} for hit in (ani_hits or [])[:25]],
        ani_gray_zone=status == STATUS_ANI_GRAY,
        literature_ran=literature_ran,
        literature_hits=literature_hits,
        patent_hits=patent_hits,
        patent_search_links=links,
        budapest_deposits=deposits,
        reasons=reasons,
        query_accession=query_accession,
        genome_provided=genome_provided,
    )
