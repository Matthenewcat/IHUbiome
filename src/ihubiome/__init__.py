"""IHUbiome: microbiome annotation with a culturomics reference and optional Grok narratives."""

__version__ = "0.1.0"


def __getattr__(name: str):
    if name == "annotate_profile":
        from ihubiome.annotate import annotate_profile

        return annotate_profile
    if name == "load_library":
        from ihubiome.culturomics import load_library

        return load_library
    if name == "CulturomicsLibrary":
        from ihubiome.culturomics import CulturomicsLibrary

        return CulturomicsLibrary
    if name == "resolve_16s":
        from ihubiome.resolve16s import resolve_16s

        return resolve_16s
    if name == "resolve_shotgun":
        from ihubiome.shotgun import resolve_shotgun

        return resolve_shotgun
    if name == "resolve_mags":
        from ihubiome.mags import resolve_mags

        return resolve_mags
    if name == "run_prior_art_check":
        from ihubiome.prior_art import run_prior_art_check

        return run_prior_art_check
    if name == "accept_proposal":
        from ihubiome.species_proposal import accept_proposal

        return accept_proposal
    raise AttributeError(name)
