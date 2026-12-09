import sys
import os
import logging
from pathlib import Path
import pyhmmer
from pyhmmer.easel import DigitalSequence
from resistify.annotation import Protein, Annotation

logger = logging.getLogger(__name__)

NLR_HMM_DB = Path(os.path.dirname(__file__)) / "data" / "nlr.hmm"
RLP_HMM_DB = Path(os.path.dirname(__file__)) / "data" / "rlp.hmm"

LRR_ACCESSION_DOMAINS = {
    "PF00560": "LRR",
    "PF07725": "LRR",
    # "PF12061": "LRR", R1
    "PF12799": "LRR",
    "PF13855": "LRR",
    "PF23211": "LRR",
    "PF23247": "LRR",
    "PF23286": "LRR",
    "PF23598": "LRR",
    "PF23622": "LRR",
    "PF23952": "LRR",
    "PF24758": "LRR",
    "PF25013": "LRR",
    "PF25019": "LRR",
}

NLR_ACCESSION_DOMAINS = {
    "PF05659": "RPW8",
    "PF18052": "CC",
    "PF01582": "TIR",
    "PF13676": "TIR",
    "PF00931": "NBARC",
    **LRR_ACCESSION_DOMAINS,
    "PF20160": "C-JID",
}

RLP_ACCESSION_DOMAINS = {
    "PF00069": "PKinase",
    "PF07714": "PKinase",
    "PF01453": "G-LecRLK",
    "PF00954": "G-LecRLK",
    "PF08276": "G-LecRLK",
    "PF00024": "G-LecRLK",
    "PF14295": "G-LecRLK",
    "PF00139": "L-LecRLK",
    "PF00059": "C-LecRLK",
    "PF13947": "WAK",
    "PF14380": "WAK",
    "PF00008": "WAK",
    "PF08488": "WAK",
    "PF07645": "WAK",
    "PF12662": "WAK",
    "PF12947": "WAK",
    "PF11721": "CrRLK1L",
    "PF12819": "CrRLK1L",
    "PF01476": "LysM",
    "PF01657": "CRK",
    "PF00314": "Thaumatin",
    "PF13540": "CR-like",
    "PF19160": "SPARK",
    "PF00704": "GH18",
    "PF00182": "GH19",
    "PF00188": "CAP",
    "PF16101": "PRIMA1",
    **LRR_ACCESSION_DOMAINS,
}

ACCESSION_DOMAINS = {**NLR_ACCESSION_DOMAINS, **RLP_ACCESSION_DOMAINS}


def hmmsearch(
    proteins: dict[str, Protein],
    database: Path,
    threads: int = 0,
    report_all: bool = False,
):
    logger.info(f"Running hmmsearch against {database}")
    alphabet = pyhmmer.easel.Alphabet.amino()
    sequences = []

    for protein in proteins.values():
        sequences.append(
            DigitalSequence(
                name=protein.id.encode(),
                sequence=alphabet.encode(protein.sequence),
                alphabet=alphabet,
            )
        )

    search_kwargs: dict = {"Z": 45638612, "cpus": threads}
    if report_all:
        search_kwargs["T"] = 0.0
        search_kwargs["domT"] = 0.0
    else:
        search_kwargs["bit_cutoffs"] = "gathering"

    with pyhmmer.plan7.HMMFile(database) as hmm_file:
        for tophit in pyhmmer.hmmsearch(hmm_file, sequences, **search_kwargs):
            if tophit.query.accession is None:
                raise ValueError(f"Hit {tophit.query.name} has no accession")
            else:
                accession = tophit.query.accession.split(".")[0]

            try:
                name = ACCESSION_DOMAINS[accession]
            except KeyError:
                name = tophit.query.name

            ga_cutoffs = (
                tophit.query.cutoffs.gathering
                if tophit.query.cutoffs.gathering_available()
                else None
            )

            for hit in tophit:
                id = hit.name
                domains = hit.domains.reported if report_all else hit.domains.included
                for domain in domains:
                    if report_all and ga_cutoffs is not None:
                        ga_seq, ga_dom = ga_cutoffs
                        passed = hit.score >= ga_seq and domain.score >= ga_dom
                    else:
                        passed = True

                    proteins[id].add_annotation(
                        Annotation(
                            name,
                            domain.env_from,
                            domain.env_to,
                            type="domain",
                            score=float(domain.score),
                            source="hmmer",
                            accession=accession,
                            passed=passed,
                        )
                    )
    logger.info("hmmsearch completed")
    return proteins


def update_pfam_db(pfam_path: Path):
    with (
        pyhmmer.plan7.HMMFile(pfam_path) as hmm_file,
        open(NLR_HMM_DB, "wb") as nlr,
        open(RLP_HMM_DB, "wb") as rlp,
    ):
        for hmm in hmm_file:
            accession = hmm.accession.split(".")[0]
            if accession in NLR_ACCESSION_DOMAINS:
                hmm.write(nlr, binary=False)
            if accession in RLP_ACCESSION_DOMAINS:
                hmm.write(rlp, binary=False)


if __name__ == "__main__":
    update_pfam_db(Path(sys.argv[1]))
