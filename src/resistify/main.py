import os
import platform
import argparse
from pathlib import Path
import logging
import sys
from importlib.metadata import version as _version

__version__ = _version("resistify")
from resistify.parse_fasta import parse_fasta
from resistify.output import save_results
from resistify.hmmer import hmmsearch, NLR_HMM_DB, RLP_HMM_DB
from resistify.nlrexpress import nlrexpress
from resistify.coconat import predict_coils
from resistify.tmbed import tmbed
from resistify.download import download_models
from resistify.threads import get_threads

logger = logging.getLogger(__name__)


def add_common_args(parser):
    """
    Add common arguments shared between NLR and PRR parsers.
    """
    parser.add_argument(
        "input",
        help="Path to the input FASTA file containing sequences to be analysed",
        type=Path,
    )
    parser.add_argument(
        "-o",
        "--outdir",
        help="Path to the output directory where results will be saved",
        type=Path,
        default=Path(os.getcwd()),
    )
    parser.add_argument(
        "-t",
        "--threads",
        help="Number of threads to use for parallel processing. Defaults to all available.",
        type=int,
        default=get_threads(),
    )
    parser.add_argument(
        "--device",
        help="Device to use for CoCoNat and TMbed predictions. Selects the best available device by default.",
        type=str,
        default="auto",
        choices=["auto", "cpu", "cuda", "mps"],
    )
    parser.add_argument(
        "--batch_size",
        help="Batch size for CoCoNat and TMbed predictions. Defaults to dynamic token-budget batching for TMbed and 1 for CoCoNat.",
        type=int,
        default=None,
    )
    parser.add_argument(
        "--lrr_gap",
        help="Minimum gap (in amino acids) between LRR motifs.",
        default=75,
        type=int,
    )
    parser.add_argument(
        "--lrr_length",
        help="Minimum number of LRR motifs required to be considered an LRR domain.",
        default=4,
        type=int,
    )
    parser.add_argument(
        "--duplicate_gap",
        help="Gap size (in amino acids) to consider merging duplicate annotations.",
        default=50,
        type=int,
    )
    parser.add_argument(
        "--report-all",
        help="Report all HMM domain hits in annotations.tsv, including those below Pfam gathering thresholds. Classification still uses gathering thresholds.",
        action="store_true",
        dest="report_all",
    )
    parser.add_argument(
        "--no-draw",
        help="Skip generating SVG plots.",
        action="store_true",
        dest="no_draw",
    )


def parse_args():
    parser = argparse.ArgumentParser(
        description="A tool for identifying and classifying resistance genes in plant genomes",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "-v",
        "--version",
        action="version",
        version=__version__,
        help="Show the version number and exit",
    )
    parser.add_argument(
        "--debug", help="Enable debug logging for detailed output.", action="store_true"
    )

    subparsers = parser.add_subparsers(
        dest="command", required=True, help="Subcommands"
    )

    nlr_parser = subparsers.add_parser(
        "nlr",
        help="Identify and classify NLR resistance genes",
        formatter_class=parser.formatter_class,
    )
    nlr_parser.add_argument(
        "--retain",
        help="Non-NLRs will be retained for motif prediction and reported in the final output.",
        action="store_true",
    )
    nlr_parser.add_argument(
        "--coconat",
        action="store_true",
        help="Enable CoCoNat coiled-coil (CC) domain predictions. CCs will be predicted in the N-terminal region only",
    )
    add_common_args(nlr_parser)

    prr_parser = subparsers.add_parser(
        "prr",
        help="Identify and classify PRR resistance genes",
        formatter_class=parser.formatter_class,
    )
    prr_parser.add_argument(
        "--retain",
        help="Proteins without PRR/LRR HMM domain hits will be retained for TMbed prediction.",
        action="store_true",
    )
    prr_parser.add_argument(
        "--min-extracellular-length",
        help="Minimum extracellular (N-terminal) length (in amino acids) required to retain a PRR.",
        type=int,
        default=50,
    )
    prr_parser.add_argument(
        "--min-tm-length",
        help="Minimum transmembrane helix length (in amino acids) required to retain a PRR.",
        type=int,
        default=0,
    )
    prr_parser.add_argument(
        "--max-tm-length",
        help="Maximum transmembrane helix length (in amino acids) allowed to retain a PRR.",
        type=int,
        default=None,
    )
    prr_parser.add_argument(
        "--require-signal-peptide",
        help="Require a predicted signal peptide to retain a PRR.",
        action="store_true",
    )
    add_common_args(prr_parser)

    subparsers.add_parser(
        "download",
        help="Pre-download all required models to local cache",
        formatter_class=parser.formatter_class,
    )

    return parser.parse_args()


def main():
    args = parse_args()

    level = logging.DEBUG if args.debug else logging.INFO
    FORMAT = "%(asctime)s %(levelname)s - %(message)s"
    logging.basicConfig(level=level, format=FORMAT, datefmt="[%X]")
    if not args.debug:
        logging.getLogger("httpx").setLevel(logging.WARNING)
        logging.getLogger("httpcore").setLevel(logging.WARNING)
        logging.getLogger("huggingface_hub.utils._http").setLevel(logging.ERROR)

    logger.info(f"Welcome to Resistify {__version__}!")
    logger.info(f"Python version: {platform.python_version()}")

    if args.command == "download":
        download_models()
        sys.exit(0)

    logger.info(f"Using {args.threads} threads")
    logger.info(f"OS: {platform.system()} {platform.machine()}")

    proteins = parse_fasta(args.input)

    if args.command == "nlr":
        proteins = hmmsearch(
            proteins, NLR_HMM_DB, threads=args.threads, report_all=args.report_all
        )

        if not args.retain:
            proteins = {k: v for k, v in proteins.items() if v.is_nlr()}
            if len(proteins) == 0:
                logger.warning("No NLRs were identified. Try --retain?")
                sys.exit(0)

        proteins = nlrexpress(proteins, threads=args.threads)

        if args.coconat:
            predict_coils(proteins, args.device, args.batch_size, args.threads)

        for protein in proteins.values():
            protein.annotate_lrr(lrr_gap=args.lrr_gap, lrr_length=args.lrr_length)
            protein.merge_domains(gap=args.duplicate_gap)
            protein.classify_nlr()

    elif args.command == "prr":
        proteins = hmmsearch(
            proteins, RLP_HMM_DB, threads=args.threads, report_all=args.report_all
        )
        if not args.retain:
            min_len = args.min_extracellular_length + max(args.min_tm_length, 5)
            proteins = {
                k: v
                for k, v in proteins.items()
                if v.length >= min_len
                and any(a.source == "hmmer" and a.passed for a in v.annotations)
            }
            if len(proteins) == 0:
                logger.warning("No PRR candidates were identified. Try --retain?")
                sys.exit(0)
            logger.info(
                f"{len(proteins)} PRR candidates retained for TMbed prediction"
            )

        tmbed(proteins, args.device, args.batch_size, args.threads)
        proteins = {
            k: v
            for k, v in proteins.items()
            if v.is_rlp(
                minimum_extracellular_length=args.min_extracellular_length,
                minimum_tm_length=args.min_tm_length,
                maximum_tm_length=args.max_tm_length,
                require_signal_peptide=args.require_signal_peptide,
            )
        }
        if len(proteins) == 0:
            logger.warning("No PRRs were identified.")
            sys.exit(0)

        nlrexpress(proteins, search_type="LxxLxL", threads=args.threads)
        for protein in proteins.values():
            protein.annotate_lrr(lrr_gap=args.lrr_gap, lrr_length=args.lrr_length)
            protein.merge_domains(gap=args.duplicate_gap)
            protein.classify_rlp()
    else:
        logger.error("Invalid command. Use 'nlr' or 'prr'.")
        sys.exit(1)

    save_results(
        proteins,
        args.outdir,
        command=args.command,
        draw=not args.no_draw,
        report_all=args.report_all,
    )

    logger.info("Thank you for using Resistify!")
    logger.info("If you used Resistify in your research, please cite the following:")
    logger.info(" - Resistify: https://doi.org/10.1177/11779322241308944")
    logger.info(" - NLRexpress: https://doi.org/10.3389/fpls.2022.975888")
    if args.command == "prr":
        logger.info(" - TMbed: https://doi.org/10.1186/s12859-022-04873-x")
    elif args.coconat:
        logger.info(" - CoCoNat: https://doi.org/10.1093/bioinformatics/btad495")
