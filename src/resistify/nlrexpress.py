import sys
import warnings
import numpy as np
import pickle
import os
import logging
import multiprocessing
import threadpoolctl
import pyhmmer
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm.auto import tqdm
from resistify.annotation import Annotation, Protein

# Version 1.3 of sklearn introduced InconsistentVersionWarning, fall back to UserWarning if not available
# Necessary to suppress pickle version warnings
try:
    from sklearn.exceptions import InconsistentVersionWarning  # type: ignore

    warnings.filterwarnings("ignore", category=InconsistentVersionWarning)
except ImportError:
    warnings.filterwarnings("ignore", category=UserWarning, module="sklearn")

logger = logging.getLogger(__name__)

MOTIF_SPAN_LENGTHS = {
    "extEDVID": 12,
    "bA": 10,
    "aA": 7,
    "bC": 8,
    "aC": 6,
    "bDaD1": 16,
    "aD3": 13,
    "VG": 5,
    "P-loop": 9,
    "RNBS-A": 10,
    "Walker-B": 8,
    "RNBS-B": 7,
    "RNBS-C": 10,
    "RNBS-D": 9,
    "GLPL": 5,
    "MHD": 3,
    "LxxLxL": 6,
}

MOTIF_MODELS = {
    "extEDVID": "MLP_CC_extEDVID.pkl",
    "VG": "MLP_NBS_VG.pkl",
    "P-loop": "MLP_NBS_P-loop.pkl",
    "RNBS-A": "MLP_NBS_RNBS-A.pkl",
    "RNBS-B": "MLP_NBS_RNBS-B.pkl",
    "RNBS-C": "MLP_NBS_RNBS-C.pkl",
    "RNBS-D": "MLP_NBS_RNBS-D.pkl",
    "Walker-B": "MLP_NBS_Walker-B.pkl",
    "GLPL": "MLP_NBS_GLPL.pkl",
    "MHD": "MLP_NBS_MHD.pkl",
    "LxxLxL": "MLP_LRR_LxxLxL.pkl",
    "aA": "MLP_TIR_aA.pkl",
    "aC": "MLP_TIR_aC.pkl",
    "aD3": "MLP_TIR_aD3.pkl",
    "bA": "MLP_TIR_bA.pkl",
    "bC": "MLP_TIR_bC.pkl",
    "bDaD1": "MLP_TIR_bD-aD1.pkl",
}

def _load_models(search_type: str):
    candidates = (
        MOTIF_MODELS
        if search_type == "all"
        else {search_type: MOTIF_MODELS[search_type]}
    )
    models = {}
    for predictor, filename in candidates.items():
        path = os.path.join(
            os.path.dirname(__file__), "data", "nlrexpress_models", filename
        )
        with open(path, "rb") as f:
            models[predictor] = pickle.load(f)
    return models


_worker_models: dict[str, object] | None = None
_worker_alphabet: pyhmmer.easel.Alphabet | None = None
_worker_database: pyhmmer.easel.DigitalSequenceBlock | None = None
_worker_builder: pyhmmer.plan7.Builder | None = None
_worker_pipeline: pyhmmer.plan7.Pipeline | None = None


def _init_worker(search_type: str, db_path: str):
    # Initialize per-worker state once: cap BLAS threads for the worker's
    # lifetime (avoiding threads^2 oversubscription across processes), load
    # sklearn models, digitize the NLRexpress reference database into RAM, and
    # create reusable pyhmmer Builder/Pipeline instances.
    global _worker_models, _worker_alphabet, _worker_database
    global _worker_builder, _worker_pipeline
    threadpoolctl.threadpool_limits(limits=1)
    _worker_models = _load_models(search_type)
    _worker_alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(
        db_path, digital=True, alphabet=_worker_alphabet
    ) as f:
        _worker_database = f.read_block()
    _worker_builder = pyhmmer.plan7.Builder(
        _worker_alphabet, seed=42, architecture="hand"
    )
    _worker_pipeline = pyhmmer.plan7.Pipeline(
        _worker_alphabet, E=1e-5, domE=1e-5, incE=1e-3, incdomE=1e-3
    )


def _predict_motifs_batch(
    batch: list[tuple[str, np.ndarray]],
) -> list[tuple[str, list[Annotation]]]:
    """
    Classify motifs for a batch of proteins, calling predict_proba() once per
    motif for the whole batch (not once per motif per protein) to amortize
    sklearn's per-call overhead across proteins.
    """
    models = _worker_models
    results: dict[str, list[Annotation]] = {seq_id: [] for seq_id, _ in batch}

    for predictor, model in models.items():
        motif_size = MOTIF_SPAN_LENGTHS[predictor]
        window_size = motif_size + 11

        matrices = []
        owners = []
        for seq_id, mat_combined in batch:
            if mat_combined.shape[0] < window_size:
                continue
            windows = np.lib.stride_tricks.sliding_window_view(
                mat_combined, window_size, axis=0
            )
            matrix = windows.transpose(0, 2, 1).reshape(windows.shape[0], -1)
            matrices.append(matrix)
            owners.append((seq_id, matrix.shape[0]))

        if not matrices:
            continue

        proba = model.predict_proba(np.concatenate(matrices, axis=0))

        offset = 0
        for seq_id, n_windows in owners:
            for k, prob in enumerate(proba[offset : offset + n_windows]):
                value = round(float(prob[1]), 4)
                if value > 0.8:
                    i = k + 5
                    results[seq_id].append(
                        Annotation(
                            name=predictor,
                            start=i + 1,
                            end=i + motif_size,
                            type="motif",
                            source="nlrexpress",
                            score=value,
                        )
                    )
            offset += n_windows

    return list(results.items())


def _search_and_classify_chunk(
    chunk: list[tuple[str, str]],
) -> list[tuple[str, list[Annotation]]]:
    """
    Compute iteration-1 and iteration-2 jackhmmer HMM match emissions directly
    via pyhmmer.plan7 in a single-threaded worker process, then classify motifs
    for the chunk.

    Because NLRexpress only needs the iteration-1 single-sequence HMM (`hmm1`)
    and the iteration-2 MSA HMM built from iteration 1's hits (`hmm2`), we stop
    right after `build_msa` and skip the entire second database search and
    second MSA construction (which `jackhmmer -N 2` and `pyhmmer.jackhmmer`
    otherwise run and discard). Running inside separate worker processes also
    avoids GIL contention in `TopHits.to_msa()` and pyhmmer's threaded
    dispatcher.
    """
    alphabet = _worker_alphabet
    database = _worker_database
    builder = _worker_builder
    pipeline = _worker_pipeline

    batch: list[tuple[str, np.ndarray]] = []
    for seq_id, sequence in chunk:
        query = pyhmmer.easel.TextSequence(
            name=seq_id.encode(), sequence=sequence
        ).digitize(alphabet)

        try:
            hmm1, _, opt1 = builder.build(query, pipeline.background)
            hits1 = pipeline.search_hmm(opt1, database)
            n_new = hits1.compare_ranking(pyhmmer.easel.KeyHash())
            if n_new > 0:
                msa1 = hits1.to_msa(
                    alphabet,
                    sequences=[query],
                    traces=[pyhmmer.plan7.Trace.from_sequence(query)],
                    all_consensus_cols=True,
                    digitize=True,
                )
                if len(msa1.sequences) > 1:
                    msa1.name = f"{query.name}-i1"
                    hmm2, _, _ = builder.build_msa(msa1, pipeline.background)
                else:
                    hmm2 = hmm1
            else:
                hmm2 = hmm1
        finally:
            pipeline.clear()

        mat1 = -np.log(np.array(hmm1.match_emissions) + 1e-8)
        mat2 = -np.log(np.array(hmm2.match_emissions) + 1e-8)
        mat_combined = np.concatenate([mat1[1:], mat2[1:]], axis=1)
        batch.append((seq_id, mat_combined))

    return _predict_motifs_batch(batch)


def _make_chunks(
    items: list[tuple[str, str]],
    threads: int,
    max_residues: int = 1000,
) -> list[list[tuple[str, str]]]:
    """
    Group proteins into length-bounded chunks in longest-first order (LPT
    scheduling). Long proteins (>= max_residues) get their own single-sequence
    tasks so giant sequences are never stacked onto one worker, while shorter
    proteins batch together to amortize sklearn predict_proba() and IPC
    overhead.
    """
    sorted_items = sorted(items, key=lambda x: len(x[1]), reverse=True)
    max_seqs = max(1, min(16, len(sorted_items) // max(1, threads * 8)))

    chunks: list[list[tuple[str, str]]] = []
    current: list[tuple[str, str]] = []
    current_residues = 0

    for item in sorted_items:
        seq_len = len(item[1])
        if current and (
            len(current) >= max_seqs or current_residues + seq_len > max_residues
        ):
            chunks.append(current)
            current = []
            current_residues = 0
        current.append(item)
        current_residues += seq_len

    if current:
        chunks.append(current)

    return chunks


def nlrexpress(proteins: dict[str, Protein], threads: int, search_type: str = "all"):
    if not proteins:
        return proteins

    db_path = os.path.join(os.path.dirname(__file__), "data", "nlrexpress.fasta")

    items = [(protein.id, protein.sequence) for protein in proteins.values()]
    chunks = _make_chunks(items, threads)

    logger.info("Running NLRexpress...")

    progress = tqdm(
        total=len(items), desc="NLRexpress", disable=not sys.stdout.isatty()
    )

    with ProcessPoolExecutor(
        max_workers=min(threads, len(chunks)),
        initializer=_init_worker,
        initargs=(search_type, db_path),
        mp_context=multiprocessing.get_context("spawn"),
    ) as executor:
        futures = {
            executor.submit(_search_and_classify_chunk, chunk): len(chunk)
            for chunk in chunks
        }
        for future in as_completed(futures):
            for seq_id, annotations in future.result():
                for annotation in annotations:
                    proteins[seq_id].add_annotation(annotation)
            progress.update(futures[future])

    progress.close()

    return proteins
