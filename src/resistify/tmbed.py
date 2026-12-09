import sys
import os
import math
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
import logging
from tqdm.auto import tqdm
from transformers import T5EncoderModel, T5Tokenizer
from transformers.utils import logging as transformers_logging
from resistify.annotation import Protein, Annotation
from resistify.device import get_device
from resistify.threads import get_physical_threads

logger = logging.getLogger(__name__)

transformers_logging.set_verbosity_error()
if not sys.stdout.isatty():
    transformers_logging.disable_progress_bar()

PRED_MAP = {0: "B", 1: "b", 2: "H", 3: "h", 4: "S", 5: "i", 6: "o"}

STATES = {
    "B": "beta_outwards",
    "b": "beta_inwards",
    "H": "alpha_outwards",
    "h": "alpha_inwards",
    "S": "signal_peptide",
    "i": "inside",
    "o": "outside",
}


class Decoder(nn.Module):
    def __init__(self):
        super().__init__()

        self._init_transitions()

    def _init_transitions(self):
        num_tags = 27

        end_transitions = torch.full((num_tags,), -100)
        start_transitions = torch.full((num_tags,), -100)

        transitions = torch.full((num_tags, num_tags), -100)

        for i in [0, 5, 10, 15, 20, -2, -1]:
            start_transitions[i] = 0  # B1a, B1b, H1a, H1b, S1, i, o

        for i in range(4):
            transitions[0 + i, 1 + i] = 0  # Bxa -> Bya
            transitions[5 + i, 6 + i] = 0  # Bxb -> Byb
            transitions[10 + i, 11 + i] = 0  # Hxa -> Hya
            transitions[15 + i, 16 + i] = 0  # Hxb -> Hyb
            transitions[20 + i, 21 + i] = 0  # Sx  -> Sy

        for i in [4, 9, 14, 19, 24]:
            transitions[i, i] = 0  # X5 -> X5

        transitions[4, -1] = 0  # B5a -> o
        transitions[9, -2] = 0  # B5b -> i
        transitions[14, -1] = 0  # H5a -> o
        transitions[19, -2] = 0  # H5b -> i
        transitions[24, -2:] = 0  # S5  -> (i, o)

        transitions[-2, 0] = 0  # i -> B1a
        transitions[-2, 10] = 0  # i -> H1a
        transitions[-2, -2:] = 0  # i -> (i, o)

        transitions[-1, 5] = 0  # o -> B1b
        transitions[-1, 15] = 0  # o -> H1b
        transitions[-1, -2:] = 0  # o -> (i, o)

        for i in [4, 9, 14, 19, 24, -2, -1]:
            end_transitions[i] = 0  # B5a, B5b, H5a, H5b, S5, i, o

        repeats = torch.tensor([10, 10, 5, 1, 1], dtype=torch.int32)

        mapping = torch.arange(7, dtype=torch.int32)
        mapping = mapping.repeat_interleave(
            torch.tensor([5, 5, 5, 5, 5, 1, 1])  # B  # H  # S  # i
        )  # o

        assert repeats.sum() == num_tags
        assert mapping.shape == (num_tags,)

        self.register_buffer("transitions", tensor=transitions)
        self.register_buffer("end_transitions", tensor=end_transitions)
        self.register_buffer("start_transitions", tensor=start_transitions)

        self.register_buffer("repeats", tensor=repeats)
        self.register_buffer("mapping", tensor=mapping)

        self._start_np = start_transitions.numpy()
        self._trans_np = transitions.numpy()
        self._end_np = end_transitions.numpy()
        self._repeats_np = repeats.numpy()
        self._map_np = mapping.numpy()

    def forward(self, emissions: torch.Tensor, mask: torch.Tensor) -> np.ndarray:
        """
        Viterbi decode TMBed 5-class probabilities into 7-class topology state
        indices using NumPy. Running this in NumPy avoids PyTorch OpenMP
        thread-pool thrashing on tiny (B, 27, 27) per-residue tensors.
        """
        probs = emissions.numpy()
        mask_bool = mask.numpy().astype(bool)
        batch_size, _, seq_length = probs.shape

        expanded = np.repeat(probs.transpose(2, 0, 1), self._repeats_np, axis=2)
        score = self._start_np + expanded[0]
        history = np.empty((seq_length, batch_size, 27), dtype=np.int32)

        for i in range(1, seq_length):
            next_score = (
                self._trans_np[None, :, :]
                + score[:, :, None]
                + expanded[i][:, None, :]
            )
            indices = next_score.argmax(axis=1)
            best = np.take_along_axis(next_score, indices[:, None, :], axis=1)[:, 0, :]
            m = mask_bool[:, i : i + 1]
            score = np.where(m, best, score)
            history[i - 1] = indices

        score = score + self._end_np
        end_tag = score.argmax(axis=1)
        seq_ends = mask_bool.sum(axis=1) - 1

        decoded = np.empty((batch_size, seq_length), dtype=np.int32)
        for b in range(batch_size):
            tag = int(end_tag[b])
            seq_end = int(seq_ends[b])
            decoded[b, seq_end] = tag
            for i in range(seq_end - 1, -1, -1):
                tag = int(history[i, b, tag])
                decoded[b, i] = tag
            if seq_end + 1 < seq_length:
                decoded[b, seq_end + 1 :] = 0

        return self._map_np[decoded]


def _cpu_supports_bf16() -> bool:
    """
    Query PyTorch/oneDNN's native cross-platform hardware BF16 ISA check
    (AVX-512 BF16 / AMX-BF16 / ARMv8.6 BF16) so we only use CPU bfloat16 when
    hardware acceleration is actually available.
    """
    mkldnn_bf16 = getattr(torch.ops.mkldnn, "_is_mkldnn_bf16_supported", None)
    return bool(mkldnn_bf16 and mkldnn_bf16())


def _select_encoder_dtype(device: str) -> torch.dtype:
    if device == "cuda":
        return torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16
    if device == "mps":
        return torch.float16
    if device == "cpu" and _cpu_supports_bf16():
        return torch.bfloat16
    return torch.float32


class T5Encoder:
    def __init__(self, device: str):
        self.device = torch.device(device)
        dtype = _select_encoder_dtype(device)
        logger.info(f"Loading ProtT5 encoder on {device} ({dtype})")
        self._load_models(dtype)

        self.aa_map = str.maketrans("BJOUZ", "XXXXX")

    def _load_models(self, dtype):
        self.tokenizer = T5Tokenizer.from_pretrained(
            "Rostlab/prot_t5_xl_half_uniref50-enc", do_lower_case=False
        )
        self.encoder_model = (
            T5EncoderModel.from_pretrained(
                "Rostlab/prot_t5_xl_half_uniref50-enc",
                dtype=dtype,
                tie_word_embeddings=False,
            )
            .to(self.device)
            .eval()
        )

    @torch.inference_mode()
    def embed(self, sequences: list[str]):
        processed_seqs = [s.upper().translate(self.aa_map) for s in sequences]
        tokens = [" ".join(list(s)) for s in processed_seqs]

        encoded = self.tokenizer(
            tokens, padding="longest", add_special_tokens=True, return_tensors="pt"
        )

        input_ids = encoded["input_ids"].to(self.device)
        attention_mask = encoded["attention_mask"].to(self.device)

        embeddings = self.encoder_model(
            input_ids=input_ids, attention_mask=attention_mask
        )

        return embeddings.last_hidden_state.detach(), attention_mask


class SeqNorm(nn.Module):
    def __init__(self, channels, eps=1e-6, affine=True):
        super().__init__()

        if affine:
            self.bias = nn.Parameter(torch.zeros(1, channels, 1, 1))
            self.weight = nn.Parameter(torch.ones(1, channels, 1, 1))
        else:
            self.register_parameter("bias", None)
            self.register_parameter("weight", None)

        self.register_buffer(name="eps", tensor=torch.tensor(float(eps)))
        self.register_buffer(name="channels", tensor=torch.tensor(channels))

    def forward(self, x, mask):
        mask_rsum = 1.0 / (mask.sum(dim=(2, 3), keepdims=True) * self.channels)

        x = x * mask

        mean = x.sum(dim=(1, 2, 3), keepdims=True) * mask_rsum

        x = (x - mean) * mask

        var = x.square().sum(dim=(1, 2, 3), keepdims=True) * mask_rsum

        x = x * torch.rsqrt(var + self.eps)

        if self.weight is not None:
            x = (x * self.weight) + self.bias

        return x


class Conv(nn.Module):
    def __init__(
        self,
        in_channels,
        out_channels,
        kernel_size,
        stride=1,
        padding=0,
        dilation=1,
        groups=1,
        padding_mode="zeros",
    ):
        super().__init__()

        self.func = nn.ReLU(inplace=True)

        self.norm = SeqNorm(channels=out_channels, eps=1e-6, affine=True)

        self.conv = nn.Conv2d(
            in_channels=in_channels,
            out_channels=out_channels,
            kernel_size=(kernel_size, 1),
            stride=(stride, 1),
            padding=(padding, 0),
            dilation=(dilation, 1),
            groups=groups,
            bias=False,
            padding_mode=padding_mode,
        )

        # Init Conv Params
        nn.init.xavier_uniform_(self.conv.weight)

    def forward(self, x, mask):
        x = self.func(self.norm(self.conv(x), mask))

        return x * mask


class CNN(nn.Module):
    def __init__(self, channels):
        super().__init__()

        self.input = Conv(1024, channels, 1, 1, 0)

        self.dwc1 = Conv(channels, channels, 9, 1, 4, groups=channels)
        self.dwc2 = Conv(channels, channels, 21, 1, 10, groups=channels)

        self.dropout = nn.Dropout2d(p=0.50, inplace=True)

        self.output = nn.Conv2d(3 * channels, 5, 1, 1, 0)

        # Init Output Params
        nn.init.zeros_(self.output.bias)
        nn.init.xavier_uniform_(self.output.weight)

    def forward(self, x, mask):
        x = self.input(x, mask)

        z1 = self.dwc1(x, mask)
        z2 = self.dwc2(x, mask)

        x = torch.cat([x, z1, z2], dim=1)

        x = self.dropout(x)

        x = self.output(x)

        return x * mask


class Predictor(nn.Module):
    def __init__(self, channels=64):
        super().__init__()

        self.model = CNN(channels)

        filter_kernel = gaussian_kernel(kernel_size=7, std=1.0)

        self.register_buffer(name="filter_kernel", tensor=filter_kernel)

    def forward(self, x, mask):
        B, N, C = x.shape

        mask = mask.view(B, 1, N, 1)

        x = x.transpose(1, 2).view(B, C, N, 1)

        x = self.model(x, mask)

        x = x.view(B, 5, N)

        x = F.pad(x, pad=(3, 3), mode="constant", value=0.0)

        x = x.unfold(dimension=2, size=7, step=1)

        x = torch.einsum("bcnm,m->bcn", x, self.filter_kernel)

        return x


def gaussian(x, std):
    pi = torch.tensor(math.pi)
    s2 = 2.0 * torch.tensor(std).square()
    x2 = torch.tensor(x).square().neg()

    return torch.exp(x2 / s2) * torch.rsqrt(s2 * pi)


def gaussian_kernel(kernel_size, std=1.0):
    kernel = [gaussian(i - (kernel_size // 2), std) for i in range(kernel_size)]

    kernel = torch.tensor(kernel)
    kernel = kernel / kernel.sum()

    return kernel


def make_mask(embeddings, attention_mask):
    return attention_mask.to(dtype=embeddings.dtype, device=embeddings.device)


def load_models(device):
    model_files = [
        "cv_0.pt",
        "cv_1.pt",
        "cv_2.pt",
        "cv_3.pt",
        "cv_4.pt",
    ]
    models = []

    for model_file in model_files:
        model = Predictor()
        file_path = os.path.join(
            os.path.dirname(__file__), "data", "tmbed_models", model_file
        )
        logger.debug(f"Loading model {file_path}")
        model.load_state_dict(
            torch.load(file_path, map_location=device, weights_only=True)["model"]
        )

        model = model.eval().to(device)

        models.append(model)

    return models


@torch.inference_mode()
def predict_sequences(models, embedding, mask):
    B, N, _ = embedding.shape

    num_models = len(models)

    pred = torch.zeros((B, 5, N), device=embedding.device)

    for model in models:
        y = model(embedding, mask)
        pred = pred + torch.softmax(y, dim=1)

    pred = pred / num_models

    return pred.detach()


def _make_batches(
    protein_list: list[Protein],
    batch_size: int | None,
    max_tokens: int = 4000,
) -> list[list[Protein]]:
    """
    Build batches of proteins for TMBed. When `batch_size` is None, dynamically
    pack length-sorted proteins up to a `max_tokens` padded-token budget so
    long sequences run solo without OOM while shorter proteins batch efficiently.
    """
    if batch_size is not None:
        return [
            protein_list[i : i + batch_size]
            for i in range(0, len(protein_list), batch_size)
        ]

    batches: list[list[Protein]] = []
    current: list[Protein] = []
    max_len = 0

    for protein in protein_list:
        seq_len = len(protein.sequence)
        new_max = max(max_len, seq_len)
        if current and (len(current) + 1) * new_max > max_tokens:
            batches.append(current)
            current = [protein]
            max_len = seq_len
        else:
            current.append(protein)
            max_len = new_max

    if current:
        batches.append(current)

    return batches


def _run_batch(
    batch: list[Protein],
    encoder: T5Encoder,
    models: list[Predictor],
    decoder: Decoder,
    device: str,
):
    batch_seqs = [p.sequence for p in batch]
    embeddings, att_mask = encoder.embed(batch_seqs)
    embeddings = embeddings.to(device=device, dtype=torch.float32)

    mask = make_mask(embeddings, att_mask)
    probabilities = predict_sequences(models, embeddings, mask)

    predictions = decoder(probabilities.cpu(), mask.cpu())

    for idx, protein in enumerate(batch):
        seq_len = len(protein.sequence)
        pred_seq = predictions[idx, :seq_len].tolist()

        protein.transmembrane_predictions = "".join(PRED_MAP[x] for x in pred_seq)

        _annotate_protein(protein)


def tmbed(
    proteins: dict[str, Protein],
    device: str,
    batch_size: int | None,
    threads: int,
):
    if not proteins:
        return

    logger.info("Predicting transmembrane domains with TMBed")

    device = get_device(device)

    torch_threads = get_physical_threads(threads) if device == "cpu" else threads
    torch.set_num_threads(torch_threads)
    if device == "cpu" and torch_threads != threads:
        logger.info(
            f"Using {torch_threads} physical CPU cores for TMBed (from {threads} logical threads)"
        )

    encoder = T5Encoder(device)
    decoder = Decoder()
    models = load_models(device)

    protein_list = list(proteins.values())
    batches = _make_batches(protein_list, batch_size)

    progress = tqdm(
        total=len(protein_list), desc="TMBed", disable=not sys.stdout.isatty()
    )

    pending = list(batches)
    idx = 0
    while idx < len(pending):
        batch = pending[idx]
        idx += 1
        try:
            _run_batch(batch, encoder, models, decoder, device)
            progress.update(len(batch))
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            if len(batch) > 1:
                mid = len(batch) // 2
                logger.warning(
                    f"GPU OOM for batch of {len(batch)} sequences; splitting and retrying."
                )
                pending[idx:idx] = [batch[:mid], batch[mid:]]
            else:
                logger.error("GPU OOM for single sequence - sequence may exceed GPU memory")
                raise

    progress.close()


def _annotate_protein(protein):
    """Extracted annotation logic for readability."""
    if not protein.transmembrane_predictions:
        return
    for i, state in enumerate(protein.transmembrane_predictions):
        if i == 0:
            previous_state = state
            state_start = i
            continue

        if state != previous_state:
            if STATES[previous_state] not in ("inside", "outside"):
                protein.add_annotation(
                    Annotation(
                        name=STATES[previous_state],
                        start=state_start + 1,
                        end=i,
                        type="domain",
                        source="tmbed",
                    )
                )

            state_start = i
            previous_state = state

    # Add final annotation
    if STATES[previous_state] not in ("inside", "outside"):
        protein.add_annotation(
            Annotation(
                name=STATES[previous_state],
                start=state_start + 1,
                end=len(protein.sequence),
                type="domain",
                source="tmbed",
            )
        )
