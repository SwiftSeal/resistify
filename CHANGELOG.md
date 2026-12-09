# Changelog

All notable changes to this project are documented here.

## [Unreleased]

### New features
* Added `--retain` to `prr` mode; by default, proteins without PRR/LRR HMM domain hits are filtered out before TMBed prediction (~12× fewer sequences on whole proteomes).

### Performance
* Replaced `jackhmmer` subprocess calls in NLRexpress with direct single-threaded `pyhmmer.plan7` calls inside `ProcessPoolExecutor` workers, skipping the unused 2nd database search/MSA (~2.7× faster, byte-identical motif predictions, no external `hmmer` binary required, and avoids `pyhmmer.hmmer.jackhmmer` GIL/dispatcher bottlenecks).
* Switched NLRexpress to residue-bounded longest-first (LPT) chunking to eliminate long-sequence tail stalls.
* Accelerated TMBed on both CPU (~3.9×) and GPU (~2.5×): added dynamic token-budget batching (`--batch_size` now defaults to auto with CUDA OOM split-and-retry), replaced PyTorch's per-residue Viterbi loop with NumPy, enabled native `bfloat16` where hardware-supported (`cuda`/CPU oneDNN BF16) and `float16` on MPS, and capped PyTorch CPU inference to physical cores to avoid SMT thrashing.

### Bug fixes & improvements
* Added the 13 Pfam LRR HMM profiles to `rlp.hmm` (and fixed `update_pfam_db` writing shared accessions to both databases).
* Skip FASTA sequences exceeding HMMER's 100,000 residue pipeline limit with a warning.

## [v2.5.0](https://github.com/SwiftSeal/resistify/releases/tag/v2.5.0) - 2026-12-09

### New features
* Added `--report-all` option to report all positive-scoring HMM domain hits in `annotations.tsv` (with a `Passed` column indicating whether each hit met the Pfam gathering threshold), while keeping domain merging and classification based on gathering thresholds.
* Exposed PRR TMbed filtering options: `--min-extracellular-length`, `--min-tm-length`, `--max-tm-length`, and `--require-signal-peptide`.

### Bug fixes & improvements
* Wired `--duplicate_gap` into domain merging (default `50`) where it was previously ignored.
* Fixed a 1-aa off-by-one in PRR extracellular length filtering so it matches the reported `Extracellular_Length`.
* Stopped creating an empty `nbarc.fa` in `prr` mode and exit cleanly when no PRRs are identified.
* Skip loading CoCoNat models when no sequences have eligible N-terminal regions (e.g. `--retain --coconat` on non-NLRs).
* Skip empty FASTA sequences after trimming `*`/`.` characters.
* Updated `transformers` / PyTorch calls (`dtype=`, `tie_word_embeddings=False`, `weights_only=True`), silenced noisy `transformers`/`httpx` logs and non-TTY weight-loading progress bars.
* Cleaned up dependencies (`uv_build<0.12.0`, added `huggingface-hub`, removed unused `einops` and `tiktoken`).

## [v2.4.0](https://github.com/SwiftSeal/resistify/releases/tag/v2.4.0) - 2026-07-22

* Revert NLRexpress AGAIN back to jackhmmer subprocess calls. pyhmmer performance can't seem to match this method, so hmmer binary required as a dependency, again.

## [v2.3.0](https://github.com/SwiftSeal/resistify/releases/tag/v2.3.0) - 2026-07-20

* Jackhmmer CPU saturation improved in `--retain` mode which previously impacted performance
* Progress bar added to NLRexpress
* CoCoNat float handling adjusted to improve CPU inference
* `--device` now defaults to "auto" instead of None, and reporting adjusted
* Progress bars silenced in non-interactive sessions (e.g. SLURM logs)
* Refactoring to prepare for lazy module support

## [v2.2.0](https://github.com/SwiftSeal/resistify/releases/tag/v2.2.0) - 2026-06-10

* Reverted to jackhmmer nlrexpress backend due to degraded motif prediction
* Included additional kinase domain in prr identification pipeline

## [v2.1.0](https://github.com/SwiftSeal/resistify/releases/tag/v2.1.0) - 2026-03-23

### New features
* `resistify download` utility has been added to pre-fetch all model data, suitable for pipelines etc. More info in README!
* Domain plots now placed in a compressed directory to prevent thousands of files being created
* Motif predictors retraining with data augmentation - prediction accuracy in non-canonical NLRS (fusions, fragmented etc) is improved
* README improvements

### Bug fixes
* Fixed a bug that caused RLPs to not be correctly reported in result table
* TMbed tokenizer updated for newest transformers version
* FastPLM repo frozen to prevent unexpected model changes

## [v2.0.1](https://github.com/SwiftSeal/resistify/releases/tag/v2.0.1) - 2026-03-06

### New features
* Package versioning relaxed
### Bug fixes
* Fixed a bug that could result in CNL misclassification

## [v2.0.0](https://github.com/SwiftSeal/resistify/releases/tag/v2.0.0) - 2026-03-05

Exciting times! Resistify is now really really fast.

### New features

* The previous NLRexpress `jackhmmer` backend has been completely replaced by a new classifier that uses ESM2 8M embeddings. It is substantially faster and in most cases more accurate. It can be accelerated via GPU and MPS, but CPU inference is also very fast. Motif predictions will change as a result of this new model. As part of this, the TIR motifs have temporarily been removed. This is not expected to change classifications.
* The plotting method has been changed - plots are now generated as SVGs (one per sequence), and are generated by default in the results directory. Plots can be hidden with `--no-draw`.
* More HMMs have been added to the default NLR database, including Pfam-A LRR models. This should improve domain annotation accuracy slightly, but otherwise should not affect classification accuracy.
* HMMER dependency has been replaced by `pyhmmer` - it should be slightly faster and more stable.
* There has been a lot of refactoring - refer to the README.md for up-to-date result formats.

### Bug fixes

* Probably added a few with this update - raise an issue if you find any...

## [v1.3.0](https://github.com/SwiftSeal/resistify/releases/tag/v1.3.0) - 2025-06-27

### New features
* Newer releases of `pytorch` were incompatible with the method used when model data was downloaded manually. `download_models` has been revised to *exclusively* use `$HF_HOME` and `$TORCH_HOME`, or the default model storage locations if these variables are not set. The `--models` argument has been removed - instead, users should use `$HF_HOME` and `$TORCH_HOME` if they wish to specify an alternative cache location.
* Some quality of life improvements.

### Bug fixes
* Turns out `download_models` was accidentally downloading a set of model data that was never used! Total download size is now 10G smaller...

## [v1.2.1](https://github.com/SwiftSeal/resistify/releases/tag/v1.2.1) - 2025-06-16

### Bug fixes
* A new build of HMMER causes jackhmmer to fail when installed alongside resistify, which would silently fail (https://github.com/SwiftSeal/resistify/issues/67). Now tested explicity and exits if jackhmmer is non-functional.

## [v1.2.0](https://github.com/SwiftSeal/resistify/releases/tag/v1.2.0) - 2025-06-05

### New feature
* Plots can now be produced from the results directory! Simply run `resistify draw --query $sequence $results_directory` to generate a plot of domains. This feature is available for both NLRs and PRRs.

### Bux fixes
* Fixed a mistake in the `prr` module where the score thresholds for certain domains (e.g., LysM) were too high. I recommend rerunning any previous results.
* Similar and adjacent domains now correctly merge in `prr`, and reported correctly in `domains.tsv` - previously, the majority of annotations were only present in `annotations.tsv`.

Also made various changes which should improve performance slightly.

## [v1.1.5](https://github.com/SwiftSeal/resistify/releases/tag/v1.1.5) - 2025-01-29

* Switch nlrexpress multiprocessing to use spawn by default to prevent freezes in the prr pipeline

## [v1.1.4](https://github.com/SwiftSeal/resistify/releases/tag/v1.1.4) - 2025-01-23

Resistify is now published!

* Updated citation details
* No other changes

## [v1.1.3](https://github.com/SwiftSeal/resistify/releases/tag/v1.1.3) - 2025-01-16

* Improved progress logger

## [v1.1.2](https://github.com/SwiftSeal/resistify/releases/tag/v1.1.2) - 2025-01-15

* Fixed a bug where `--coconat` and `--retain` would cause a crash
* Changed how NLRexpress multiprocessing is handled to prevent rare crash/log issues
* Switched build system to pixi
* Added test suite

## [v1.1.1](https://github.com/SwiftSeal/resistify/releases/tag/v1.1.1) - 2025-01-09

* Fixes a critical error introduced to prr pipeline in v1.1.0

## [v1.1.0](https://github.com/SwiftSeal/resistify/releases/tag/v1.1.0) - 2025-01-09

* Switch logging system to `loguru` for improved logging performance in certain subprocesses
* Fixed a bug that rarely led to valid CNLs being discarded, introduced in v0.6
* CoCoNat process restructured for legibility
* Improvements to classification system
* Support for `rich` removed (no more progress bars 😢) due to switch to `loguru`

:shipit:

## [v1.0.1](https://github.com/SwiftSeal/resistify/releases/tag/v1.0.1) - 2025-01-06

* Numpy multithreading is now limited to 2 threads per subprocess with threadpoolctl
* Number of threads can be limited with `--threads`, `-t`

## [v1.0.0](https://github.com/SwiftSeal/resistify/releases/tag/v1.0.0) - 2024-12-16

*No changes!*
Accidentally released a v0.70.0 on conda instead of v0.7.0, so releasing v1 to fix.

## [v0.7.0](https://github.com/SwiftSeal/resistify/releases/tag/v0.7.0) - 2024-12-16

* HMMER searches now use recommended per-profile thresholds rather than a generic cutoff. Expect minor changes in NLR classification for partial or highly degraded NLRs, and the PRR classification will be much more stringent! As a result of this change, the E-value argument has been dropped.
* Long processes now have dynamic progress bars, and output static % progress logs.
* More verbose warning if running PRR pipeline CPU-only mode.
* Will now dynamically assign chunksize if not set manually for improved performance.
* Extracellular length of PRRs is now reported. 
* Can now take gzipped fasta files as input
* If no NLRs/PRRs are detected, Resistify will no longer produce an error code 1. It will instead exit without error and produce empty output files.
* Removed bioconda as a dependency - should reduce dependency resolving time slightly and improve image size
* Fixed a significant bug where nlrexpress multiprocessing could silently freeze for "reasons". As a result of this change, debug logging for all nlrexpress subprocesses is disabled.

## [v0.6.3](https://github.com/SwiftSeal/resistify/releases/tag/v0.6.3) - 2024-12-09

* Fixed a bug where '.' characters would result in a crash. '.' is now treated the same as '*' - removed if at end of sequence and sequence skipped if internal

## [v0.6.2](https://github.com/SwiftSeal/resistify/releases/tag/v0.6.2) - 2024-12-03

* FASTA parser now warns and continues if internal stop codons detected
* Sequences <28aa now rejected as they could sometimes cause errors
* TMbed now runs prior to NLRexpress, filtering out non-PRR sequences prior
* Signal peptide status reported in results.tsv for PRRs
* Length of total LRR domain now reported under LRR_Length in results.tsv
* Improved logging

## [v0.6.1](https://github.com/SwiftSeal/resistify/releases/tag/v0.6.1) - 2024-11-29

Reduced dependency restrictions, particularly the restriction on `scikit-learn` which allows `python<3.13` to be used.
Added warning suppression for `scikit-learn`

## [v0.6.0](https://github.com/SwiftSeal/resistify/releases/tag/v0.6.0) - 2024-11-22

### What's new in v0.6.0?

The release of `v0.6.0` has brought a number of changes to `Resistify`.
First, you'll note that there are now two modes available - NLR and PRR - which identify NLRs and PRRs respectively.

The NLR pipeline is largely the same, but has received multiple performance improvements which should allow it to utilise more threads simultaneously and significantly reduce memory usage.
As a result of these changes, the `--threads` mode has now been removed which was a bit of a lie anyway, as numpy would use them all regardless.
The `--ultra` setting has been renamed as `--retain`.

The PRR pipeline is new to `Resistify` and is currently in development.
It uses a re-implementation of [TMbed](https://github.com/BernhoferM/TMbed) to predict transmembrane domains, from which it will identify and classify RLP/RLKs according to a [recently described classification system](https://doi.org/10.1016/j.molp.2024.02.014).
Feel free to give it a try and offer suggestions!
Due to other commitments I can't currently benchmark this properly and make no guarantees to its accuracy yet.

## [v0.5.2](https://github.com/SwiftSeal/resistify/releases/tag/v0.5.2) - 2024-11-07

* Resistify now uses all available threads by default
* Dependencies have been reduced due to switch away from PyPi
* Improved argument descriptions
* Performance improvements

## [v0.5.1](https://github.com/SwiftSeal/resistify/releases/tag/v0.5.1) - 2024-10-29

Fixed bug where `--ultra` could pass empty N-terminals to `--coconat` resulting in error.

## [v0.5.0](https://github.com/SwiftSeal/resistify/releases/tag/v0.5.0) - 2024-10-25

* Resistify can now use `CoCoNat` to improve coiled-coil domain annotations. Currently, this mode is experimental and optional.
* Classification system revised to be more consistent and to prevent certain edge cases.
* `domains.tsv` has now been split into `domains.tsv` and `annotations.tsv`, which represent the merged and raw annotations respectively.
* `--batch` mode has been provided to allow users to run Resistify in smaller batches which should help limit memory usage on larger inputs.
* A bunch of refactoring and improved internal file handling.

## [v0.4.0](https://github.com/SwiftSeal/resistify/releases/tag/v0.4.0) - 2024-10-14

Fixed a regression where TIR HMM profiles were incorrectly handled.
Fixed a regression where input fasta files larger than 100k sequences were rejected - should have been sequences more than 100k in length!
Adjacent domains are now collapsed prior to classification (e.g., TNNL would now be TNL rather than TN).
Sequences classified as NLRs are now reported in `nlrs.fasta` for ease-of-use.
Improved `README.md`.

## [v0.3.0](https://github.com/SwiftSeal/resistify/releases/tag/v0.3.0) - 2024-08-19

### What's Changed
* 0.3.0 by @SwiftSeal in https://github.com/SwiftSeal/resistify/pull/13
* Motif sequences are now included in output
  * `motifs.tsv`: new col Downstream_sequence, Motif_sequence, Upstream_sequence
* Better input fasta handling
  * \>100k inputs restricted
  * Internal stop codons now cause error
* Refactoring
  * `domains.tsv`: col E-value now E_value
  * domain indexes are now zero-indexed
* Debugging now available with `--debug`

## [v0.2.2](https://github.com/SwiftSeal/resistify/releases/tag/v0.2.2) - 2024-05-27

### What's Changed
* 0.2.2 by @SwiftSeal in https://github.com/SwiftSeal/resistify/pull/9

## [v0.2.1](https://github.com/SwiftSeal/resistify/releases/tag/v0.2.1) - 2024-05-17

### What's Changed
* `--ultra` - a new mode has been added which retains non-NLRs for motif searching.
* Better logging (Apparently emojis are "unprofessional" 🤔)
* Bug fixes

Conda distribution might be delayed slightly due to some problems on their end!

## [v0.1.1](https://github.com/SwiftSeal/resistify/releases/tag/v0.1.1) - 2024-04-25

### What's changed?

* Multithreading - there is now the option of running the jackhmmer process on multiple threads, providing a large performance increase
* Sensitivity - domain annotation thresholds were adjusted as a result of internal testing
* Reporting - The results table will now report the string of motifs identified per-sequence, aiding in spot checking problematic sequences. MADA and C-JID domains are now only reported in their respective TRUE/FALSE columns

