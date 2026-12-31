# Installed metapredict check on two sources of the same sequence

**28 December 2026 · A2, B1 and M1 · Linux CPU.**
[Lesson 14](../../docs/cookbook/14_installed_disorder.md) accompanies
the [fixed control](metapredict_check.py) and its [failure tests](test_metapredict_check.py).
This is a local engineering check for [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).

**Outcome.** Two independent workers recovered the same 91 unrounded
scores from the same letters. The FASTA parser changed one letter
in a synthetic control. Direct input rejected the original letter.
ProteinMT withheld the incompatible profile. The existing public
`review_position_profile` supports this use. Keep live prediction in the
checkout study pending a separate scientific evaluation and provider
review. The check accepts no user-supplied protein or model.

## Which protein reached the method?

Reuse the [doublecortin inputs and source terms](dcx_domains.md#inputs-and-reuse).
One input is the stored UniProt O43602 sequence version 4 at zero-based
positions 169 through 259. The other is the complete deposited construct
of [5IP4](https://www.rcsb.org/structure/5IP4), read for D and E through
MolSysMT. The deposited record is available separately from the loaded
coordinates. No letters are inferred for missing residues. These two
readings of a single construct count as one scientific case.

| Question | Observed answer |
| --- | --- |
| Do the two complete inputs agree? | Yes, all 91 letters. The input SHA-256 over ASCII was `7f082c344ebaec443f304d85a4d29b7c3478d7b2e0b9b75a176eea13b10ce9fe`. |
| What would a conversion of observed groups supply? | D has 80 residues and E has 84. The check rejects shortened inputs before execution. |
| Which groups carry a score at position 83? | ProteinMT places the same original position on groups 298 and 378. |
| What happens at position 84? | D has a gap and E has group 379. The score remains on the complete input in both views. |
| Did scores match? | Yes, inside each process and across both processes. SHA-256 over 91 consecutive little-endian float32 values was `0bfbdb530950cf950b97ff7f729db42da7b0ae8e6cd267ad67243555a5b5209f`. |

The method call used V3 on CPU, clipping to [0, 1] with rounding off,
NumPy output and domain decomposition off. The digest tests exact
reproduction of this run, including the serialization back to the
parent. Other CPUs and numerical libraries may change the last bits.
A mismatch requires investigation before updating the reference. It
does not by itself measure scientific disagreement.

## The nonstandard letter control

With the synthetic string `ACDUEF`, direct input raised `ValueError`
naming U. Feeding the same letters to the default FASTA stream yielded
`ACDCEF` alongside the scores, consistent with the
[documented input behavior](https://metapredict.readthedocs.io/en/latest/faq.html).
Passing the **returned** letters into `PositionProfile` identified the
mismatch at zero-based position 3 and withheld every score on the original.
The local result cannot determine what happened in the [CAID3 submission](caid_disorder.md#coverage-before-performance).

For a future operation, make the input source explicit, retain the
effective letters and refuse an unsupported input before a conversion
could go unnoticed. Project results onto a selected copy only through
its verified mapping. A structure alone need not contain the full
deposited sequence.

## Environment

Use the [tested molecular environment](family_profile.md#family-and-structure-controls)
and the existing [5IP4 reader](dcx_domains.py). The review used Linux
x86-64, CPython 3.14.10, pip 26.2.2, conda-forge GCC 16.2.0,
NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, requests 2.34.2,
urllib3 2.8.0 and tqdm 4.70.1. The suite libraries included ArgDigest
`0.17.1+10.g39e10ff`, DepDigest `0.15.2+7.g60179c1` and SMonitor
`0.23.0+7.g0319f65`.

Acquisition was separate. Verify the [metapredict source release](https://pypi.org/project/metapredict/3.1.1/),
the [PyTorch CPU wheel](https://download.pytorch.org/whl/cpu/torch/)
and the remaining wheels from PyPI against the file list below. The
release had no Linux wheel. Its build requires Cython, NumPy,
setuptools ≥77 and versioningit 2.x. The CPU wheel requires setuptools
below 82. We used 81.0.0 and versioningit 2.3.0 in temporary directories,
leaving the active installation unchanged. The source package compiles
a required extension even for the score-only call.

| File for this run | Bytes | SHA-256 |
| --- | ---: | --- |
| `metapredict-3.1.1.tar.gz` | 18,457,470 | `537198f53ab5ed3a3c2fb43a038f5bf217bfa3d0d2c348fbef53f803887f350f` |
| `cython-3.3.2-cp314-cp314-manylinux2014_x86_64.manylinux_2_17_x86_64.manylinux_2_28_x86_64.whl` | 3,459,780 | `0b2b865e94b0464bc3e1b4aeee4b9224b19727e26ba2b53c535eb6c9729c1822` |
| `fsspec-2026.9.0-py3-none-any.whl` | 221,738 | `8dd6e646e99ea382bd85f97a45e6b526a442d79423a7dc673f1e2756d05fcb5f` |
| `getsequence-3.0.1-py3-none-any.whl` | 143,662 | `8e076e666c4853cb8d7c0c7e2eae46264df4e6f378a8813fc154d539cf6e3483` |
| `mpmath-1.3.0-py3-none-any.whl` | 536,198 | `a0b2b9fe80bbcd81a6647ff13108738cfb482d481d826cc0e02f5b35e5c88d2c` |
| `protfasta-0.1.27-py3-none-any.whl` | 95,132 | `a08827984509fd606ba1f6194ebf9060f7451edc9606036204b36cd96dd13e8f` |
| `setuptools-81.0.0-py3-none-any.whl` | 1,062,021 | `fdd925d5c5d9f62e4b74b30d6dd7828ce236fd6ed998a08d81de62ce5a6310d6` |
| `sympy-1.14.0-py3-none-any.whl` | 6,299,353 | `e091cc3e99d2141a0ba2847328f5479b05d94a6635cb96148ccb3f34671bd8f5` |
| `torch-2.12.1+cpu-cp314-cp314-manylinux_2_28_x86_64.whl` | 192,273,506 | `618120d79360688595e61162147d37e1d69fc3f2e13d60584a1eb6a74c74735a` |
| `versioningit-2.3.0-py3-none-any.whl` | 35,035 | `2401d957c587904d481a9a2e87bb64fbad0f40f76c54d42f1c92ed176c751f84` |
| `metapredict-3.1.1-cp314-cp314-linux_x86_64.whl` | 18,340,168 | `6bba84b2f2523737aca4280cf1de44db7d58d863c40ebdf05551b4e42c3d1fb0` |

The last row records the wheel built during the check. Local build
metadata can change that digest. The installed V3 checkpoint was
`metapredict/backend/networks/epoch099_val_loss1107.08.ckpt`, 787,781
bytes, SHA-256 `3209c42d91a77dc5828618c7835ebc5dd912f56d43d0111d3c3c36138d9739a8`.
The source and installed copies agreed. Distribution metadata gives
`3.1.1` and `metapredict.__version__` printed `3.1.01`. The control
checks distribution versions, resolves the actual import locations,
checks the V3 file before import and observes the checkpoint read.
The network label alone cannot identify these bytes.

To repeat the build in a disposable copy of the development environment,
stage the first ten files under `$INPUTS`. Use that directory only for
the verified inputs. The test used two temporary target directories with
the same interpreter. The following commands assume a POSIX shell and
a fresh `$WORK` outside the checkout.

```bash
set -eu
test -n "$WORK" && test -d "$INPUTS" || exit 1
python -m pip install --no-index --no-cache-dir --no-deps --target "$WORK/deps" "$INPUTS"/*.whl
export PYTHONPATH="$WORK/deps${PYTHONPATH:+:$PYTHONPATH}"
python -m pip wheel --no-index --no-cache-dir --no-deps --no-build-isolation --wheel-dir "$WORK/built" "$INPUTS/metapredict-3.1.1.tar.gz"
python -m pip install --no-index --no-cache-dir --no-deps --target "$WORK/engine" "$WORK/built"/*.whl
export PYTHONPATH="$WORK/engine:$PYTHONPATH"
python -m devguide.evidence.metapredict_check --installed
```

## Execution and failure evidence

The [installed command](../../docs/cookbook/14_installed_disorder.md#reproduce-the-provider-check)
uses DepDigest and its SMonitor diagnostic for missing metapredict.
Only the explicit live check starts workers. Each runs on the active
interpreter with a 90-second timeout, one requested thread per numerical
runtime, no visible CUDA device, weights-only loading and private
temporary caches. Each process receives only the pinned sequence via
standard input. No prediction service or credential is involved.

| Input | Provider import (s) | First call (s) | Peak worker RSS (KiB) |
| --- | ---: | ---: | ---: |
| Stored interval | 6.4643 | 0.0256 | 355,448 |
| Deposited construct | 6.0816 | 0.0230 | 355,980 |

These timings exclude parent-side molecular work and worker startup.
They are observations for this single case. Installed temporary
dependencies and engine files occupied about 770 MB before cleanup.

The parent and workers blocked Python network operations. Both workers
also denied child processes. Each blocked an IPv6 socket creation
during urllib3's local capability check and a Matplotlib `fc-list`
request. Neither required a connection or a download. Python audit
hooks do not establish isolation of arbitrary native code.

With the provider absent the diagnostic identified the requirement.
On disposable copies of the installed files, a missing checkpoint,
a same-length one-byte change and an import shadow all stopped the
check before inference. No replacement was fetched. The
[offline tests](test_metapredict_check.py) exercise those failure
classes, a simulated timeout, changed input, mismatched profiles and
out-of-range values.

```bash
python -m pytest --receptor=llm devguide/evidence/test_metapredict_check.py
```

## Disposition

The package source includes an MIT notice from Ryan Emenecker and the
Holehouse Lab. No third-party code, weights or score vectors are bundled
here. Model and output reuse terms still need owner review. CPU execution
on this fixed case does not qualify another build, accelerator or model.
The [published CAID3 comparison](caid_disorder.md) tested archived outputs.
It supplies no evidence of exact checkpoint equivalence.

Before adopting a provider, the ProteinMT maintainers should assess this
installed revision against independent labels, document possible family
and training overlap, and repeat the coverage and comparator analysis.
Define the response to unsupported letters, missing sequence provenance
and different constructs. Revisit on changes to the build, model, parser,
device, precision, reference, intended use or applicable terms. See the
[phase 5 review](../implementation_plan.md#phase-5--prediction-and-representation).

**31 December 2026.** The [coordinated CPU replay](installed_review.md#fixed-disorder-controls)
repeated this test on a fresh build and evaluated the installed method
on the pinned CAID3 population. The score comparison, family counts
and outstanding qualification questions are recorded there.
