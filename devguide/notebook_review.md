# Can a scientist inspect every public result in a notebook?

**29 December 2026.** The ten [course lessons](../docs/cookbook/README.md)
below exercise all 22 public functions through 78 successful direct calls.
The [installed API checks](../tests/test_public_api.py) also verify help
text, resolvable return types, public exports and a notebook display for
each result type, including both frame and series returns. This is a
local interface review. An independent scientist has yet to assess
discoverability and interpretation.

## What the examples let a reader check

Names are relative to `proteinmt`. Lengths are the largest IPython text
display in this sample, in characters. A pair shows the change from
local ProteinMT revision `bd7c4914e9f6235d33290f678722091f7a4d025a`.
These are observations for the stated inputs. Longer labels, issue
lists and different quantity backends can change the lengths.

| Function | Lesson | Calls | Length | Check in the returned result |
| --- | --- | ---: | ---: | --- |
| `characterization.get_structural_regions` | 1 | 1 | 93 | Recover the complete helix from groups 4 and 9 despite a repeated request. |
| `characterization.get_residue_environment` | 1, 2 | 2 | 119 | Inspect exposure when the chain is unresolved, then distinguish 38 frames from five helix extents. |
| `characterization.compare_structural_regions` | 1 | 1 | 134 | Group 77 changes extent while retaining its assignment. |
| `characterization.compare_assignments` | 1 | 1 | 111 | Reuse the same map and retain unpaired reference group 248. |
| `characterization.compare_residue_environments` | 2 | 1 | 150 | Follow one lost contact to the two distances on either side of the cutoff. |
| `family.get_conservation_profile` | 2, 3, 8 | 5 | 132 | Count occurrences and samples separately and preserve insertion columns. |
| `family.compare_conservation_profiles` | 3, 8 | 2 | 120 | Check the contributors when a frequency changes. |
| `family.review_family_sampling` | 3 | 1 | 104 | Distinguish reweighting from insufficient coverage. |
| `family.project_family_environment` | 2, 8, 10, 11 | 4 | 88 | Relate group index, reference position and alignment column without treating them as interchangeable. |
| `family.assess_domain_architecture` | 8 | 4 | 86 | Overlapping intervals count once. Conflicting placements can leave coverage unknown. |
| `function.assess_functional_annotation` | 10 | 9 | 155 | A supported source claim can have no status on a fragment. |
| `variant.compare_forms` | 4 | 1 | 311 → 99 | Inspect preparation differences independently of sequence. |
| `variant.compare_proteoforms` | 21 | 7 | 120 | A map stopped by the cell budget cannot establish zero sequence changes. |
| `variant.review_observation` | 4 | 3 | 441 → 95 | A mismatched reading retains the source and withholds the value. |
| `variant.review_contrast` | 4, 20 | 7 | 1,591 → 203 | Distinguish an absent reading from an unavailable forecast comparison. |
| `biophysics.review_folded_fraction` | 4 | 1 | 1,305 → 96 | A decrease to exactly 0.5 does not cross strictly below 0.5. |
| `biophysics.review_folding_ddg` | 4 | 1 | 791 → 284 | Reversing the process changes the direction of a bound. Keep the relation next to the quantity. |
| `biophysics.assess_folding_evidence` | 21 | 1 | 96 | Retain one energy report across two models. |
| `biophysics.review_proteoform_ddg` | 21 | 7 | 145 | Separate eligibility for the whole pair from eligibility at a substitution. |
| `biophysics.review_position_profile` | 11 | 4 | 92 | Preserve a reported zero alongside unscored and excluded positions. |
| `biophysics.compare_properties` | 12 | 11 | 206 | Read subtraction order, reporting limits and the reason for a blocked comparison. |
| `design.assess_design` | 20 | 4 | 102 | Inspect each requirement separately as evidence becomes available. |

## Follow the measurement into its records

Five direct result types expanded the original forms or nested readings.
Their IPython summaries now show IDs, values and exclusions. Run
[lesson 23](../docs/cookbook/23_myoglobin_contrasts.md#inspect-the-result-in-a-notebook)
as a separate check. Five further objects reached through the results
expanded their sequences, molecular context or complete source records.
To compare versions, keep the new lesson and its fixture fixed and
change only the `proteinmt` package. Use `len(pretty(expression))`
with the IPython import below.

| Expression after lesson 23 | Before → after | What to check next |
| --- | ---: | --- |
| `reference` | 354 → 199 | Read `reference.sequence` for letters. A missing sequence has unknown length. |
| `pulse` | 824 → 169 | Inspect `pulse.exchange` for the sampled delays. |
| `contexts[65].selected_sites[0]` | 3,644 → 221 | Read group ID and index, reference position and column together. Follow `.environment` for molecular detail. |
| `thermal.for_position(122).placements[0]` | 1,945 → 82 | A selected group can have a substitution at the mapped position. |
| `review.entries[1]` | 1,608 → 279 | Read the three sets of issues separately. The reported value stays on `.record`. |

These summaries change IPython plain text only. Ordinary `repr`,
constructor arguments, attributes and the scientific decisions stay
available. The [site checks](evidence/test_myoglobin_contrasts.py)
exercise all five paths without an IPython runtime dependency.

## Reproduce the function sample

Use CPython 3.14.10, IPython 9.18.1 and the [tested checkout](optional_engine_review.md).
Run this cell at the repository root. Temporary wrappers measure results
returned to the lesson code, including its local helper functions.
Calls inside providers and fixtures are excluded. The lesson runner gives
each lesson a fresh namespace. The wrappers are removed on exit.

```python
import io
import sys
from contextlib import ExitStack, redirect_stdout
from functools import wraps
from inspect import isfunction
from unittest.mock import patch

from IPython.lib.pretty import pretty

import proteinmt as pmt
from devguide.evidence.test_checkout_lessons import COURSE, test_checkout_lesson

lengths = {}


def measured(operation, key):
    @wraps(operation)
    def call(*args, **kwargs):
        result = operation(*args, **kwargs)
        if sys._getframe(1).f_code.co_filename.endswith(".md"):
            lengths[key].append(len(pretty(result)))
        return result

    return call


with ExitStack() as patches, redirect_stdout(io.StringIO()):
    for area in pmt.__all__:
        module = getattr(pmt, area)
        for name in module.__all__:
            fn = getattr(module, name)
            if isfunction(fn):
                key = f"{area}.{name}"
                lengths[key] = []
                patches.enter_context(patch.object(module, name, measured(fn, key)))
    for number in (1, 2, 3, 4, 8, 10, 11, 12, 20, 21):
        (path,) = COURSE.glob(f"{number:02}_*.md")
        test_checkout_lesson(path.name)

assert all(lengths.values())
for key, sizes in lengths.items():
    print(key, len(sizes), max(sizes))
```

## Next independent review

Give a reader the loaded system and the sources before the answers.
Ask them to find the original group, account for the offset at Val66,
explain the missing column at Leu149 and identify what would be lost
if the construct assumption were withdrawn. Record which steps required
the API reference, a helper from the checkout or direct inspection of
source code. The current exercise still needs explicit interval selection
and two separate experimental reviews. Use reader feedback to decide
whether those steps need better examples or a new public operation.
