# Protein representations

**Proposed scope.** A representation merits a standalone operation when
a downstream consumer can use it independently and explain what each axis
means. Keep incidental hidden features inside the provider adapter.

## Representation contract

| Level | Logical axes | Information needed at readback |
| --- | --- | --- |
| Token | occurrence, token, channel | Tokenizer revision, special tokens, padding and input spans |
| Residue | occurrence, source position, channel | Token aggregation, original positions, exclusions and mask |
| Whole protein or domain | occurrence, region, channel | Regional boundaries, pooling, weights and effective coverage |
| Pair | occurrence, first site, second site, optional channels | Ordered maps for both axes, direction, symmetry claim and units |
| Structure conditioned | Any declared axis with explicit structure evidence | Selected copies, state, coordinate or feature digests and map to original axes |

Keep model revision, weight digest, layer, numerical precision, preprocessing,
normalization, shape, serialized dtype and array digest together. For large
outputs store a verified artifact reference. Preserve the origin of a
cached result, including the effective model inputs and any stochastic settings.

## Worked position control

Consider an input with five positions. A provider emits seven tokens
including two delimiters. The token map is `[null, 0, 1, 2, 3, 4, null]`.
A whole-protein mean intended over the five source positions must exclude
the delimiters. If the input was clipped after position 2, only three
positions contributed. Expose position coverage 3/5 even when the pooled
vector has the same dimension. A full-length request must be able to reject
that result.

Allow multi-token positions or tokens spanning several positions only
with a declared reduction rule. For overlapping windows retain the
bounds, duplicated positions, weighting, gaps and context lost at each
boundary. Reassemble by occurrence and source position. Test repeated
headers, a residue transformed by preprocessing and a window crossing a
domain boundary.

## Comparability and interpretation

Before comparing vectors, check the provider family, checkpoint, layer,
conditioning, axis, preprocessing, masks and normalization. Equal dimensions
do not imply common coordinates. A learned projection needs its own
version and evaluation population. Keep generic linear algebra in existing
numerical tools. ProteinMT owns the biological interpretation and the
permitted comparison.

An embedding distance alone cannot establish function, evolutionary
relatedness or a physical interaction. Assess added value against a simple
sequence baseline with the same split, downstream estimator and eligible
subjects. Report precision sensitivity, memory, coverage and performance
by family. Prevent a near-duplicate reference from appearing in both
development and evaluation data. Treat embeddings and their reference
identifiers as potentially sensitive.

**Exit condition.** An independent reader can resolve a value back to
the exact contributing positions and explain incompatibility with a second
representation. See [benchmark R1](scientific_benchmarks.md#r1-representation-coverage).
