# Design card: coverlace (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.105 | 0.083 |
| VAMB | 0.250 | 0.250 |
| SemiBin2 | 0.100 | 0.083 |
| QuickBin | 0.203 | 0.250 |
| CONCOCT | 0.400 | 0.333 |

CONCOCT explains the largest share of this tool's components alone (0.333).

## Outside the library

RUS is 0.417: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.389; counting it as unexplained gives 0.444.

The reference tools score 0.429 to 0.714 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.417, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| noise_model | `noise_model/composition_uncertainty/length_dependent_variance/input_calibrated` | textbook | Multinomial sampling variance of k-mer frequencies falls with sequence length (standard statistics). | coverlace.py:326-357; coverlace.py:334-355; coverlace.py:355-355; coverlace.py:641-644; coverlace.py:420-420 |
| noise_model | `noise_model/depth_uncertainty/sampling_error_of_mean/delta_method_log` | textbook | Standard error of a mean and the delta method (standard statistics). | coverlace.py:374-378; coverlace.py:370-378; coverlace.py:373-375; coverlace.py:409-420; coverlace.py:419-419 |
| distance | `distance/noise_normalised_statistic/variance_weighted_sum/additive_chi_square` | textbook | Chi-square type distance, squared differences divided by their variances (standard statistics). | bincore.c:174-174; bincore.c:181-185; bincore.c:185-185; coverlace.py:647-652 |
| refinement | `refinement/merge/statistical_merge_test/threshold_tests` | textbook | Model selection by the Bayesian information criterion (Schwarz 1978). | coverlace.py:521-535; coverlace.py:524-524; coverlace.py:529-530; coverlace.py:722-730 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| refinement | Two-way profile splitting starts with a member farthest from the unweighted feature mean and a second member farthest from the first, alternates hard nearest-profile assignment with weighted profile updates, and accepts a split when the resulting profiles exceed a variance-normalized separation threshold. | No family/method fits: the split family contains only marker-guided splitting, graph bipartition, and mixture-model splitting based on improved model fit. This procedure uses no markers or graph and fits no probabilistic mixture or model-selection criterion. Hard two-profile iteration alone does not satisfy mixture_model_split, and main-clustering kmeans cannot be used as a refinement node. |

Slots in which the mapping found no component: auxiliary_evidence, graph_construction.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v1, 157 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
