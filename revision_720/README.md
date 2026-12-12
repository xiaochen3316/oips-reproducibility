# Assembly Context and Candidate Ranking in Oligomeric Protein Pocket Analysis

This directory reproduces the **720-candidate primary analysis** for the revised manuscript. It contains 21 protein–ligand structures in 12 operational protein groups. A separate directory contains results for 16 additional structures. The development and supplementary panels answer different questions.

## Reproduce Table 1

From the repository root, run `python revision_720/verify.py` with Python 3.10 or later. The script uses the standard library and requires no network connection. For the distance sensitivity analysis, append `--cutoff 3` or `--cutoff 5`. The default cutoff is 4 Å.

The script verifies SHA-256 checksums and source membership, measures each center's minimum distance to a designated ligand heavy atom, recomputes priorities from archived modules and evaluates first-hit ranks. At 4 Å it checks each structure and method against the archived case results. It also checks the three supplementary summaries. It starts from normalized detector measurements and archived candidate definitions. Running the original detectors requires the respective software and inputs.

| Ranking | Top 1 | Top 3 | Top 5 | MRR | Mean preceding entries |
|---|---:|---:|---:|---:|---:|
| Fixed weights, continuous distance | 12 | 18 | 19 | 0.7310 | 1.143 |
| Without oligomeric relevance | 14 | 17 | 19 | 0.7516 | 1.095 |
| Equal weights | 12 | 18 | 19 | 0.7136 | 1.286 |
| Support count | 7.15 | 13.95 | 17.00 | 0.5352 | 2.833 |
| Native P2Rank | 19 | 20 | 21 | 0.9325 | 0.238 |

Each structure contributes at most one hit per cutoff. Support-count results are expectations over uniform random orderings of tied candidates. P2Rank uses its own 83 predictions. MRR is the mean reciprocal rank of the first reference-near candidate. Proximity to a designated ligand measures localization.

## How the historical 733 candidates relate to the 720 candidates

Both groupings use the same 1,564 mappable records from 1,742 archived predictions. The archived spatial annotations were insufficient for 178 records (113 DoGSiteScorer and 65 DoGSite3). The revised grouping consolidates the mapped predictions into 1,418 within-tool units and 720 integrated candidates. All 720 enter the analysis.

Exactly 688 candidate pairs have identical source membership. The remaining 45 historical groups correspond to 32 revised groups. Regrouping means that the 720 candidates are not a strict subset of the original 733. For record-level comparisons, join on raw_row_id. Candidate IDs are local to a grouping. See [source assignments](data/version_source_rows.csv) and [group correspondence](data/version_733_to_720.csv).

## Data guide

| Manuscript location | Files and interpretation |
|---|---|
| Figure 1 and Table S1 | [Case inventory](data/case_inventory.csv), [record mapping](records/tool_record_to_cluster_v2_mapping.csv), [exclusions](records/excluded_unmappable_records.csv). The case inventory uses old_candidates for the historical count and OIPS_candidates for the revised count. |
| Figures 3 and 4A, Tables 1–2, S4 and S8 | [First hits and contact strata](data/figure3_4A_and_contacts.csv), [case results](data/distance_cases_720.csv), [P2Rank](data/p2rank_native.csv). Negative delta means earlier recovery upon adding oligomeric relevance. Chain contact uses a 4 Å heavy-atom cutoff. |
| Figures 4B–D | [Continuous scores and contributions](data/continuous_scores_720.csv), [component inputs](data/candidate_components_720.csv), [rank sensitivity](data/candidate_ranks.csv). Use score_continuous and continuous_rank for the revised fixed-weight rule. The original curve is included for sensitivity analysis. |
| Figure 5, Table 3 and Figure S1 | [Candidate centers, core and envelope](records/cluster_v2_candidates.csv), [source membership](records/cluster_v2_membership.csv), [normalized features](records/features.csv), [structure manifest](data/structure_manifest.csv) and [reference atoms](data/reference_heavy_atoms.csv). |
| Table S2 | [96 weight settings](data/weight_scenarios_720.csv) and [case results](data/weight_cases_720.csv). Both original and continuous curves are tabulated. |
| Table S3 | [Selection and reuse](additional_16/structural_panel_inventory_16.csv) and [panel results](additional_16/). |
| Tables S5–S7 and reference-far panels | Run the cutoff options above. [Archived diagnostics](diagnostics/) include the original-curve threshold, group bootstrap and leave-one-group-out results and two 105-candidate reference-far panels. See the continuous-curve results in data/ for the revised ranking. |

The fixed module weights for cross-tool support, geometry, ligandability, oligomeric relevance and evidence completeness are 0.22, 0.18, 0.24, 0.24 and 0.12. Missing modules are omitted and available weights renormalized. The continuous interface-distance score interpolates between (4 Å, 100), (8 Å, 70), (16 Å, 22) and (26 Å, 10), with constant end values. For active interfaces its coefficient within oligomeric relevance is 0.20.

## Supplementary structures

- Seven paired P2Rank comparisons give 5/7 assembly and 4/7 pooled-chain Top-3 hits at 4 Å.
- Three SiteMap and CavityPlus comparisons give 1/3 for each ranking rule. Follow-up analyses of 5UO7, 7KDB and 7LFX reuse structures from the assembly panel.
- Six archived source-level diagnostics identify the specified local-support versus center discrepancy in 4FBP.

These panels report component-level checks. The 16 structures are counted once each. The tables contain derived measurements and case outcomes. Prepared coordinates derive from the PDB entries identified in the structure manifest. Cite the respective PDB entries and structure publications. The repository's third-party terms apply to source software and measurements.
