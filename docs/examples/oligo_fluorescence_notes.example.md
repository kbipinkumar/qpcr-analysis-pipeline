Operator: Jane Doe

# Objective
Compare hybridization and quenching efficiency of synthetic fluorescent probes across thermal read stages.

## Fluorescent Oligos
- Probe_A
- Probe_B

## Complement Oligos
| Name | Role | Target Probe |
| --- | --- | --- |
| Comp_A1 | Unlabeled Complement | Probe_A |
| Quench_B1 | Dark Quencher Complement | Probe_B |

## Plate Samples
| Sample | Description |
| --- | --- |
| Oligo | Fluorescent Oligo Only (reference control) |
| Probe_A + Comp_A1 | Probe_A with Complement |
| Probe_B + Quench_B1 | Probe_B with Quencher Complement |

Note: For quenching and comparison calculations, the `.eds` plate setup itself must include a sample named `Oligo` (case-insensitive) for each relevant read/dye/target group; changing this Markdown description does not rename `.eds` samples.

## Read Temperatures
- Read 1 (Pre): 25 °C
- Read 2 (Stage 2): 50 °C
- Read 3 (Post): 25 °C
