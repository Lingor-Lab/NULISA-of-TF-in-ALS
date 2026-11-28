# Data

The scripts expect the following files in this folder.

## Available on request (not included; individual patient data)

| File | Content |
|---|---|
| `Clinical_Data_external.csv` | One row per participant (n = 58): diagnosis, age at sampling and onset (exact, years), sex, disease characteristics (site of onset, disease duration, ALSFRS-R, progression rate, vital capacity, CSF NfL), wetting length per eye and in total, low/high TF volume, ophthalmic data, CSF/blood routine parameters. Key: `Patient` (study pseudonym). |
| `NULISA_target_means.csv` | Mean NPQ per target and biofluid across all samples measured on the NULISA plates (Figure 3b, Supplementary Figure 11). |
| `NULISA_Data_external.csv` | NULISA CNS Disease 120 panel results of all samples of these participants (projects P005 and P006 combined), long format: `Patient`, `SampleMatrixType` (`OTHER` = tear fluid, `CSF`, `SERUM`, `PLASMA`), `Target`, `NPQ`, plate, plate-specific limit of detection (`TargetLOD_NPQ`), detectability, NULISA sample QC. |

## Included (public data)

| File | Content |
|---|---|
| `UniProt_Data.csv` | Mass, net charge at pH 7 and secretion status per target (UniProt, Human Protein Atlas). |
| `Uniprot_sequences.csv` | Amino acid sequences and mass per UniProt ID. |
| `Uniprot_subcellularlocalization.csv` | UniProt subcellular location per UniProt ID. |
| `HPA_secretome.tsv` | Human Protein Atlas secretome annotation; only needed to re-create the UniProt files. |
