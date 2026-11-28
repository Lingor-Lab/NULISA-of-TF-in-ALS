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
| `Secretome.csv` | Human Protein Atlas secretome annotation; only needed to re-create the UniProt files. |

These files are the versions used for the manuscript and are included because UniProt and the
Human Protein Atlas are updated regularly; re-running the retrieval code in
`scripts/01_data_preparation.R` (not run by default) may give different annotations.

- UniProt release 2025_04 ([uniprot.org](https://www.uniprot.org), CC BY 4.0): `UniProt_Data.csv`, `Uniprot_sequences.csv`, `Uniprot_subcellularlocalization.csv`
- Human Protein Atlas version 24.1, secretome ([proteinatlas.org/humanproteome/secretome](https://www.proteinatlas.org/humanproteome/secretome), CC BY-SA 4.0): `Secretome.csv`; secretion status in `UniProt_Data.csv` combines both sources
