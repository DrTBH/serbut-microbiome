# Data

## `16S/`: processed 16S rRNA sequencing (run MMF.16S.351)

Fecal samples sequenced by the Duchossois Family Institute Microbiome Metagenomics Facility (University of Chicago): Illumina MiSeq, V4–V5 region, processed with dada2 v1.18.0 and classified to genus with the RDP classifier v2.13 (minimum bootstrap 80). These are the files cited in the paper's data availability statement, unchanged.

| File | Contents |
|---|---|
| `MMF.16S.351_TarynBeckman.finalPhy_rdp.rds` | **Main input.** phyloseq object (ASV counts, taxonomy, sample metadata). Read with `readRDS()`. |
| `MMF.16S.351_TarynBeckman.otuTable_rdp.csv` | ASV count table: one row per sample, one column per ASV |
| `MMF.16S.351_TarynBeckman.taxTable_rdp.csv` | Taxonomy for each ASV (Kingdom to Genus) |
| `MMF.16S.351_TarynBeckman.metaTable_rdp.csv` | Sample metadata (one row per sample) |
| `MMF.16S.351_TarynBeckman_get.otuTable_rdp.csv` | Long format: one row per sample × ASV, with metadata, taxonomy, read count and percentage |
| `MMF.16S.351_TarynBeckman.asv_seqs.fasta` | ASV sequences |

ASV IDs look like `ASV00002;seqs=24417148;samples=5878`: the facility-wide ASV number, total reads and number of samples it appears in.

**Key metadata columns**

| Column | Meaning |
|---|---|
| `sampleID` | Sample name, e.g. `MMF.16S.351_D10` |
| `sampleid` | Time point letter + mouse number, e.g. `D10` = time point D (week 6), mouse 10 |
| `group` / `treatment` | Water, NaBut, SerBut, or WT (wild-type reference) |
| `mouse.strain` | `Apoe-/-` or `B6` (C57BL/6 normal-diet reference; excluded from the analysis) |
| `mouse.number` | Mouse ID, matching `Mouse Number` in the pathology table |
| `reads.in`, `reads.out`, `nseqs` | Read counts before and after filtering |

62 samples: 59 from ApoE–/– mice (time points A and D) and 3 from wild-type mice.

## `pathology/pathology_by_mouse.csv`

One row per ApoE–/– mouse at the end of the 6-week study. Blank cells were not measured; those mice are excluded from the regression.

| Column | Meaning |
|---|---|
| `Mouse Number` | Mouse ID (matches the 16S sample number) |
| `Plaque % Heart` | Aortic root plaque area (%) |
| `CD45 Count` | CD45⁺ leukocytes in the aorta (flow cytometry) |
| `CD11b+CCR2+ count` | CD11b⁺CCR2⁺ monocytes in the aorta |
| `CD11c+ MHCIIhi Count` | CD11c⁺ MHCII^hi cells in the aorta |
| `LDL-C/Chol` | LDL cholesterol as % of total cholesterol |
| `HDL-C/Chol` | HDL cholesterol as % of total cholesterol |
| `Chol` | Total plasma cholesterol |
| `Trig` | Plasma triglycerides |
| `Butyrate` | 1 if the mouse received butyrate in either form (NaBut or SerBut), else 0 |
| `Seryl` | 1 if the mouse received SerBut, else 0 |

Some column headers end in a space; the scripts trim them.

Units and methods for each readout are described in the paper's Methods.
