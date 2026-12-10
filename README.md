# HFpEF myocardial programs across models and treatments

This repository contains the analysis archive for version **v2.0.0** of “A human-first framework maps myocardial programs across HFpEF models and treatments” by Rongxin Liu and Yusheng Niu, Qingdao University.

## Start here

- `01_Targeted_Analysis/` contains the R2 scripts and tables. The three comparisons are QC adjustment, disease-score reconciliation, and matched-animal rescoring. The exclusion summary reuses the R1 saved classifications.
- `06_研究资料/scripts/` contains the original analysis and figure source scripts. Its `metadata/` directory contains cohort crosswalks and original module, ortholog, and treatment definitions.
- `07_返修/` contains intact analysis-stage paths for R1 revisions, the frozen 26-module manifest, source tables R1–R29, and the sample-mapping alternatives.
- In GSE236584, the conditional primary mapping uses processed matrix column prefixes. The alternative uses GEO treatment fields linked via the description aliases. The exclusion analysis omits all 12 columns for this dataset. Neither GSM-to-column assignment is independently confirmed.

## R2 replay from included derived inputs

Run from this folder with Python 3.14 and R 4.6.1. The R script uses data.table 1.18.6.1, edgeR 4.10.1 and limma 3.68.4. The Python script was tested with NumPy, pandas and SciPy listed in the archived software records.

```powershell
python 01_Targeted_Analysis/score_references.py . replay
$qc = Join-Path ([IO.Path]::GetTempPath()) 'hfpef_qc_inputs'
New-Item -ItemType Directory -Force $qc | Out-Null
Copy-Item -LiteralPath '06_研究资料/metadata/HFpEF_pseudobulk_sample_manifest_v1.tsv','06_研究资料/metadata/HFpEF_projection_modules_v1.tsv','06_研究资料/results/phase1/pseudobulk/Cardiomyocyte_pseudobulk_counts.tsv.gz','07_返修/run_20261104_core_v1/source_data/human_QC_sensitivity.tsv' -Destination $qc
Rscript 01_Targeted_Analysis/mitochondrial_qc.R $qc $qc $env:HFPEF_R_LIB
```

Set `HFPEF_R_LIB` to a library containing the specified dependencies. Point `HFPEF_ROOT` to this folder for historical R scripts that use that variable. The small ASCII staging directory for the R2 QC replay avoids Windows locale-dependent path decoding.

## Original and R1 analysis order

1. Retrieve SCP3342 from the Single Cell Portal, along with GEO GSE245034, GSE249409, GSE236584, GSE329125 and GSE249412. Place deposited files at the paths expected by the respective preparation scripts. GEO matrices and samples can be retrieved using the series accession and the sample manifests in `06_研究资料/metadata/`.
2. From `06_研究资料`, run Phase 1 pseudobulk construction and human discovery, then Phase 1.5 condensation. Use the original fixed definition files for downstream projections. Use MSigDB 2026.1.Hs and the recorded Hallmark/Reactome inputs for a from-raw research replay.
3. Run Phase 2 mouse input preparation, mouse disease models and fidelity scoring in that order. Use the bundled Ensembl 115 mapping or the ortholog retrieval script. Run Phase 3 treatment input preparation, treatment modeling and restoration. Run Phase 4 engineered tissue preparation and modeling, then Phase 5 matched nuclear localization. Each phase's corresponding `make_figure` or `make_figures` script builds its base display from that phase's results.
4. In the R1 core v1 folder, run the QC/composition calculation and the retained score summaries. In core v2, use `shared.R` with `permutation.R` under its recorded dataset arguments, then `permutation_summary.py`. `flip_identity.R` supplies the alternative mapping. `sensitivity.py` and `unified_reference.py` produce the threshold and reference sensitivities. Separate scripts in round3_delivery cover sex, HFrEF and the deposited-layer analysis.
5. In round4_validation, retrieve Inácio mRNA reads from ENA PRJEB62450/ERP147540, RNA reference sequences from Ensembl release 99, and the study's clinical supplement. Run metadata preparation, reference preparation, kallisto quantification (0.46.1), `analyze_independent_cohort.py` and `independent_clinical_sensitivity.py`. The included derived gene abundance table provides an alternative scoring input. Ye PRJNA879763/SRP435751 was assessed for design/access. No Ye expression estimates are supplied.
6. Source-file headers and the original phase paths document the derived inputs required by the figure builders. R2 uses the same main figures and includes the revised graphical abstract SVG. The historical scripts and saved results are provided for inspection. A full from-raw R1 rerun was outside the scope of R2 and was not performed on this release candidate.

## Sources and rights

Original software is available under the [MIT license](LICENSE). See [DATA_LICENSE.md](DATA_LICENSE.md) for data terms, attribution and instructions for obtaining or reconstructing external inputs. The archived deposit should retain these separate terms.

## Version and citation

See [RELEASE_NOTES.md](RELEASE_NOTES.md) for the content associated with v2.0.0 and [CITATION.cff](CITATION.cff) for the author metadata.

