# Independent cohort validation definition

Locked before inspecting disease effects in either independent cohort.

All 26 PROJECTION_READY human modules, their original gene cores, lineage provenance and UP/DOWN orientation are frozen. No reselection by replication results. Cohorts are analyzed separately. Inácio is HFpEF versus aortic-stenosis surgical referents (6/4), Ye is HFpEF versus CAD surgical referents (16/14); neither referent is healthy myocardium.

Prefer full deposited sample-level expression with an unambiguous crosswalk. If no full matrix can be obtained, quantify complete mRNA FASTQs with native Windows kallisto 0.46.1 against full Ensembl release 99 GRCh38 cDNA plus ncRNA. Do not quantify miRNA libraries as mRNA. Retain transcript-to-gene-symbol mappings from FASTA headers, sum transcripts to genes, and preserve ambiguous/missing mappings explicitly. No analysis based only on a selected DEG list. Any incomplete read reconstruction must be identified as incomplete, not full validation.

For single-end Inácio libraries, fragment mean/SD are not supplied. Quantification assumptions are 200/20 bp, unstranded when strand information is not independently resolved; alternate 150/20 and 250/20 are technical checks only if feasible. These assumptions are not disease-derived optimizations. Paired-end Ye libraries use estimated fragment distribution. Read sample counts, pseudoalignment metrics and technical status must be retained. Do not delete a biological sample based on its module effect.

Primary score uses summed gene TPM, log2(TPM+1), per-gene z standardization over all samples in that cohort, then the mean fixed-core score, multiplied by original human orientation (DOWN=-1, UP=+1). Eligible genes require TPM>=1 in at least the smaller group size across the entire cohort, independently of group membership, and nonzero variance. A module requires >=15 uniquely resolved measured core genes and >=60% frozen-core coverage. Report original gene counts, retained genes and failure reasons for all 26.

Primary independent disease effect is the oriented score difference HFpEF minus surgical reference, with 95% Welch t interval and two-sided Welch P; small-sample Hedges g is descriptive. BH correction across all estimable modules within each cohort; no pooling with earlier discovery or revision families. Positive oriented effect is the original HFpEF direction; also report negative effects and all NA. Direction proportions are descriptive because overlapping modules are dependent. If Ye individual age/sex metadata are complete, age+sex adjusted score OLS is a separate sensitivity, not a replacement chosen by significance. Inácio group summaries do not permit invented individual covariates.

This tests independently sourced bulk myocardial correspondence to the fixed programs, not replication within the original cell types or HFpEF specificity against healthy subjects. Analytical software, input hashes and completion limits are disclosed.


## Metadata amendment before disease-effect inspection
2026-11-05 12:37 Asia/Shanghai. The original supplementary PDF was recovered via Europe PMC supplementaryFiles after primary download endpoints failed. Visual inspection of source Table S1 established individual age, sex, weight and BMI for all ten Inacio donors, including an explicit Ctrl_3/4/6/7 to ENA Control_3/4/6/7 alias crosswalk. Prior ENA-only metadata are preserved. Group fields agree independently with ENA descriptions. No cohort module disease effects have yet been computed or inspected; six complete sample quantifications existed at this point.

The fixed Welch primary comparison and all 26 cores/coverage rules remain unchanged. Add exploratory age-only OLS (intercept+disease+centered age, residual df7) and age+sex OLS (df6), with separate BH across estimable modules within each model. Do not choose between these models by P value, add disease interactions or fit BMI/comorbidity terms in n10. Report all directions, intervals, P and q including NA; this amendment is a newly added sensitivity, not a prospectively specified original endpoint. RIN and other unreported sample-level technical metadata remain unavailable.
