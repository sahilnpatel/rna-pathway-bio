# RNA Pathway Bio

This agentic workflow builds on [my bioinformatics study of non-small cell lung cancer](https://github.com/sahilnpatel/circrna-mirna-mrna). It connects published RNA interactions to identify other candidate circRNA–miRNA–mRNA pathways and uses reviewers and critics to check the evidence for each link. This implementation excludes FNDC3B, hsa-miR-885-3p, and MCM5 from candidate generation. It accepts interaction tables from other human disease contexts. The optional expression module currently supports primary tumors.

## Run the included discovery experiment

Use Python 3.12 and its standard library. Run these commands from the repository root.

```sh
python3 run.py --out discovery-results.json
python3 -m unittest discover -v
```

The example produces four candidates. Three recover published triplets. The fourth connects hsa_circ_0020714 to ROR1 through hsa-miR-30a-5p across two studies. Different treatment contexts make this a hypothesis. See [sources and limitations](SOURCES.md) and the [saved output](example-results.json). The benchmark checks assembly and provenance. It has no labeled negative set from which to estimate precision.

## Discover other paths

Supply two normalized interaction exports. The engine joins every compatible pair on the exact mature miRNA arm. Rows can describe independent edges from different resources. Record the database release or publication identifier for each row and use a consistent identifier for the same source. Database versioning, row provenance and identity resolution belong in the import. The program reads local records and does not harvest or continually update databases.

```sh
python3 run.py --circ circ-edges.csv --targets target-edges.csv --out discovery-results.json
```

| Input | Required columns |
|---|---|
| circRNA interactions | circ, host, mir, evidence, context, source |
| mRNA interactions | mir, gene, evidence, context, source |
| Optional normalized expression | cohort, histology, patient, specimen, sample_type, assay, feature, value |

Use human circBase IDs or stranded GRCh37/38 junctions such as GRCh38:chr1:100-200:+ (0-based half-open), arm-specific human miRNAs, and approved gene symbols. Harmonize aliases, genome builds and contexts before import. Evidence is predicted, experimental, or curated. The importer checks syntax. It does not authenticate the evidence labels. A shared citation indicates the same source identifier appears on both edges. Different identifiers alone cannot prove independent cohorts or an unpublished mechanism.

For expression testing, add `--expression normalized.csv`. Use one primary tumor specimen per patient per cohort and set sample_type to primary_tumor. The assay values are circ_bsj_normalized (back-splice junction), mature_mirna_normalized (arm-specific), and mrna_normalized. Each pair uses overlapping specimens within cohort and histology. The output reports matched counts, Spearman rho, two-sided permutation p and BH-adjusted q across planned edge-by-stratum tests. A minimum of 10 matches is a processing floor, not evidence of adequate power. With 1,999 shuffles, the smallest attainable p is 0.0005. Large screens may need a higher-resolution testing design. Coexpression is descriptive. Covariate adjustment, independent replication, survival modeling and physical interaction validation remain separate research tasks.

## Multi-agent review

With OPENAI_API_KEY configured in the environment, use the following command to send aggregate evidence to the OpenAI Responses API. Specimen and patient columns stay in the local analysis. Source and context fields included in the review must contain only public annotations.

```sh
python3 run.py --live-review --out reviewed-results.json
```

Three low-effort reviewers cover RNA identity, interaction provenance and statistical interpretation. Each stage has a separate critic call. A revision goes back to the stage reviewer once with the critic's reasoning. Missing evidence or unresolved disagreements hold that batch. An extra-high-effort supervisor receives the aggregate records and review history before accepting the report. Model agreement cannot increase a candidate's scientific evidence level. The result file contains the decisions and evidence digest.

The default worker and critic use gpt-5.4-mini. The supervisor uses gpt-5.4 with xhigh reasoning. Set RNA_REVIEW_MODEL or RNA_SUPERVISOR_MODEL to choose compatible models. Each batch uses up to 13 API calls and incurs usage charges. The default budget is one batch. For a larger input, the program reports the required batch count before sending anything. Set --max-review-batches explicitly for larger reviews. Each supervisor reviews its own batch, and the run is reviewed only when every batch passes. Exit status 2 records a held review, including missing credentials. The shipped example ran without a live model call.

[Original NSCLC research](https://github.com/sahilnpatel/circrna-mirna-mrna)

## Reproduce the study-specific screen

The default run checks nine criteria for each candidate. The full discovery list retains hypotheses for inspection. Only candidates that pass all nine checks appear in `qualifying_candidates`. Every check uses pass, fail or unknown. Missing data keep a candidate out of the qualifying list. Source records establish traceability, and scientific measurements must be supplied for the other criteria.

```sh
python3 run.py --circ study-circ.csv --targets study-targets.csv --out seven-candidates.json
python3 study_audit.py seven-candidates.json --out gate-report.json
```

For additional evidence, supply the same candidate-keyed JSON to run.py with --study-evidence or to study_audit.py with --evidence. See RULES and the boundary tests for the expected input fields. To use measured RNA associations, add --expression to run.py. The gate audit checks every available cohort in both LUAD and LUSC. The seven-candidate run with only the two supplied CSVs has seven source-traceability passes and 56 unknown checks. None qualifies.

| Specialist | Required evidence |
|---|---|
| Abundance | Exact circular isoform ranks 1–50 in a lung cancer CircNet expression export. |
| Predictor agreement | PITA, miRanda and TargetScan each support the same circRNA and mature miRNA arm. |
| Gene Ontology | The target-list GO analysis supplies term IDs and a source. The study gave no numeric GO cutoff. |
| Signature survival | Median-split overall-survival log-rank p < 0.05 for the target-gene signature in pooled TCGA LUAD and LUSC. |
| Interaction sources | A source is recorded for each of the two interactions. Different sources can nominate a cross-study hypothesis. |
| mRNA expression | Tumor versus normal log2 fold change ≥ 0.5 with p < 0.05 in both LUAD and LUSC. |
| miRNA–mRNA association | Revised test using the measured mature arm and matched target mRNA. Require ≥10 pairs, negative correlation and BH-adjusted q < 0.05 per stratum. The original paper used a negated target score and gave no minimum correlation magnitude. |
| mRNA survival | Same pooled survival design applied to the individual mRNA, with log-rank p < 0.05. |
| Functional follow-up | Revised statistical criterion using the median mRNA split and all 22 prespecified GSVA comparisons. At least one BH-adjusted q must be < 0.05. |

The study audit runs the numeric and provenance checks locally. For optional model review add --live-review to the study_audit.py command. Each of the nine specialists gets a low-effort worker and a separate critic call. A revision returns to the worker once. A hold is recorded and the remaining gates are still inspected when the API is available. One xhigh supervisor reconciles review decisions. A clean review uses 19 API calls. Model decisions never change scientific pass, fail or unknown status. The separate run.py --live-review flag runs the earlier three-role general review.
