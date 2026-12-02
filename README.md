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
