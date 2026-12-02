# Human lung cancer example records

Three reference triplets reconstruct published axes. A fourth joins evidence from different studies. These examples check graph assembly and evidence tracking. The three papers concern different axes, and each example uses the same paper for both edges. A successful run therefore provides no estimate of accuracy, independent replication, or literature novelty.

| Circular RNA and host | Mature miRNA and gene | Evidence behind the record |
|---|---|---|
| hsa_circ_0001727 (ZKSCAN1) | miR-330-5p and FAM83A | The authors report reporter evidence for the circRNA and FAM83A sites in NSCLC cell models. [Primary study](https://tlcr.amegroups.org/article/view/33492/html) |
| hsa_circ_0020714 (CD151) | miR-30a-5p and SOX4 | Figure 3 reports RNA association and two reporter comparisons. The reporters were evaluated in HEK-293T cells, with SOX4 expression examined in NSCLC cells. “NSCLC” records the broader study context. The figure legend and title identify hsa_circ_0020714, although a sentence in the results names circFGFR1 for the mutant comparator. [Primary study, Fig. 3](https://doi.org/10.20517/cdr.2021.100) |
| hsa_circ_0000284 (HIPK3) | miR-124-3p and STAT3 | The authors report context-dependent functional evidence in lung cell models. They discuss both direct targeting of STAT3 and an indirect route via IL6R. Both rows carry the conservative curated label. The circular-to-linear HIPK3 ratio and absolute circular transcript abundance are distinct measurements. [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7138221/) · [circBase identifier mapping](https://pmc.ncbi.nlm.nih.gov/articles/PMC11648509/) |

Publication-status screen on December 2, 2026 covered title searches for retraction notices and the primary publication records. No retraction notice surfaced for these three titles in that search. Recheck the linked records and any corrections when interpreting a future run. This screen does not verify the underlying experiments.

## Cross-paper discovery example

The additional ROR1 edge comes from an EGFR-TKI resistance study of a different exosomal circRNA (PMID 33952725). Combining this edge with the CD151 circRNA edge yields a candidate for review. Both sources use NSCLC models but examine different treatment contexts. A common disease label does not establish joint activity. This example makes no claim of literature-wide novelty.
