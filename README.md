# Microglia and mitochondria

What programmes the mitochondria of microglia: cell identity, time of day, or disease?

**Status:** in progress. Data loading and quality control are complete for the Sall1 dataset; pathway analysis has not been run yet.

## Notebooks
- `01_geo_files.ipynb`: lists the public files, loads the count tables, and checks the Sall1 samples (marker genes and PCA)

## Planned analyses
1. **Identity:** does loss of SALL1 change mitochondrial pathways?
2. **Clock:** are mitochondrial genes rhythmic in microglia?

## Public data
- Sall1 enhancer knockout microglia: GEO GSE226092 (doi:10.1038/s41590-023-01528-8)
- Glial circadian atlas: GEO GSE261698 (doi:10.1038/s41593-025-02067-1)
- MitoCarta3.0, Broad Institute

Raw data are not stored here.
**Status:** in progress. The Sall1 dataset has been analysed end to end; the result and its limitations are below. The circadian dataset has not been started.

## Result so far: Sall1 and mitochondrial pathways

Microglia lacking the *Sall1* enhancer were compared with wild-type littermates
(GSE226092, three replicate pairs), scoring every MitoCarta 3.0 pathway with at
least 15 measured genes.

**What the data show.** Forty-nine pathways were tested. Fourteen reach q < 0.05
in a gene-level competitive test, and every one of them shifts downward: OXPHOS
(q = 1.3e-11), OXPHOS subunits (q = 3.2e-11), the mitochondrial ribosome, complex
I subunits, mitochondrial translation and protein import. General metabolism does
not reach the threshold, so the shift is specific to mitochondrial biogenesis
rather than to metabolism at large.

**How far it can be pushed.** Samples were paired by replicate, because replicate
rather than genotype was the largest source of variation: all Rep1 samples scored
high and all Rep3 samples low, whatever their genotype. Within every pair the
knockout scored lower, but at the level of samples rather than genes no pathway
reaches p < 0.05 (lowest p = 0.125, complex V, paired t-test on three pairs). The
gene-level q values treat genes as independent and are therefore over-confident;
the sample-level test has almost no power with three pairs.

**Conclusion.** Loss of *Sall1* is associated with a coordinated downward shift in
the mitochondrial biogenesis programme. The direction is consistent across all
three replicate pairs, the magnitude is not, and three pairs cannot establish the
effect. This is a hypothesis to be tested in an independent dataset, not a
finding.

## Author
Melike Cansel Eren, ORCID: https://orcid.org/0000-0001-8629-6145

