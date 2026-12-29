# Microglia and mitochondria

What programmes the mitochondria of microglia: cell identity, time of day, or disease?

**Status:** the identity question has been taken end to end, including two independent
replication attempts. The result is negative and is reported below. The circadian track
has not been started.

## Notebook

`01_sall1_mitochondria.ipynb`: loads three public count tables, scores every MitoCarta 3.0
pathway, and asks whether loss of microglial identity changes the mitochondrial programme.

## The question

Microglia lose their identity programme when *Sall1* is removed. Mitochondrial biogenesis is
expensive, and a cell that changes state might be expected to change what it spends on
mitochondria. Does it?

## What the first dataset showed

Microglia lacking the *Sall1* enhancer were compared with wild-type littermates
(GSE226092, three replicate pairs), scoring every MitoCarta 3.0 pathway with at least
15 measured genes.

Forty-nine pathways were tested. Fourteen reach q < 0.05 in a gene-level competitive test,
and every one of them shifts downward: OXPHOS (q = 1.3e-11), OXPHOS subunits (q = 3.2e-11),
the mitochondrial ribosome, complex I subunits, mitochondrial translation and protein import.
General metabolism does not reach the threshold, so the shift is specific to mitochondrial
biogenesis rather than to metabolism at large.

The effect is fragile within that dataset. Samples were paired by replicate, because
replicate rather than genotype was the largest source of variation. Within every pair the
knockout scored lower, but at the level of samples rather than genes no pathway reaches
p < 0.05 (lowest p = 0.125, complex V, paired t-test on three pairs). Gene-level q values
treat genes as independent and are therefore over-confident; the sample-level test has
almost no power with three pairs.

This was recorded as a hypothesis to be tested elsewhere, not as a finding.

## The replication attempts

**An independent laboratory, conditional knockout.** Differential expression for
*Sall1*-deficient against wild-type microglia was taken from E-MTAB-5077 (Buttgereit et al.,
2016) through the EBI Expression Atlas. The identity phenotype reproduces: all twelve marker
genes move in the same direction as in the enhancer knockout, with *Sall1* itself at
log2FC -3.0. The mitochondrial phenotype does not. Agreement across shared pathways is
Spearman rho = -0.04, and the core OXPHOS pathways are marginally positive.

**A different perturbation, the same pipeline.** Conditional deletion of *Smad4*, which
acts downstream of the same identity programme, was analysed from the same count table as
the enhancer knockout (GSE226091), through the same code. The identity phenotype reproduces
strongly: again all twelve markers agree in direction, and several, including *Tmem119*, are
affected more severely than in the enhancer knockout. The mitochondrial phenotype is absent.
Of fifty pathways tested, none reaches q < 0.05; the lowest q value is 0.92, and the core
pathways are slightly positive.

![Mitochondrial pathways across three perturbations](three_perturbations.png)

## Conclusion

The decrease in mitochondrial biogenesis is not a general consequence of losing microglial
identity. It is absent in an independent laboratory's conditional knockout and absent in a
second perturbation that disrupts identity at least as severely, processed through identical
code. Within its own dataset it was already fragile, carried largely by one of three
replicate pairs and never significant at the level of samples.

A weaker alternative remains open: the enhancer knockout removes *Sall1* far more completely
(log2FC -8.1, against -1.4 and -3.0 in the two replications), so a threshold effect cannot be
excluded. The marker data argue against it, since the *Smad4* knockout perturbs identity as
strongly without touching mitochondria.

One observation survives. Mitochondrial translation factors shift downward in all three
datasets (-0.299, -0.063, -0.052). The two replications are small and neither is significant,
so this is a direction worth watching rather than a result.

## Method

Counts were converted to counts per million, log2 transformed, and filtered to genes measured
in at least three samples. Pathways were taken from MitoCarta 3.0 (mouse) and tested
competitively against all other measured genes with a Mann-Whitney U test, corrected across
pathways by Benjamini-Hochberg. Sample-level scores are the mean of per-gene z-scores.
Public data only; no raw files are stored in this repository.

## Public data

- Sall1 enhancer knockout and Smad4 conditional knockout microglia: GEO
  [GSE226092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226092) and
  [GSE226091](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226091)
- Sall1 conditional knockout microglia: ArrayExpress
  [E-MTAB-5077](https://www.ebi.ac.uk/gxa/experiments/E-MTAB-5077), via the EBI Expression Atlas
- Glial circadian atlas (planned): GEO
  [GSE261698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261698)
- MitoCarta 3.0, Broad Institute

## Author

Melike Cansel Eren, ORCID [0000-0001-8629-6145](https://orcid.org/0000-0001-8629-6145)
