# Microglia and mitochondria

What programmes the mitochondria of microglia: cell identity, time of day, or disease?

**Status:** both questions have been taken end to end. Identity gave a negative result,
reported in part one. Time of day gave a positive one, reported in part two.

## Contents

- `01_sall1_mitochondria.ipynb`: the identity analysis
- `02_circadian_mitochondria.ipynb`: the circadian analysis
- `circadian_*.py`: self-contained scripts for each circadian analysis. Each downloads
  its own data and can be run on its own.

---

## Part one: does losing microglial identity change the mitochondria?

Microglia lose their identity programme when *Sall1* is removed. Mitochondrial biogenesis
is expensive, and a cell that changes state might be expected to change what it spends on
mitochondria.

**What the first dataset showed.** Microglia lacking the *Sall1* enhancer were compared
with wild-type littermates (GSE226092, three replicate pairs), scoring every MitoCarta 3.0
pathway with at least 15 measured genes. Forty-nine pathways were tested. Fourteen reach
q < 0.05 in a gene-level competitive test, and every one of them shifts downward: OXPHOS
(q = 1.3e-11), OXPHOS subunits (q = 3.2e-11), the mitochondrial ribosome, complex I
subunits, mitochondrial translation and protein import. General metabolism does not reach
the threshold.

The effect is fragile within that dataset. Replicate rather than genotype was the largest
source of variation, so samples were paired by replicate. Within every pair the knockout
scored lower, but at the level of samples no pathway reaches p < 0.05 (lowest p = 0.125,
complex V, paired t-test on three pairs).

**The replication attempts.** Differential expression for *Sall1*-deficient against
wild-type microglia was taken from E-MTAB-5077 (Buttgereit et al., 2016). The identity
phenotype reproduces, with all twelve marker genes moving in the same direction and
*Sall1* at log2FC -3.0. The mitochondrial phenotype does not: Spearman rho = -0.04 across
shared pathways.

Conditional deletion of *Smad4* was then analysed from the same count table as the
enhancer knockout (GSE226091), through the same code. The identity phenotype reproduces
strongly, several markers more severely than in the enhancer knockout. Of fifty pathways
tested, none reaches q < 0.05; the lowest q is 0.92.

![Mitochondrial pathways across three perturbations](three_perturbations.png)

**Conclusion.** The decrease in mitochondrial biogenesis is not a general consequence of
losing microglial identity. It is absent in an independent laboratory's conditional
knockout and absent in a second perturbation that disrupts identity at least as severely,
processed through identical code. One observation survives: mitochondrial translation
factors shift downward in all three datasets (-0.299, -0.063, -0.052), small and not
significant in the two replications.

---

## Part two: does the time of day programme the mitochondria?

Data: a glial circadian atlas sampled every two hours across a day in constant darkness
(GSE261698, Sheehan et al.), with separate microglia, astrocyte and bulk preparations from
wild-type, APP/PS1 and aged animals.

**Validation.** Every gene was fitted with a 24 hour cosinor. All twelve core clock genes
are rhythmic in wild-type microglia and their phases hold their expected order: *Arntl*
and *Npas2* near hour 6, *Per1*, *Per2* and *Tef* near hour 23, *Dbp*, *Ciart* and
*Nr1d2* near hour 19. The absolute times are offset because the animals were free running
in constant darkness, but the intervals are right.

**The finding.** Of 17,648 genes measured, 25.1 per cent are rhythmic at q < 0.05.
MitoCarta genes are enriched among them (31.3 against 24.7 per cent, odds ratio 1.39,
p = 7.8e-06), but the informative result is phase. The 68 rhythmic OXPHOS genes peak
within a narrow window around hour 15, with a concentration of 0.58; random gene sets of
the same size cluster this tightly in fewer than one draw in a thousand. OXPHOS peaks
about three hours before *Dbp*.

![Phase of rhythmic genes](gene_phases.png)

**Why this is not an artefact.** Batch is partly confounded with time of day in this
design, so the analysis was repeated inside batch1 alone, where no batch difference can
act. The clustering holds: 65 genes, mean peak 15.9 hours, concentration 0.44,
permutation p = 0.001.

A second control came out of the same analysis. If the clustering came from a shift in
the overall proportion of mitochondrial reads, every MitoCarta gene would cluster
together. Within batch1 they do not (permutation p = 0.820 across 360 genes). Only OXPHOS
clusters. A global normalisation effect cannot select one gene set and leave the rest
alone.

**Astrocytes show the same thing, in a different batch.** Astrocytes were analysed inside
batch2, so a shared batch effect cannot explain both. OXPHOS clusters there as well
(concentration 0.49 against a background of 0.18). Taking the same 32 high-amplitude genes
in all three preparations, the mean peak is 15.7 hours in microglia, 17.0 in astrocytes
and 15.5 in bulk tissue.

![Phase by preparation](cell_type_phases.png)

Bulk tissue is therefore not a clean negative control, as it carries the same phase. What
distinguishes the isolated populations is that OXPHOS stands out against a dispersed
background there (excess +0.28 to +0.33), while in bulk the whole transcriptome is already
clustered and OXPHOS does not stand apart.

![Clock genes and OXPHOS across cell types](clock_vs_oxphos.png)

**Amyloid pathology and ageing.** In APP/PS1 microglia the genome-wide count of rhythmic
genes falls from 24.9 to 5.3 per cent, but the batch structure differs between genotypes,
so that comparison is not fair. Inside batch1 of each genotype, OXPHOS clustering is
essentially unchanged (0.43 against 0.44). A paired comparison, gene by gene, gives a
shift of +1.4 hours [+0.3, +2.5] for OXPHOS and +1.3 hours [+1.2, +1.4] for the rest of
the transcriptome; the difference is 0.1 hours, permutation p = 0.856. There is a global
offset between the two datasets and no shift specific to the respiratory chain.

![Paired phase differences, APP against wild type](phase_shift.png)

The aged group has 11 samples at 6 timepoints and yields no rhythmic genes at all. That is
a statement about power, not about ageing.

![Three groups](three_groups_phases.png)

**Where the rhythm is written.** Among respiratory chain subunits in microglia, the 62
nuclear encoded genes peak at 14.6 hours and the 13 encoded by mitochondrial DNA at 16.8
hours. The thirteen are transcribed as polycistrons and are therefore not independent
