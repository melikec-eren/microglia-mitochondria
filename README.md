# Microglia and mitochondria

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25789218.svg)](https://doi.org/10.5281/zenodo.25789218)

What programmes the mitochondria of microglia: cell identity, time of day, or disease?

**Status:** three questions, taken end to end. Identity gave a negative result, time of day a
positive one tested against two independent atlases, and niche a positive one tested against
three independent datasets.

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
observations, so their tight clustering is partly structural; what the comparison does
show is that the mitochondrial genome's own transcripts are also rhythmic.

**Conclusion.** In microglia and in astrocytes, respiratory chain transcripts rise and
fall together within a narrow window of the day, peaking about three hours ahead of
*Dbp*. The pattern survives a within-batch control, is specific to OXPHOS rather than to
MitoCarta as a whole, and is not disrupted in APP/PS1.

**Limitations.** One dataset, one laboratory. Batch and time of day cannot be fully
separated in this design, and the genome-wide figure of 25 per cent rhythmic genes is
probably inflated by it; the enrichment and phase clustering tests are ratios and are far
less affected. Cross-group phase comparisons were done pairwise after unpaired circular
means proved misleading twice. The published analysis of this dataset reports rhythm
reprogramming under amyloid pathology using different methods; nothing here contradicts
that, and the negative result above applies only to the narrow question of OXPHOS phase
clustering.

---

## Part three: does it hold outside this dataset?

The finding above rests on one experiment from one laboratory. Two independent circadian
atlases were analysed with the same code to test it.

**Twelve mouse organs, sampled every two hours** (GSE54650, Zhang et al. 2014, microarray).
*Dbp* peaks between 8.4 and 10.3 hours in all twelve organs, a concentration of 0.99 across
tissues, which validates the pipeline on an independent platform. OXPHOS clusters in eight
of the twelve (permutation p = 0.001), with within-tissue concentrations between 0.43 and
0.74. Its phase, however, is not fixed: adrenal 3.0, aorta 3.9, muscle 5.8, brown fat 6.1
and hypothalamus 7.4 hours, against heart 16.6, liver 19.4 and white fat 20.2. Across those
eight tissues the concentration is 0.29 and is indistinguishable from uniform (p = 0.53).
The clock reads the same hour in every organ; the mitochondrial programme does not.

Two of the four tissues where OXPHOS fails to cluster are brainstem and cerebellum. That
matches the bulk brain result in part two: where several cell types with different phases
are mixed, the pattern is averaged away. The interval measured in microglia, about three
hours ahead of *Dbp*, falls inside the range of the first group.

**Sixty-four baboon tissues, sampled every two hours** (GSE98965, Mure et al. 2018).
OXPHOS clusters in 39 of the 60 tissues analysed, several of them tightly (0.88 in one,
0.87 in another), the suprachiasmatic nucleus among them. The phenomenon is therefore not
confined to one species, one platform or one laboratory.

Here the tissues agree with one another more than in the mouse: concentration 0.52 across
the clustered tissues, p < 0.001, with 31 of 39 falling between hours 1 and 11. The
tissue-to-tissue spread seen in the mouse is weaker in the baboon, so that observation
should not be generalised.

The direction also differs. In the mouse OXPHOS usually precedes *Dbp* by two to six hours;
in the baboon it usually follows *DBP* by three to four. The mouse is nocturnal and the
baboon diurnal, and in the baboon the window in which OXPHOS falls corresponds to the active
phase, as it does for the mouse liver, heart and white fat. Timing set by the activity and
feeding phase rather than by a fixed offset from the clock would account for this, but two
datasets differing in species, platform and lighting cannot establish it.

**What stands.** Respiratory chain transcripts oscillate together within a narrow window of
the day across mammalian tissues. This holds in two independent datasets, two species and
two measurement platforms. It is present in isolated microglia and astrocytes and is lost in
mixed brain tissue, where cell types of differing phase cancel one another. The hour of the
window varies between tissues and does not sit at a fixed distance from the clock output.

---

## Part four: does the niche set the mitochondrial budget?

Part one asked whether losing microglial identity changes the mitochondria, and found that
it does not. This part asks the converse: cells of the same lineage that keep their identity
but live in different places. Microglia sit in the parenchyma behind the blood-brain barrier;
border-associated macrophages line the meninges, the perivascular spaces and the choroid
plexus; other tissue macrophages sit in the peritoneum, liver, lung and spleen.

**First dataset** (GSE128781, Van Hove et al. 2019): bulk RNA-seq of five sorted populations,
four replicates each. Identities were confirmed from markers before any test: microglia carry
*Sall1* at 8.4 and *P2ry12* at 12.3 with border markers near zero, while perivascular
macrophages carry *Pf4* at 10.0 and *Lyve1* at 6.0 with *Sall1* at zero.

Forty-five of 52 pathways differ between populations, almost all in the same order:
perivascular macrophages highest, microglia lowest. Part of that is a global shift, since the
whole MitoCarta set runs from -0.42 in microglia to +0.63 in perivascular macrophages. Testing
each pathway against the rest of MitoCarta, with its own genes excluded, leaves 42 of 52 still
differing, so the populations differ in how they allocate the budget and not only in its size.

**Second dataset** (GSE194432, Masuda et al. 2022, an independent laboratory): 45 samples
across development. The perivascular arm turned out to be uninformative rather than negative:
those samples carry a substantial microglial signature (*Sall1* 4.7, *P2ry12* 10.5, against 0.0
and 3.8 in the first dataset), so the contrast against microglia is attenuated by whatever
produces it. The microglia and meningeal populations are clean in both datasets, and that
contrast was used instead, pooling the two adult timepoints with timepoint in the model.

**Third dataset** (GSE122108, ImmGen): 412 samples across fourteen organs. Here the comparison
widens from brain borders to tissue macrophages at large: three microglial populations against
fourteen resting macrophage populations of the peritoneum, liver, lung and spleen, compared at
the level of populations rather than replicates. Three predictions made in advance from the
first two datasets were tested. Antioxidant and glutathione metabolism, detoxification and
xenobiotic metabolism are all lower in microglia, each with complete separation of the three
microglial populations from all fourteen others (p = 0.003, the smallest value this test can
return; q = 0.012). A fourth prediction, autophagy, failed.

![Mitochondrial budget across three datasets](microglia_niche.png)

**What holds across all three.** Every pathway tested points the same way in all three
datasets. Microglia spend relatively less on oxidative phosphorylation, the TCA cycle and
antioxidant and detoxification capacity, and relatively more on mitochondrial RNA processing,
ribosome assembly, translation factors and proteases. The size of the difference tracks how
far the comparison population sits from microglia: meningeal macrophages give the smallest
differences, all border macrophages together an intermediate one, and peripheral tissue
macrophages the largest.

**Limitations.** The eleven pathways are not independent of one another: complex V subunits sit
inside complex V, which sits inside the OXPHOS subunits, and the two RNA-processing sets
overlap. The agreement is better counted as three independent groups, respiratory chain,
antioxidant and detoxification, and mitochondrial RNA and protein turnover, each consistent
across three datasets. In the third dataset the three microglial populations come from one
pipeline and are not three independent observations. All scores are relative within MitoCarta
and say nothing about mitochondrial mass.

---
## Method

Counts were converted to counts per million, log2 transformed and filtered to genes
measured in a quarter of samples or more. Pathways come from MitoCarta 3.0 (mouse).
Part one used competitive gene-set tests (Mann-Whitney U against all other measured genes,
Benjamini-Hochberg across pathways) and sample-level scores built from per-gene z-scores.
Parts two and three used a 24 hour cosinor fitted by least squares, tested against an
intercept-only model with a nested F test, corrected by Benjamini-Hochberg across genes.
Phase clustering was measured by the mean resultant length and tested both against
uniformity (Rayleigh) and against size-matched random gene sets drawn from the same pool.
Cross-group phase comparisons were paired gene by gene.Part four scored each pathway against the rest of MitoCarta with its own genes excluded, and compared populations rather than individual replicates where several replicates shared a population. Public data only; no raw files are
stored in this repository.

## Code

The scoring, the nulls and the power calculations come from [mitoscore](https://github.com/melikec-eren/mitoscore), a small tested package pulled out of this work.

## Public data

- Sall1 enhancer knockout and Smad4 conditional knockout microglia: GEO
  [GSE226092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226092) and
  [GSE226091](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226091)
- Sall1 conditional knockout microglia: ArrayExpress
  [E-MTAB-5077](https://www.ebi.ac.uk/gxa/experiments/E-MTAB-5077), via the EBI Expression Atlas
- Glial circadian atlas: GEO
  [GSE261698](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261698)
- Twelve-organ mouse circadian atlas: GEO
  [GSE54650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54650)
- Baboon diurnal transcriptome atlas: GEO
  [GSE98965](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98965)
- MitoCarta 3.0, Broad Institute
- - Brain macrophage populations, bulk RNA-seq: GEO
  [GSE128781](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128781)
- CNS macrophage development: GEO
  [GSE194432](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194432)
- ImmGen mononuclear phagocytes: GEO
  [GSE122108](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122108)

## Author

Melike Cansel Eren, ORCID [0000-0001-8629-6145](https://orcid.org/0000-0001-8629-6145)
