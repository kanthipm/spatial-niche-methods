# Niche-method evaluation pipeline

Goal: decide which niche-detection methods find biologically meaningful, reproducible microenvironments in the lab's
Xenium 5K glioma samples, and whether the complex methods reveal anything beyond cell-type composition. There is no
ground truth for niches, so methods are compared against each other, against two baselines, and against information
they were not shown. Anatomical region labels on public data are a side check, not the measure of performance.

Decided with Anna Corcoran and Mustafa Khasraw (email thread, November 2026), informed by Sun et al. 2026
(SACCELERATOR, Nat Methods, doi 10.1038/s41592-026-03194-8) and the segmentation benchmark (Nat Methods 2026,
doi 10.1038/s41592-026-03272-x).

## Steps

### 1. Prepare the samples (built)
Each sample becomes one folder: raw counts per cell, x/y position, cell type (`first_type`). All 5K panel genes are
kept. Gene selection, including the hidden gene set of step 6, happens here and nowhere else, so every method sees the
same genes.

### 2. Run the methods (built; two additions)
Nine methods from configs with the authors' defaults: BANKSY, NicheCompass, CellCharter, STAGATE, GraphST, BASS,
CytoCommunity, scNiche, GraphSAGE. Two baselines:

- **Cellular-neighbourhood baseline** (new): fraction of each cell type among a cell's k nearest cells, clustered to the
  target count. The procedure of Schürch et al. 2020 (Cell) and Goltsev et al. 2018. Sees cell types only. Tests whether
  a method finds anything beyond who sits next to whom.
- **GraphSAGE baseline** (built): a plain graph autoencoder on expression and the spatial graph, no biological priors.
  Tests whether the built-in biology of BANKSY or NicheCompass adds anything over a generic network.

Shared settings per dataset: neighbourhood size, number of niches, three seeds. Niche count: one fixed target for quick
runs; a sweep of three counts on the cluster (new flag), because forcing one count biases results (SACCELERATOR Fig. 2).
Everything else stays at the authors' defaults.

### 3. Two versions of every result (built)
Native labels as each method delivers them, and a standardised re-clustering of each method's embedding with one shared
Leiden pipeline (`benchmark/reconstruct.py`). Label-only methods are re-clustered on the neighbourhood composition of
their labels. Native shows what the method delivers; standardised shows its representation apart from its clusterer.

### 4. Compare the methods to each other (new)
Per sample: pairwise agreement between all runs (ARI), a consensus clustering (K-modes first; model-based as an option),
and a per-cell disagreement map (cross-method entropy after Hungarian label alignment, as in SACCELERATOR). Consensus is
built two ways, from all methods and from the concordant block, and each is reported with its distance from the
cellular-neighbourhood baseline. The disagreement map is the worklist for step 7.

### 5. Score every niche, not just every method (built; keep per-niche values)
For each niche of each run: marker genes (one-vs-rest), hidden-biology prediction (step 6), recurrence in the other
samples (signature matched one-to-one, never by niche id), spatial coherence, seed stability. The scripts compute these
per niche already; the change is to write the per-niche tables rather than only the run averages.

### 6. Make the biology checks honest (new)
A method that saw the hypoxia genes will find hypoxic niches; that is not validation. Two fixes:

- **Hidden genes** (do now): remove the gene-program genes (hypoxia, proliferation, interferon, vascular, Neftel states)
  from the methods' input in step 1, then test whether niches predict those genes on held-out cells. Costs NicheCompass
  some of its gene programs; noted, accepted.
- **Outside information** (ask): pathologist necrosis annotations against hypoxic niches (Anna's suggestion); H&E or
  protein if available.

Cross-sample recurrence (step 5) is the other independent check and is weighted accordingly.

### 7. Settle the disagreements (new)
For each region where methods disagree, compare the disputed niches on their per-niche scores. Recurrence across samples
and hidden-gene prediction carry the verdict. Markers help against the cellular-neighbourhood baseline. Spatial coherence
and seed stability describe but do not validate (a scattered niche can be real; a stable method can be stably wrong).
Anna and Mustafa receive the disputed regions with their verdicts and one question: does any of this match tissue they
recognise (necrosis, vessels, infiltrating edge, dense tumour)?

### 8. The central question: beyond cell types? (new)
For every niche: predict each biological program from cell-type composition alone, then ask whether knowing the niche
explains any of the remainder. Per method the output is one line: niches found; how many are cell-type mixes the
baseline also finds; how many carry extra information; how many of those recur in all samples.

### 9. Profiles, not a ranking (rewrite of aggregation)
Metrics grouped into named categories: biological validity, independence from cell types, reproducibility, spatial
organisation, robustness, cost. Equal weight within a category; categories correlated across methods to show which are
redundant (segmentation paper, Fig. 4). Each method gets a profile: what it agrees with, what it uniquely finds, whether
the unique finds pass steps 6 and 8. No single leaderboard.

### 10. Anatomy as a footnote (built)
DLPFC and STARmap with their region labels: ARI, NMI, AMI, Macro-F1 reported as one column at the end, with the caveat
that regions are anatomy, not niches, and methods built for cortical layers may not transfer to heterogeneous tumour.

## Rules that run through every step
- Seeds and parameter settings of one method are correlated; they are averaged into one unit before any comparison.
- "Different from the baseline" is not "better". A niche counts as a discovery only if it is different, recurs across
  samples, and predicts information the method was not shown.
- Heavy runs go to the cluster; the laptop runs one small job at a time.

## Status
| step | state |
|---|---|
| 1, 3, 5, 10 | built; step 5 needs per-niche tables written out |
| 2 | nine runners built; cellular-neighbourhood baseline and count sweep to add |
| 4, 6, 8 | new scripts |
| 9 | rewrite of `benchmark/aggregate.R` |
| glioma samples | prepare on the cluster (`datasets/xenium_glioma/prepare.R`), not yet run |

## Open questions for Anna and Mustafa
1. Do necrosis or other pathologist annotations exist for any of the four samples?
2. Should the cellular-neighbourhood baseline count as a method inside the consensus, or sit outside it as the reference?
3. How wide a niche-count sweep is worth the compute?
