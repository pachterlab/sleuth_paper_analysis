# Corrections to the supplementary methods

Pimentel, Bray, Puente, Melsted and Pachter, [*Nature Methods* **14**, 687–690 (2017)](https://doi.org/10.1038/nmeth.4324).

The supplementary notes incorrectly describe three choices in the released code. All three choices are reasonable for these benchmarks.

**Supplementary Note 1, §§3.2–3.3.** The number 1.5 is the minimum fold change in either direction. The note incorrectly gives it as the mean of the normal distribution. The [independent simulation](../simulation_core/R/simulate_de.R#L138-L177) draws log fold changes from a standard normal distribution and [rejects draws](../simulation_core/R/simulate_de.R#L479-L491) with absolute value below $\log(1.5)$. This makes increases and decreases equally likely and excludes small effects. The [correlated simulation](../simulation_core/R/simulate_de.R#L448-L458) draws magnitudes the same way and assigns one direction to all affected isoforms of a gene. Figure 2 uses the separate simulation in §3.4.

**Supplementary Note 1, §1.4.** The [edgeR filter](../geuvadis/R/benchmark_methods.R#L70-L72) requires more than one count per million in at least **three** samples. The example in the note says two. Three is the number of replicates per condition in the six-sample benchmark. This filter also applies to other methods in Supplementary Table 1.

**Supplementary Note 2, §3.** The printed inequality counts samples on the wrong side of the cutoff. [sleuth retains](https://github.com/pachterlab/sleuth/blob/v0.28.1/R/sleuth.R#L28-L30) a transcript when at least 47% of samples have five or more estimated counts. In the six-sample benchmark, this allows a transcript expressed in just one condition to pass if it reaches five counts in all three replicates. The printed rule would require four samples and would exclude such a transcript.

The analysis code is unchanged. We checked the simulation and filter rules without rerunning the full benchmarks. To reproduce the [filter checks](filters.csv), run `Rscript --vanilla check.R /path/to/sleuth_paper_software` from this directory with edgeR installed and the [Supplementary Software](https://authors.library.caltech.edu/records/kmsft-gtd43) extracted.
