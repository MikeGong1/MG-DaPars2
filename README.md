# MGDaPars2

C++17 implementation of multi-sample DaPars2 with bounded coverage storage. Uses a distinct coverage eligibility rule.

**Eligibility differs from upstream.** The public example matched. In a separate regional test, the higher minimum sample fraction retained 71 events instead of 74.

This repository builds on [3UTR/DaPars2](https://github.com/3UTR/DaPars2). See the [baseline documentation](https://github.com/MikeGong1/MGDaPars2/blob/835bc1fac940468bb0278ec1b0824eb6146ddf61/README.md) and the [MG source revision](https://github.com/MikeGong1/MGDaPars2/tree/897a1a9d1d913804525d88bffb56a99cd21826ce) for the two code snapshots.

## What changed

- [mg/wig.hpp](mg/wig.hpp) — Parses consecutive WIG positions together and avoids redundant coordinate processing.
- [mg/scratch.hpp](mg/scratch.hpp) — Stages coverage blocks in scratch storage. Choose a local scratch directory and adjust --batch-cells to control batch size.
- [mg/fit.hpp](mg/fit.hpp) — Uses double precision, specializes constant coverage and short intervals and keeps the first minimum in breakpoint searches.

## Performance and memory

C++17 build versus Python on one Xeon Gold 6330 logical CPU. Two runs in opposite order for each workload. The public chromosome 3 example has two samples and uses threshold 10. The regional test has 48 WIG tracks and 266 annotations. The timed build used --batch-cells all. For the regional comparison, the matched Python reference requires a mean of at least 20 over the first 99 positions in at least half the samples. Use a separate output directory in the configuration.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Upstream, public example | 25.127811 | 0.048578 | 517.27× | 173.12 | 4.01 | -97.7% |
| Matched Python rules | 200.0073 | 0.248301 | 805.50× | 228.46 | 6.30 | -97.2% |

## Result agreement and limits

The public example matched all 270 rows and the header byte for byte. On the regional test, upstream 835bc1f requires a mean strictly above 20 in more than 30% of samples. It emitted 74 rows in 201.461538 s at 228.46 MiB. The optimized implementation emitted 71. All 71 shared rows matched in order and content. The other three events had 15, 19 and 19 qualifying samples, below the required 24. Both optimized runs matched the rule-matched Python reference exactly. The second speed ratio uses this matched reference.

For the larger scratch-storage comparison, loading all cells took 52.18 s at 1,070.43 MiB. A 16,777,216-cell batch with disk scratch took 53.54 s at 27.46 MiB and used about 1.04 GiB of temporary storage. All 1,313,956 PDUI entries matched, including missing values. This was a separate within-implementation experiment.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGDaPars2/blob/835bc1fac940468bb0278ec1b0824eb6146ddf61/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGDaPars2.git
cd MGDaPars2
make -C mg
mg/build/dapars2 config.txt chromosomes.txt --scratch-dir scratch
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGDaPars2/compare/835bc1fac940468bb0278ec1b0824eb6146ddf61...897a1a9d1d913804525d88bffb56a99cd21826ce)

## License

The program and its derivative code remain under the [GNU GPL v2](LICENSE). The separate MITNC terms cover only the independently written MG documentation and benchmark commentary. They impose no additional condition on the GPL program. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGDaPars2 (2026), 897a1a9d1d91](https://github.com/MikeGong1/MGDaPars2/tree/897a1a9d1d913804525d88bffb56a99cd21826ce). [CITATION.cff](CITATION.cff) contains the software citation.

- [Feng et al. TC3A, The Cancer 3′ UTR Atlas. Nucleic Acids Research, 2018](https://doi.org/10.1093/nar/gkx892)
- [Li et al. An atlas of alternative polyadenylation quantitative trait loci contributing to complex trait and disease heritability. Nature Genetics, 2021](https://doi.org/10.1038/s41588-021-00864-5)
