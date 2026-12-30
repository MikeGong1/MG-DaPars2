# MG-DaPars2

Single-core comparison with DaPars2 835bc1f. All 270 rows matched on the public two-sample example.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| Public example | 517.27× | 97.7% lower |

**Why results can differ.** On 48 tracks, MG retained 71 of 74 events. Upstream required mean coverage >20 in more than 30% of samples. MG required ≥20 in at least 50%. Only 15, 19 and 19 samples passed for the three omitted events. All shared rows matched.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-DaPars2/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-DaPars2-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-DaPars2-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-DaPars2-v1.0.0-linux-x86_64/bin:$PATH"
dapars2 config.txt chromosomes.txt
```

Supply the multi-sample configuration and chromosome list. Choose a new output directory in the configuration. [Upstream documentation](https://github.com/3UTR/DaPars2).

## Citation and license

Cite [MikeGong1, MG-DaPars2 v1.0.0](https://github.com/MikeGong1/MG-DaPars2/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers the independent MG documentation and benchmark commentary. Program code remains under [GPL v2](LICENSE).
