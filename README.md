# MGDaPars2

Single-core comparison with DaPars2 835bc1f. All 270 rows matched on the public two-sample example.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| Public example | 517.27× | 97.7% lower |

**Why results can differ.** On 48 tracks, MG retained 71 of 74 events. Upstream required mean coverage >20 in more than 30% of samples. MG required ≥20 in at least 50%. Only 15, 19 and 19 samples passed for the three omitted events. All shared rows matched.
