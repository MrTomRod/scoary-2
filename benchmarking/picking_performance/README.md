# Benchmark of pair picking

Goal: compare the performance of Scoary vs Scoary2 pair picking algorithms.

- [Update (December 2026)](#update-december-2026): Scoary, Scoary2 as published and the current Scoary2
- [Original benchmark](#original-benchmark): Scoary and Scoary2 at the time of publication

# Update (December 2026)

Scoary2 got a new pair picking algorithm **after publication**, see
[Optimization strategies](../runtime/Optimization%20strategies.md#part-2-changes-after-publication). These results are
therefore not part of the publication.

![benchmark_2026.png](data/benchmark_2026.png)

Runtime for 1000 genes (median of 3 runs, random trees and genes, 1 CPU):

| Genomes | Scoary   | Scoary2 as published | Scoary2 now | Speedup vs Scoary | Speedup vs published |
|---------|----------|----------------------|-------------|-------------------|----------------------|
| 10      | 80.7 ms  | 1.83 ms              | 0.22 ms     |              368x |                   8x |
| 20      | 159.7 ms | 3.85 ms              | 0.24 ms     |              668x |                  16x |
| 50      | 406.2 ms | 9.84 ms              | 0.40 ms     |             1008x |                  24x |
| 100     | 820.2 ms | 19.2 ms              | 0.45 ms     |             1823x |                  43x |
| 200     | 1.65 sec | 38.5 ms              | 0.73 ms     |             2254x |                  53x |
| 500     | 4.59 sec | 96.4 ms              | 1.54 ms     |             2968x |                  62x |
| 1000    | 9.09 sec | 191.9 ms             | 2.88 ms     |             3155x |                  67x |

Raw data: [benchmark_2026.tsv](data/benchmark_2026.tsv)

The current version fixes a bug: Scoary and Scoary2 as published sometimes overestimate the number of supporting and
opposing pairs. The number of contrasting pairs is the same in all versions.

To reproduce: `uv run python benchmark_picking_2026.py && uv run python plot_2026.py`

# Original benchmark

## Output

Raw data: [benchmark.tsv](data%2Fbenchmark.tsv)

![benchmark.png](data%2Fbenchmark.png)

**GLM:** ` time ~ n_isolates + n_genes + n_isolates * n_genes`

- `scoary = 0.0006532479935340877 + -8.266041425328844e-07 * n_isolates + -0.00010316416563699979 * n_genes + 2.8076161350353536e-05 * n_isolates * n_genes`
- `scoary2 = 4.729632447019741e-05 + 1.387879503778183e-05 * n_isolates + -2.187177527361452e-06 * n_genes + 6.866970437111624e-07 * n_isolates * n_genes`

Full output: see [benchmark_picking.py](benchmark_picking.py#L308-L352)

![benchmark_with_GLM.png](data%2Fbenchmark_with_GLM.png)

**PySR:** symbolic regression

Operators: `["+", "*", "exp", inv(x)"]`

"Best" scoring models are `constant * n_genes * n_isolates` for Scoary and Scoary2 with the following coefficients:

- Scoary: `2.6693995e-5`
- Scoary2: `8.678912e-7`

Full output: see [benchmark_picking.py](benchmark_picking.py#L396-L426)

![benchmark_with_PySR.png](data%2Fbenchmark_with_PySR.png)

