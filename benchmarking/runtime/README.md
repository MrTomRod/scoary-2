# Running Scoary and Scoary2 on the same data

- [Update (December 2026)](#update-december-2026): Scoary, Scoary2 as published and the current Scoary2
- [Original benchmark](#original-benchmark): Scoary and Scoary2 at the time of publication

# Update (December 2026)

Scoary2 became faster **after publication**, see
[Optimization strategies](Optimization%20strategies.md#part-2-changes-after-publication). These results are therefore not
part of the publication.

| Version                       | CPUs | Runtime  | Speedup vs Scoary |
|-------------------------------|------|----------|-------------------|
| Scoary 1.6.16                 | 1    | 1138 sec | 1x                |
| Scoary2 as published (0.0.16) | 1    | 26.8 sec | 42x               |
| Scoary2 as published (0.0.16) | 8    | 9.3 sec  | 122x              |
| Scoary2 now                   | 1    | 3.6 sec  | **315x**          |
| Scoary2 now                   | 8    | 6.1 sec  | 188x              |

- Same dataset and parameters as in the original benchmark.
- Runtime of the whole program, including startup. Median of 3 runs (Scoary: 1 run). Raw data:
  [runtime_2026.tsv](data/runtime_2026.tsv)
- 8 CPUs are slower than 1 CPU in the current version because the dataset is small: starting the processes takes longer
  than the calculation.
- All versions ran on the same computer (AMD Ryzen 7 7800X3D). Both versions of Scoary2 ran in the same Python 3.14
  environment, Scoary in its [container](https://hub.docker.com/r/biocontainers/scoary).
- "As published" is version 0.0.16 (commit 2c69322), the last version that uses the published algorithm.

To reproduce: `uv run python benchmark_runtime_2026.py`

# Original benchmark

Dataset: 100 randomly picked and binarized traits from the Scoary2 dataset.

**1) Run Scoary**

```bash
echo "s1 start: $(date +"%T")" >> runtime.txt

podman run --user 0:0 --rm -it -v ./:/data:Z biocontainers/scoary:v1.6.16-1-deb_cv1 \
scoary -t 100_traits.csv -g N0_count.csv -s 2 -o s1_out --permute 1000 --correction I -p 0.1

echo "s1 end: $(date +"%T")" >> runtime.txt
```

**2) Run Scoary2**

```bash
echo "s2 start: $(date +"%T")" >> runtime.txt

podman run --rm -v ./:/data:Z troder/scoary-2 \
scoary2 \
--genes N0_count.csv \
--gene-data-type 'gene-count:,' \
--traits 100_traits.csv \
--trait-data-type 'binary:,' \
--multiple_testing native:0.1 --n-permut 1000 \
--n-cpus 8 \
--random-state 42 \
--outdir s2_out \
--trait_wise_correction

echo "s2 end: $(date +"%T")" >> runtime.txt
```

## Results

```bash
$ cat runtime.txt
s2 start: 14:58:12
s2 end: 14:58:35
s1 start: 14:58:58
s1 end: 15:21:31
```

- Scoary2 took 23 seconds
- Scoary took 22 minutes and 33 seconds or 1353 seconds
- Scoary2 is 1353 / 23 = **59 times** faster than Scoary on this dataset
