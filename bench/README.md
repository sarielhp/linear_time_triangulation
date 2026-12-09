# Reproduce Section 6 Benchmarks

Start in the repository root after running the setup in the [README](../README.md). To reproduce Table 6.2 in LaTeX immediately from the archived measurements in [data/](../data/):

```sh
export QUICKENV_DISABLE_AUTO=true JULIA_NUM_THREADS=1
julia --project=. bench/polygon_table.jl
```

## Rerun the timings

```sh
mkdir -p bench-output
julia --project=. bench/compare_linear.jl > bench-output/timings.csv
julia --project=. bench/work.jl > bench-output/work.csv
```

The first driver benchmarks all three linear-time implementations (`Centroid`, `DI`, and `Chazelle`) on both closed polygons and open chains across the three families (`comb`, `spiral`, `star`) at target sizes `256`, `1024`, and `2048`. The second collects untimed operation counters at target size `1024`. For a quick trial, pass a single target size such as `256` to `bench/compare_linear.jl`.

The library comparison additionally uses the public Julia and C++ versions of [Triage](https://github.com/sarielhp/triage). On Linux with a C++17 compiler and the Boost headers installed, run:

```sh
export TRIAGE_ROOT="$PWD/bench-output/triage"
export TRIAGE_TIMER="$PWD/bench-output/triage_timer.so"
git clone https://github.com/sarielhp/triage "$TRIAGE_ROOT"
git -C "$TRIAGE_ROOT" checkout --detach 5ede80aebceea0d37b1b32455754ac4d446bf375
g++ -O3 -DNDEBUG -std=c++17 -ffp-contract=off -shared -fPIC \
    -I"$TRIAGE_ROOT/include" bench/triage_timer.cpp -o "$TRIAGE_TIMER"
julia --project=. bench/compare_polygon_libraries.jl > bench-output/libraries.csv
```

## Reading the results

The published run used one AMD Ryzen 7 5700G thread, Julia 1.13.4, and GCC 16.2.0. We used one comb, double spiral, and star per target size (256, 1,024, and 2,048). All drivers use the same polygon generator and seed (`142 + n`). Removing vertices that would complete a collinear triple gives the actual vertex counts recorded in the CSV files. Open chains use the polygon order with the closing edge dropped.

Each table entry is the median of four calls following warm-up, rotating execution order across repetitions. Validation is outside the timer: polygon checks verify original vertex indices, triangle count, positive orientation, and directed edge incidences; open-chain checks verify exact agreement across all three linear-time implementations on every vertical hit, carrier, and complete cyclic directed face walk.

All three linear-time implementations use exact `Rational{BigInt}` coordinates:
- `Centroid` uses direct base limit `64`, leaf floor `48`, and sample threshold `max(fine, 2^floor(7j/8))`.
- `DI` uses its illustrative parameter `K=16` (also accepts `K=big(2)^258`).
- `Chazelle` uses `beta=1//5` and `base_size=8` (canonical granularity `gamma = 2^ceil(lambda/5)`).
