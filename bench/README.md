# Reproduce Section 8

Start in the repository root after running the setup in the [README](../README.md). To reproduce the published polygon table immediately, generate it from the measurements in [data/](../data/).

```sh
export QUICKENV_DISABLE_AUTO=true JULIA_NUM_THREADS=1
julia --project=. bench/polygon_table.jl
```

## Rerun the timings

```sh
mkdir -p bench-output
julia --project=. bench/compare_centroid_di.jl > bench-output/timings.csv
julia --project=. bench/work.jl > bench-output/work.csv
```

The first driver benchmarks the centroid and DI implementations on both closed polygons and open chains. The second collects algorithm counters separately. For a shorter trial, pass a single target size such as `256` to the first driver. It still tests all three families.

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

The published run used one AMD Ryzen 7 5700G thread, Julia 1.13.4, and GCC 16.2.0. We used one comb, double spiral, and star per target size (256, 1,024, and 2,048). Both drivers use the same polygon generator and seed. Removing vertices that would complete a collinear triple gives the actual counts recorded in the CSV files. Open chains use the polygon order with the closing edge dropped.

Each table entry is the median of four calls following warm-up. The timer includes constructing the triangulation or returning the open-chain contacts and face walks. Validation is outside the timer. Polygon checks use the original integer coordinates. For each open chain we compare contacts and their carriers, and complete cyclic directed face walks. The C++ timer encloses the native call and excludes copies across the Julia boundary. The exact-rational sweep includes conversion to rational coordinates.

The centroid and DI timings use exact rational coordinates. DI uses its practical parameter `K=16`. The library benchmark includes BasicCompGeometry's five general-polygon modes, its exact-kernel sweep, and Triage's default and bounded strategies in both languages. See the timing drivers for the API calls and the archived CSV files for seconds per repetition and, where collected, allocated bytes. The polygon-only counters in `work.csv` count different operations for each method.
