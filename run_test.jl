"""
Test run: find conjunctions day-by-day for a short range and generate combined
THEMIS + ELFIN overview plots.

Plots are saved under `plots/test_Jul2021/`.

Usage:
  julia --project run_test.jl
"""

include("find_conjunctions.jl")
include("overview_plot.jl")
include("elfin_plot.jl")
include("batch_plot.jl")

const TEST_START = DateTime(2021, 7, 7)
const TEST_END   = DateTime(2021, 7, 14)
const OUTDIR     = "plots/test_Jul2021"
const CSV_OUT    = "test_conjunctions.csv"

println("Test conjunction search + combined THEMIS+ELFIN plots")
@printf("Range : %s → %s\n", TEST_START, TEST_END)
@printf("Output: %s/\n\n", OUTDIR)

windows = find_conjunctions(
    t_start    = TEST_START,
    t_end      = TEST_END,
    chunk_days = 1,
    verbose    = true,
)

print_summary(windows; top=50)
write_csv(windows, CSV_OUT)

println("\nGenerating combined plots → $OUTDIR/ ...")
plot_all_candidates(CSV_OUT; outdir=OUTDIR, pad_minutes=30)
