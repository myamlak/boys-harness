# The Paper A table generators

The scripts that emit the manuscript's tables, moved here from the submission
archive so that a reader who has this deposit can regenerate them. Every number
in every generated table is read from a deposited CSV and formatted; none is
retyped.

## The deposit-runnable copy

`make_tables_paper_a.py` is `make_tables.py` with one change: the recovered-B2
record is read from the same sweep tree (`TREE`) instead of a manuscript-local
`sweeps/` copy. It regenerates nine tables byte-identically to the manuscript's
committed `tables/` files:

    set BOYS_SWEEP_TREE=<this-deposit>/amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification
    python make_tables_paper_a.py

The nine outputs are `band-level`, `band-ratios`, `gain`, `growth`,
`recovered-b2`, `per-order-A1-abs`, `per-order-A1-rel`, `per-order-A2-abs`,
`per-order-A2-rel`. Verified on 2026-11-30: all nine reproduce the manuscript's
files byte for byte (the header spelling `product-form worst` included).

## The other generators and their inputs

These are the manuscript's scripts, unchanged. Each reads from a
`sweeps/`-relative layout; the table gives the records in this deposit that
correspond. To regenerate a table, point the script at the corresponding
deposit directory (the scripts name their source files at the top).

| Script | Reads | Deposit path |
| --- | --- | --- |
| `make_endtoend.py` | `sweeps/amplification_form/results/{prediction,per_order}.csv` | `amplification-sweeps/amplification-form/results/` |
| `make_frontier.py` | `sweeps/amplification_form/results/{prediction,prediction_scan,per_order}.csv` | `amplification-sweeps/amplification-form/results/` |
| `make_heldout_score.py` | `sweeps/held-out/results/prediction_heldout.csv` and `sweeps/amplification_form/results/prediction.csv` | `amplification-sweeps/held-out/results/` and `amplification-sweeps/amplification-form/results/` |
| `make_prediction_record.py` | `sweeps/amplification_form/results/prediction_record.csv` | `amplification-sweeps/amplification-form/results/` |
| `make_seedfit_score.py` | `sweeps/seed-spliced/results/per_order.csv` | `amplification-sweeps/seed-spliced/results/` |
| `make_worked_example.py` | `sweeps/amplification_form/{data/reference.csv, results/cells.csv, results/prediction_record.csv}` | `amplification-sweeps/amplification-form/` |
| `make_result_summary.py` | `sweeps/product_amplification/results/band_summary.csv`, `sweeps/amplification_form/results/prediction.csv`, `sweeps/held-out/results/prediction_heldout.csv`, and `$PAPER_A_HARNESS/amplification-sweeps/certified-bound/results/certify.log` | `amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification/results/`, `amplification-sweeps/amplification-form/results/`, `amplification-sweeps/held-out/results/` |
| `make_tables.py` | the first sweep's `results/` and `data/documented.csv`; in the manuscript, a local `sweeps/` copy | `amplification-sweeps/product-amplification/first-sweep-9353/sweeps/product_amplification/` |

The table files themselves are not deposited here: the manuscript's `tables/`
directory is generated output, and the deposit regenerates it.
