# CytoCommunity

| | |
|---|---|
| Paper | Hu, Y., Rong, J., Xu, Y. et al. *Unsupervised and supervised discovery of tissue cellular neighborhoods from cell phenotypes.* Nat Methods 21, 267–278 (2024). https://doi.org/10.1038/s41592-023-02124-2 |
| Official code | https://github.com/tanlabcode/CytoCommunity (docs https://cytocommunity.readthedocs.io) |
| Vendored copy | `vendor/CytoCommunity` (submodule, commit `13bd3e6`, 2026-01-31) |
| Language | Python (torch + torch_geometric) for Steps 1-2, R (`diceR`) for Step 3 |
| Workflow followed | `vendor/CytoCommunity/Tutorial/Unsupervised/Step1..Step3` |
| License | MIT (`vendor/CytoCommunity/LICENSE`) |

CytoCommunity learns **tissue cellular neighbourhoods (TCNs)** from cell-type labels and coordinates only:
KNN graph with one-hot cell-type node features -> GraphConv + MinCut pooling into `Num_TCN` communities, repeated
over `Num_Run` runs, then majority voting. No expression is used, so on your data its result depends entirely on
the RCTD `first_type` labels.

## How the runner reuses the authors' code

The authors distribute step *scripts* with hard-coded hyperparameters (`KNN_K`, `Num_TCN`, `Num_Run`, ...) and
file paths. `run_cytocommunity.py` runs the same code (Step1 graph construction, Step2 `Net`/`train` loop with the
authors' `sparse_mincut_pool.py` imported from the vendored tutorial folder, Step3 `diceR::majority_voting` in
`tcn_ensemble.R`) with those constants read from the YAML and the prepared sample folder as input. Two small
differences: the KNN adjacency is kept sparse when building the edge list (the authors densify it), and the
cell-type list is sorted (the authors use an unordered `set`) so node attributes are reproducible.

## Run

```powershell
& "C:\Program Files\R\R-4.6.1\bin\Rscript.exe" cytocommunity\run_cytocommunity.R --config config\cytocommunity_xenium_mouse_brain.yaml
```

Environment: Python 3.10, torch 2.6.0 CPU, torch_geometric + pyg_lib/torch_scatter/torch_sparse/torch_cluster CPU
wheels, scikit-learn, pandas; R package `diceR`.

## Inputs / outputs

`input.type: prepared` with a `cell_type` column in `cells.csv` (`input.cell_type_key`). Outputs
(`outputs/cytocommunity/<run_id>/`): `labels.csv` (TCN per cell), `coordinates.csv`, `run_metadata.json` (no
embedding), `native_results/{Run*/TCN_AssignMatrix1.csv, TCN_AdjMatrix1.csv, Epoch_UnsupervisedLoss.csv,
TCNLabel_MajorityVoting.csv, UniqueCellTypeList.txt, tcn_composition_counts.csv}`.

## Test status

See the README test report.
