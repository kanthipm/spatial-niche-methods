# Creates the two isolated Python environments (GraphCompass: Python 3.11, NicheCompass: Python 3.10)
# with uv, exactly as used for the tested setup. Run from the repo root in PowerShell:
#   powershell -ExecutionPolicy Bypass -File scripts\setup_python_envs.ps1
# Requires: any Python 3 with pip (to bootstrap uv), internet access.
$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root

if (-not (Get-Command uv -ErrorAction SilentlyContinue)) {
  python -m pip install --user uv
  $env:PATH += ";" + (python -c "import sysconfig; print(sysconfig.get_path('scripts', 'nt_user'))")
}

# ---- GraphCompass (requires-python >=3.9,<3.12 and numpy<2 per its pyproject.toml)
uv venv envs\graphcompass --python 3.11
$gc = "envs\graphcompass\Scripts\python.exe"
uv pip install --python $gc -e vendor\graphcompass
uv pip install --python $gc "setuptools<81" pyyaml "pyarrow<19"   # pkg_resources for xarray_schema; pyarrow build for numpy 1.x
& $gc -W ignore -c "import graphcompass, squidpy; print('graphcompass OK, squidpy', squidpy.__version__)"

# ---- NicheCompass (docs: Python 3.10, torch + torch_scatter + torch_sparse; CPU wheels here)
uv venv envs\nichecompass --python 3.10
$nc = "envs\nichecompass\Scripts\python.exe"
uv pip install --python $nc "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $nc pyg_lib torch_scatter torch_sparse -f https://data.pyg.org/whl/torch-2.6.0+cpu.html
uv pip install --python $nc -e vendor\nichecompass scikit-misc
uv pip install --python $nc "setuptools<81" pyyaml squidpy gdown igraph leidenalg   # igraph+leidenalg for scanpy Leiden
& $nc -W ignore -c "import nichecompass, torch, torch_sparse; print('nichecompass', nichecompass.__version__, 'torch', torch.__version__, 'cuda', torch.cuda.is_available())"

# ---- CellCharter (requires-python >=3.12; scvi-tools via the [transcriptomics] extra; torch CPU from PyPI)
uv venv envs\cellcharter --python 3.12
$cc = "envs\cellcharter\Scripts\python.exe"
uv pip install --python $cc -e "vendor\cellcharter[transcriptomics]" pyyaml
& $cc -W ignore -c "import cellcharter, scvi, torch; print('cellcharter', cellcharter.__version__, 'scvi', scvi.__version__, 'torch', torch.__version__)"

# ---- STAGATE (pyG version): same torch/PyG CPU stack as NicheCompass
uv venv envs\stagate --python 3.10
$st = "envs\stagate\Scripts\python.exe"
uv pip install --python $st "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $st torch_geometric pyg_lib torch_scatter torch_sparse -f https://data.pyg.org/whl/torch-2.6.0+cpu.html
uv pip install --python $st -e vendor\STAGATE_pyG pyyaml scanpy scikit-misc igraph leidenalg louvain "setuptools<81" "numpy<2" "scipy<1.15" "pynndescent<0.6"
& $st -W ignore -c "import STAGATE_pyG, torch_geometric; print('STAGATE_pyG ok, pyg', torch_geometric.__version__)"

# ---- GraphST (authors pin py3.8/torch1.8; runs on this stack). POT is imported by GraphST.preprocess.
uv venv envs\graphst --python 3.10
$gs = "envs\graphst\Scripts\python.exe"
uv pip install --python $gs "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $gs -e vendor\GraphST pyyaml scanpy scikit-misc igraph leidenalg louvain POT "numpy<2" "scipy<1.15" "pynndescent<0.6" tqdm scikit-learn
& $gs -W ignore -c "from GraphST import GraphST; import ot; print('GraphST ok')"

# ---- CytoCommunity (torch + PyG; Step3 needs R package diceR, installed by setup_r.R)
uv venv envs\cytocommunity --python 3.10
$cy = "envs\cytocommunity\Scripts\python.exe"
uv pip install --python $cy "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $cy torch_geometric pyg_lib torch_scatter torch_sparse torch_cluster -f https://data.pyg.org/whl/torch-2.6.0+cpu.html
uv pip install --python $cy "numpy<2" pandas scikit-learn pyyaml anndata seaborn matplotlib
& $cy -W ignore -c "import torch_geometric; from torch_geometric.nn import GraphConv; print('cytocommunity env ok')"

# ---- scNiche (torch + DGL). DGL publishes Linux wheels on PyPI; Windows wheels only at data.dgl.ai
#      (unreachable from this machine on 2026-11-05, so scNiche is untested here; use the Linux cluster).
uv venv envs\scniche --python 3.10
$sn = "envs\scniche\Scripts\python.exe"
uv pip install --python $sn "torch==2.3.1" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $sn dgl -f https://data.dgl.ai/wheels/torch-2.3/repo.html
uv pip install --python $sn "numpy<2" scanpy squidpy scikit-misc scikit-learn scikit-image igraph leidenalg pyyaml tqdm seaborn "scipy<1.15" "pynndescent<0.6"
uv pip install --python $sn -e vendor\scNiche --no-deps
& $sn -W ignore -c "import scniche, dgl; print('scniche', scniche.__version__, 'dgl', dgl.__version__)"

Write-Host "Done. For a CUDA build of NicheCompass replace the two torch/pyg lines with the CUDA index URLs from vendor/nichecompass/docs/installation.md"
