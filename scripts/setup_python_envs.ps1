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
uv pip install --python $nc -e vendor\nichecompass
uv pip install --python $nc "setuptools<81" pyyaml squidpy gdown igraph leidenalg   # igraph+leidenalg for scanpy Leiden
& $nc -W ignore -c "import nichecompass, torch, torch_sparse; print('nichecompass', nichecompass.__version__, 'torch', torch.__version__, 'cuda', torch.cuda.is_available())"

# ---- CellCharter (requires-python >=3.12; scvi-tools via the [transcriptomics] extra; torch CPU from PyPI)
uv venv envs\cellcharter --python 3.12
$cc = "envs\cellcharter\Scripts\python.exe"
uv pip install --python $cc -e "vendor\cellcharter[transcriptomics]" pyyaml
& $cc -W ignore -c "import cellcharter, scvi, torch; print('cellcharter', cellcharter.__version__, 'scvi', scvi.__version__, 'torch', torch.__version__)"

Write-Host "Done. For a CUDA build of NicheCompass replace the two torch/pyg lines with the CUDA index URLs from vendor/nichecompass/docs/installation.md"
