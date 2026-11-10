#!/usr/bin/env bash
# Linux/macOS equivalent of setup_python_envs.ps1 (NOT tested here; the Windows script is the tested one).
set -euo pipefail
cd "$(dirname "$0")/.."
command -v uv >/dev/null || python3 -m pip install --user uv

uv venv envs/graphcompass --python 3.11
GC=envs/graphcompass/bin/python
uv pip install --python $GC -e vendor/graphcompass
uv pip install --python $GC "setuptools<81" pyyaml "pyarrow<19"
$GC -W ignore -c "import graphcompass, squidpy; print('graphcompass OK, squidpy', squidpy.__version__)"

uv venv envs/nichecompass --python 3.10
NC=envs/nichecompass/bin/python
# CPU build; for CUDA use e.g. --index-url https://download.pytorch.org/whl/cu124 and torch-2.6.0+cu124.html
uv pip install --python $NC "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $NC pyg_lib torch_scatter torch_sparse -f https://data.pyg.org/whl/torch-2.6.0+cpu.html
uv pip install --python $NC -e vendor/nichecompass scikit-misc
uv pip install --python $NC "setuptools<81" pyyaml squidpy gdown igraph leidenalg
$NC -W ignore -c "import nichecompass, torch, torch_sparse; print('nichecompass', nichecompass.__version__, 'torch', torch.__version__)"

uv venv envs/cellcharter --python 3.12
CC=envs/cellcharter/bin/python
uv pip install --python $CC -e "vendor/cellcharter[transcriptomics]" pyyaml
$CC -W ignore -c "import cellcharter, scvi, torch; print('cellcharter', cellcharter.__version__, 'scvi', scvi.__version__, 'torch', torch.__version__)"

uv venv envs/stagate --python 3.10
ST=envs/stagate/bin/python
uv pip install --python $ST "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $ST torch_geometric pyg_lib torch_scatter torch_sparse -f https://data.pyg.org/whl/torch-2.6.0+cpu.html
uv pip install --python $ST -e vendor/STAGATE_pyG pyyaml scanpy scikit-misc igraph leidenalg louvain "setuptools<81" "numpy<2" "scipy<1.15" "pynndescent<0.6"

uv venv envs/graphst --python 3.10
GS=envs/graphst/bin/python
uv pip install --python $GS "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $GS -e vendor/GraphST pyyaml scanpy scikit-misc igraph leidenalg louvain POT "numpy<2" "scipy<1.15" "pynndescent<0.6" tqdm scikit-learn

uv venv envs/cytocommunity --python 3.10
CY=envs/cytocommunity/bin/python
uv pip install --python $CY "torch==2.6.0" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $CY torch_geometric pyg_lib torch_scatter torch_sparse torch_cluster -f https://data.pyg.org/whl/torch-2.6.0+cpu.html
uv pip install --python $CY "numpy<2" pandas scikit-learn pyyaml anndata seaborn matplotlib

uv venv envs/scniche --python 3.10
SN=envs/scniche/bin/python
uv pip install --python $SN "torch==2.2.2" --index-url https://download.pytorch.org/whl/cpu
uv pip install --python $SN "dgl==2.1.0"   # PyPI wheel (Linux, torch 2.2); Windows has none, see scniche/README.md
uv pip install --python $SN "numpy<2" scanpy squidpy scikit-misc scikit-learn scikit-image igraph leidenalg pyyaml tqdm seaborn "scipy<1.15" "pynndescent<0.6"
uv pip install --python $SN -e vendor/scNiche --no-deps
$SN -W ignore -c "import scniche, dgl; print('scniche', scniche.__version__, 'dgl', dgl.__version__)"
