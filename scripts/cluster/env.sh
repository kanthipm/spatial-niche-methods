# Cluster settings, sourced by the other scripts in this folder. Edit SIF to the Apptainer image path.
export SIF="${SIF:-/opt/apps/containers/ondemand_bioconductor-4.4.2.sif}"   # R 4.4.2 image (see OnDemand Apptainer form)
export R_LIBS_USER="${R_LIBS_USER:-$HOME/R/bioc-4.4.2}"                     # user library; the image itself is read-only
export APPTAINER_BINDPATH="${APPTAINER_BINDPATH:-/data,/work,/hpc}"           # make the lab storage visible in the container
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export RSCRIPT="$REPO/scripts/cluster/Rscript"                              # wrapper: Rscript inside the container
export PATH="$HOME/.local/bin:$PATH"                                        # uv
mkdir -p "$R_LIBS_USER"
