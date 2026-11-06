# Runs the three tested example configs in sequence. Run from the repo root:
#   powershell -ExecutionPolicy Bypass -File scripts\run_all_examples.ps1
$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$R = Get-Command Rscript -ErrorAction SilentlyContinue
if ($R) { $R = $R.Source } else { $R = (Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe" | Sort-Object FullName -Descending | Select-Object -First 1).FullName }
Write-Host "Using $R"
New-Item -ItemType Directory -Force logs | Out-Null

& $R banksy\run_banksy.R --config config\banksy_example.yaml 2>&1 | Tee-Object logs\banksy_example_run.log
if (-not (Test-Path data\example_csv\counts.csv)) { & $R scripts\make_example_csv.R }
& $R banksy\run_banksy.R --config config\banksy_example_csv.yaml 2>&1 | Tee-Object logs\banksy_example_csv_run.log
& $R graphcompass\run_graphcompass.R --config config\graphcompass_example.yaml 2>&1 | Tee-Object logs\graphcompass_example_run.log
& $R nichecompass\run_nichecompass.R --config config\nichecompass_example.yaml 2>&1 | Tee-Object logs\nichecompass_example_run.log
Write-Host "All examples finished. See outputs/<method>/<run_id>/run_metadata.json"
