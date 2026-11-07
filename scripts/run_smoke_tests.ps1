# Runs the remaining smoke tests ONE AT A TIME from a normal PowerShell window (outside Claude Code, which
# stops background jobs when memory is low). Logs go to outputs/smoke_logs/. Usage, from the repo root:
#   powershell -ExecutionPolicy Bypass -File scripts\run_smoke_tests.ps1 [stagate graphst bass cytocommunity graphsage]
param([string[]]$Methods = @("stagate", "graphst", "bass", "cytocommunity", "graphsage"))
$R = "C:\Program Files\R\R-4.6.1\bin\Rscript.exe"
New-Item -ItemType Directory -Force outputs\smoke_logs | Out-Null
foreach ($m in $Methods) {
    $log = "outputs\smoke_logs\$m.log"
    Write-Host "=== $m  ($(Get-Date -Format 'HH:mm:ss'))  log: $log"
    & $R "$m\run_$m.R" --config "config\${m}_xenium_mouse_brain.yaml" 2>&1 | Tee-Object -FilePath $log | Select-Object -Last 5
    Write-Host "=== $m exit code $LASTEXITCODE"
}
& envs\graphcompass\Scripts\python.exe scripts\check_outputs.py --all
