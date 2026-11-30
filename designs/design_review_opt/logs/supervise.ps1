$py="C:\Users\gblac\AppData\Local\Programs\Python\Python312\python.exe"
$env:PYTHONPATH="D:\rd-opt-runs"; $env:NUMBA_NUM_THREADS="1"; $env:OPENBLAS_NUM_THREADS="1"; $env:PYTHONUNBUFFERED="1"
Set-Location D:\rd-opt-runs
function Procs { Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -match "design_review_optimised" -and $_.Name -match "python" } }
function Log($m){ "$(Get-Date -Format 'HH:mm:ss') $m" | Add-Content D:\rd-opt-runs\supervise.log }
while ((Get-Date) -lt (Get-Date "22:30")) { Start-Sleep 30 }
Log "restart with 10 workers"
Procs | ForEach-Object { Stop-Process -Id $_.ProcessId -Force }
Start-Sleep 5
$n=0
while ($true) {
  if (-not (Procs)) {
    $done=(Get-ChildItem D:\rd-opt-runs\designs\design_review_opt\full_b3 -Filter *.json -ErrorAction SilentlyContinue).Count
    if ($done -ge 40 -and (Test-Path D:\rd-opt-runs\designs\design_review_opt\summary.json) -and (Get-Item D:\rd-opt-runs\designs\design_review_opt\figures\1_antenna_type.png).LastWriteTime -gt (Get-Date "22:30")) { Log "complete"; break }
    $n++; Log "starting (run $n, $done/40 done)"
    Start-Process $py -ArgumentList "-m","validation.design_review_optimised","10" -WorkingDirectory D:\rd-opt-runs -RedirectStandardOutput "D:\rd-opt-runs\jobC$n.log" -RedirectStandardError "D:\rd-opt-runs\jobC$n.err" -WindowStyle Hidden
  }
  Start-Sleep 300
}
