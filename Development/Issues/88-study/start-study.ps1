# Starts the #88 study runner detached from any terminal or app session, at BelowNormal priority (inherited by its jobs).
# Exits if a runner of this mode is active (lock file results/<mode>/runner.pid, checked against the running processes).
# Finished jobs are skipped and flows resume from their checkpoints (run.R). Usage: start-study.ps1 [main|pilot] [workers]
# Without a mode (e.g. from a scheduled task at logon), the mode started last (results\active.txt) is resumed unless it has finished.
param([string]$Mode = "", [int]$Workers = 6)
$dir = $PSScriptRoot
$active = Join-Path $dir "results\active.txt"
if ($Mode -eq "") { if (-not (Test-Path $active)) { Write-Output "no run started yet"; exit 0 }; $Mode = (Get-Content $active -TotalCount 1).Trim() }
if (Test-Path (Join-Path $dir "results\$Mode\finished.txt")) { Write-Output "$Mode run finished, nothing started"; exit 0 }
$lock = Join-Path $dir "results\$Mode\runner.pid"
if (Test-Path $lock) {
  $old = [int]((Get-Content $lock -TotalCount 1) -split ' ')[0]  # run.R checks PID and start time again
  $p = Get-Process -Id $old -ErrorAction SilentlyContinue
  if ($p -and $p.ProcessName -match '^R(term|script)?$') { Write-Output "runner $old active, nothing started"; exit 0 }
}
New-Item -ItemType Directory -Force (Join-Path $dir "results\$Mode") | Out-Null
Set-Content -Path $active -Value $Mode -Encoding ascii
$rscript = (Get-Command Rscript.exe -ErrorAction SilentlyContinue).Source
if (-not $rscript) { $rscript = "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" } # R used for the pilot
$modeArg = if ($Mode -eq "pilot") { " pilot" } else { "" }
$cmd = "cmd.exe /c `"`"$rscript`" run.R $Workers$modeArg >> results\$Mode\runner-console.log 2>&1`""
# Win32_Process.Create starts the process outside the caller's process tree, so it survives the end of the session
$startup = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ ShowWindow = [uint16]0; PriorityClass = [uint32]16384 }
$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{ CommandLine = $cmd; CurrentDirectory = $dir; ProcessStartupInformation = $startup }
Write-Output "started (cmd PID $($r.ProcessId), return value $($r.ReturnValue))"
