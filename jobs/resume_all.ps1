# Starts every job described by jobs\*.job.json that is neither finished nor running.
# A job file has: name, done (a file whose existence means the job finished), match (a text found in the
# command line of the job's processes while it runs), cmd (a .cmd file, relative to the repository, that runs
# the job from wherever it stopped: every job must be resumable from its own records).
# Run at logon by a shortcut in the user's Startup folder, and by hand at any time; it never starts a job twice.
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$log = Join-Path $PSScriptRoot 'resume.log'
$procs = Get-CimInstance Win32_Process | Where-Object { $_.CommandLine }
foreach ($f in Get-ChildItem (Join-Path $PSScriptRoot '*.job.json')) {
    $j = Get-Content $f.FullName -Raw | ConvertFrom-Json
    if (Test-Path (Join-Path $root $j.done)) { continue }
    $running = $procs | Where-Object { $_.CommandLine -like ('*' + $j.match + '*') -and $_.Name -ne 'powershell.exe' }
    if ($running) { continue }
    $p = Start-Process -WindowStyle Hidden cmd.exe -ArgumentList '/c', (Join-Path $root $j.cmd) -PassThru
    ('{0}  started "{1}" (pid {2})' -f (Get-Date -Format 'yyyy-MM-dd HH:mm:ss'), $j.name, $p.Id) | Add-Content $log
}
