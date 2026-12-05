param([switch]$AfterPilot, [switch]$Watch, [switch]$WatchStandby, [switch]$Observe, [switch]$QosAudit)

$ErrorActionPreference = 'Stop'
$python = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..\..\..\..\..\w10\.venv-admet\Scripts\python.exe')).Path
$producer = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'produce.py')).Path
if ($Watch -or $WatchStandby) {
    $python = (Resolve-Path -LiteralPath (Join-Path $env:USERPROFILE 'anaconda3\python.exe')).Path
    $producer = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'watch.py')).Path
}
if ($Observe) {
    $python = (Resolve-Path -LiteralPath (Join-Path $env:USERPROFILE 'anaconda3\python.exe')).Path
    $producer = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'observe.py')).Path
}
if ($QosAudit) {
    $python = (Resolve-Path -LiteralPath (Join-Path $env:USERPROFILE 'anaconda3\python.exe')).Path
    $producer = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'audit_qos.py')).Path
}
$commandLine = '"{0}" -B -u "{1}"' -f $python, $producer
if ($AfterPilot) { $commandLine += ' --after-pilot' }
if ($WatchStandby) { $commandLine += ' --standby' }
$startup = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ShowWindow=[uint16]0}
$options = @{CommandLine=$commandLine;CurrentDirectory=$PSScriptRoot;ProcessStartupInformation=$startup}
$created = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments $options
if ($created.ReturnValue -ne 0) { throw "Win32_Process.Create returned $($created.ReturnValue)" }
Write-Output $created.ProcessId
