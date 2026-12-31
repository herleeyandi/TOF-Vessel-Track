param(
    [string]$Python = 'C:\ProgramData\anaconda3\envs\newpc\python.exe',
    [int]$Port = 5173,
    [int]$BackendPort = 8765,
    [switch]$Stop
)
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$runtimeDir = Join-Path $PSScriptRoot '.viewer'
$pidPath = Join-Path $runtimeDir 'backend.pid'
$envPath = Join-Path $PSScriptRoot '.env'
if ($Stop -and -not $PSBoundParameters.ContainsKey('BackendPort') -and (Test-Path -LiteralPath $envPath)) {
    foreach ($line in Get-Content -LiteralPath $envPath) {
        if ($line -match '^BACKEND_PORT=(\d+)$') { $BackendPort = [int]$Matches[1] }
    }
}
$healthUrl = "http://127.0.0.1:$BackendPort/api/health"

function Read-Health {
    try { Invoke-RestMethod -Uri $healthUrl -TimeoutSec 2 } catch { $null }
}

if ($Stop) {
    if (Test-Path -LiteralPath $envPath) {
        & docker compose --env-file $envPath down
        if ($LASTEXITCODE -ne 0) { throw 'Docker Compose shutdown failed.' }
    }
    if (Test-Path -LiteralPath $pidPath) {
        $health = Read-Health
        $backendProcessId = [int](Get-Content -LiteralPath $pidPath)
        $processInfo = Get-CimInstance Win32_Process -Filter "ProcessId = $backendProcessId" -ErrorAction SilentlyContinue
        if ($processInfo -and $processInfo.CommandLine -match 'uvicorn\s+backend\.app:app' -and $health.workspace -eq $PSScriptRoot) {
            Stop-Process -Id $backendProcessId
            Remove-Item -LiteralPath $pidPath
        }
    }
    Write-Host 'Vessel Studio stopped.'
    exit
}
if (-not (Test-Path -LiteralPath $Python)) { throw "newpc Python not found: $Python. Supply -Python with its full path." }
& docker info --format '{{.ServerVersion}}' | Out-Null
if ($LASTEXITCODE -ne 0) { throw 'Start Docker Desktop, then run this script again.' }
New-Item -ItemType Directory -Path $runtimeDir -Force | Out-Null

# Reuse the token across starts; do not expose it in browser JavaScript or console output.
$apiToken = $null
if (Test-Path -LiteralPath $envPath) {
    foreach ($line in Get-Content -LiteralPath $envPath) {
        if ($line -match '^VIEWER_API_TOKEN=(.+)$') { $apiToken = $Matches[1] }
    }
}
if (-not $apiToken) {
    $tokenBytes = New-Object byte[] 32
    $rng = [System.Security.Cryptography.RandomNumberGenerator]::Create()
    $rng.GetBytes($tokenBytes)
    $rng.Dispose()
    $apiToken = [Convert]::ToBase64String($tokenBytes)
}
@("VIEWER_PORT=$Port", "BACKEND_PORT=$BackendPort", "VIEWER_API_TOKEN=$apiToken") | Set-Content -LiteralPath $envPath -Encoding ASCII
$env:VIEWER_API_TOKEN = $apiToken
$env:PYTHONUNBUFFERED = '1'

& $Python -c 'import numpy, scipy, nibabel, pydicom, PIL, SimpleITK, fastapi, uvicorn, multipart'
if ($LASTEXITCODE -ne 0) {
    & $Python -m pip install -r requirements.txt -r backend/requirements.txt
    if ($LASTEXITCODE -ne 0) { throw 'Dependency installation failed in the selected Python environment.' }
}
$health = Read-Health
if ($health -and ($health.service -ne 'tof-vessel-studio' -or $health.workspace -ne $PSScriptRoot)) {
    throw "Port $BackendPort belongs to another service. Choose a different -BackendPort."
}
if (-not $health) {
    $started = Start-Process -FilePath $Python -ArgumentList @('-u', '-m', 'uvicorn', 'backend.app:app', '--host', '0.0.0.0', '--port', "$BackendPort") -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -RedirectStandardOutput (Join-Path $runtimeDir 'backend.out.log') -RedirectStandardError (Join-Path $runtimeDir 'backend.err.log') -PassThru
    $started.Id | Set-Content -LiteralPath $pidPath
    for ($attempt = 0; $attempt -lt 30; $attempt++) {
        Start-Sleep -Milliseconds 500
        $health = Read-Health
        if ($health) { break }
        if ($started.HasExited) { break }
    }
    if (-not $health) { throw 'Python API did not start. See .viewer/backend.err.log.' }
}
Invoke-RestMethod -Uri "http://127.0.0.1:$BackendPort/api/experiments" -Headers @{ 'X-Viewer-Token' = $apiToken } -TimeoutSec 10 | Out-Null
& docker compose --env-file $envPath up --build -d
if ($LASTEXITCODE -ne 0) { throw 'Frontend build/start failed. The Python API remains running; see Docker output.' }
Write-Host "Vessel Studio: http://localhost:$Port"
Write-Host 'Frontend: Docker. Backend: newpc Python. Stop with .\start.ps1 -Stop'
