param(
    [string]$PythonExe = "C:\Users\e\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe",
    [string]$RRoot = "C:\Program Files\R\R-4.4.2",
    [string]$PrivateRLibrary = "C:\r_lib_biomodstudio",
    [string]$OutputRoot = ""
)

$ErrorActionPreference = "Stop"
$ProjectRoot = Split-Path -Parent $PSScriptRoot
$BuildTools = Join-Path $ProjectRoot ".build-tools"
$DistRoot = if ([string]::IsNullOrWhiteSpace($OutputRoot)) {
    Join-Path $ProjectRoot "dist"
} else {
    [System.IO.Path]::GetFullPath($OutputRoot)
}
$AppDist = Join-Path $DistRoot "BiomodStudio"

if (-not (Test-Path -LiteralPath $PythonExe)) { throw "Python not found: $PythonExe" }
if (-not (Test-Path -LiteralPath $RRoot)) { throw "R runtime not found: $RRoot" }
if (-not (Test-Path -LiteralPath $PrivateRLibrary)) { throw "Private R library not found: $PrivateRLibrary" }

New-Item -ItemType Directory -Path $BuildTools -Force | Out-Null
& $PythonExe -m pip install --upgrade --target $BuildTools pyinstaller
$env:PYTHONPATH = $BuildTools

& $PythonExe -m PyInstaller `
    --noconfirm `
    --clean `
    --windowed `
    --onedir `
    --name BiomodStudio `
    --distpath $DistRoot `
    --workpath (Join-Path $ProjectRoot "build-work") `
    --specpath (Join-Path $ProjectRoot "build-work") `
    --add-data "${ProjectRoot}\backend;backend" `
    (Join-Path $ProjectRoot "app\main.py")

$RuntimeRoot = Join-Path $AppDist "runtime"
$PortableR = Join-Path $RuntimeRoot "R"
$PortableLibrary = Join-Path $RuntimeRoot "R-library"
New-Item -ItemType Directory -Path $RuntimeRoot -Force | Out-Null

robocopy $RRoot $PortableR /E /NFL /NDL /NJH /NJS /NP
if ($LASTEXITCODE -ge 8) { throw "Copying R runtime failed with code $LASTEXITCODE" }

New-Item -ItemType Directory -Path $PortableLibrary -Force | Out-Null
robocopy $PrivateRLibrary $PortableLibrary /E /NFL /NDL /NJH /NJS /NP
if ($LASTEXITCODE -ge 8) { throw "Copying private R library failed with code $LASTEXITCODE" }

# Current biomod2 dependencies that are already installed in the user library
# are collected by the R helper. Base/recommended packages remain in runtime/R/library.
$DependencyScript = Join-Path $ProjectRoot "build\collect_r_dependencies.R"
$FileSystem = New-Object -ComObject Scripting.FileSystemObject
$DependencyScriptForR = $FileSystem.GetFile($DependencyScript).ShortPath
$PortableLibraryForR = $FileSystem.GetFolder($PortableLibrary).ShortPath
& (Join-Path $RRoot "bin\Rscript.exe") --vanilla $DependencyScriptForR $PortableLibraryForR $PrivateRLibrary
if ($LASTEXITCODE -ne 0) { throw "Collecting R dependencies failed" }

Copy-Item -LiteralPath (Join-Path $ProjectRoot "README.md") -Destination $AppDist -Force
Write-Host "Portable application created at: $AppDist"
