param(
    [Parameter(Mandatory = $true)]
    [string]$InputDocx,

    [Parameter(Mandatory = $true)]
    [string]$OutputDirectory,

    [int]$Dpi = 150,

    [switch]$SkipFieldUpdate,

    [string]$PrinterName
)

$ErrorActionPreference = 'Stop'
$projectRoot = [System.IO.Path]::GetFullPath('F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP')
$inputPath = [System.IO.Path]::GetFullPath((Join-Path $projectRoot $InputDocx))
$outputPath = [System.IO.Path]::GetFullPath((Join-Path $projectRoot $OutputDirectory))

if (-not $inputPath.StartsWith($projectRoot, [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Input is outside the project root: $inputPath"
}
if (-not $outputPath.StartsWith($projectRoot, [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Output is outside the project root: $outputPath"
}
if (-not (Test-Path -LiteralPath $inputPath -PathType Leaf)) {
    throw "Input DOCX does not exist: $inputPath"
}

New-Item -ItemType Directory -Path $outputPath -Force | Out-Null
# Remove only stale page renders inside the already validated output folder.
# Otherwise a shorter rebuilt document can leave obsolete trailing PNG pages.
Get-ChildItem -LiteralPath $outputPath -Filter 'page-*.png' -File |
    Remove-Item -Force
$pdfPath = Join-Path $outputPath (([System.IO.Path]::GetFileNameWithoutExtension($inputPath)) + '.pdf')
$poppler = $env:POPPLER_BIN
if ([string]::IsNullOrWhiteSpace($poppler)) {
    $poppler = (Get-Command 'pdftoppm.exe' -ErrorAction SilentlyContinue).Source
}
if ([string]::IsNullOrWhiteSpace($poppler) -or
    -not (Test-Path -LiteralPath $poppler -PathType Leaf)) {
    throw 'Poppler executable not found. Add pdftoppm.exe to PATH or set POPPLER_BIN.'
}

$word = $null
$document = $null
try {
    $word = New-Object -ComObject Word.Application
    $word.Visible = $false
    $word.DisplayAlerts = 0
    if ($PrinterName) {
        $word.ActivePrinter = $PrinterName
        Write-Output "ACTIVE_PRINTER=$($word.ActivePrinter)"
    }
    Write-Output "OPENING=$inputPath"
    $document = $word.Documents.Open($inputPath, $false, $true)
    Write-Output "OPENED=$inputPath"
    if (-not $SkipFieldUpdate) {
        $document.Fields.Update() | Out-Null
        foreach ($story in $document.StoryRanges) {
            try {
                $story.Fields.Update() | Out-Null
            }
            catch {
                # Some story ranges contain no updateable fields.
            }
        }
    }
    Write-Output "EXPORTING=$pdfPath"
    # Use the stable two-argument Word COM call. Passing the full optional
    # parameter list can deadlock ExportAsFixedFormat on some Office builds.
    $document.ExportAsFixedFormat($pdfPath, 17)
    Write-Output "EXPORTED=$pdfPath"
}
finally {
    if ($null -ne $document) {
        $document.Close($false)
        [System.Runtime.InteropServices.Marshal]::FinalReleaseComObject($document) | Out-Null
    }
    if ($null -ne $word) {
        $word.Quit()
        [System.Runtime.InteropServices.Marshal]::FinalReleaseComObject($word) | Out-Null
    }
    [GC]::Collect()
    [GC]::WaitForPendingFinalizers()
}

& $poppler -png -r $Dpi $pdfPath (Join-Path $outputPath 'page')
if ($LASTEXITCODE -ne 0) {
    throw "pdftoppm failed with exit code $LASTEXITCODE"
}

$pageCount = (Get-ChildItem -LiteralPath $outputPath -Filter 'page-*.png' -File).Count
Write-Output "PDF=$pdfPath"
Write-Output "PAGES=$pageCount"
