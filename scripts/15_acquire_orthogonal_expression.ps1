param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP",
    [ValidateSet(
        "all",
        "ibdverse",
        "ibdverse_coloc",
        "ibdverse_annotation",
        "nasal_epithelial",
        "nasal_immune"
    )]
    [string[]]$Dataset = @("all")
)

$ErrorActionPreference = "Stop"
$expectedRoot = [System.IO.Path]::GetFullPath(
    "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"
)
$resolvedRoot = [System.IO.Path]::GetFullPath($ProjectRoot)
if ($resolvedRoot -ne $expectedRoot -or
    $resolvedRoot.StartsWith("D:\", [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Refusing to write outside the frozen F-drive project root"
}

$allRows = @(
    [pscustomobject]@{
        dataset = "ibdverse"
        url = "https://www.ebi.ac.uk/biostudies/files/S-BSST2944/DGE.zip"
        relpath = "data/orthogonal/ibdverse/S-BSST2944_DGE.zip"
        expected_bytes = 292385193
        source = "EBI BioStudies S-BSST2944"
    },
    [pscustomobject]@{
        dataset = "ibdverse_coloc"
        url = "https://www.ebi.ac.uk/biostudies/files/S-BSST2922/base_coloc.zip"
        relpath = "data/orthogonal/ibdverse/S-BSST2922_base_coloc.zip"
        expected_bytes = 83213416
        source = "EBI BioStudies S-BSST2922"
    },
    [pscustomobject]@{
        dataset = "ibdverse_annotation"
        url = "https://www.ebi.ac.uk/biostudies/files/S-BSST2922/IBDverse_multitissue_annotation.csv"
        relpath = "data/orthogonal/ibdverse/IBDverse_multitissue_annotation.csv"
        expected_bytes = 3967
        source = "EBI BioStudies S-BSST2922"
    },
    [pscustomobject]@{
        dataset = "nasal_epithelial"
        url = "https://bmblx.bmi.osumc.edu/downloadFiles/immune_epi/Inhouse_scRNA_EpitheliumCells.rds"
        relpath = "data/orthogonal/nasal_sc/Inhouse_scRNA_EpitheliumCells.rds"
        expected_bytes = 910434276
        source = "Liao et al. Immunity 2025 data portal"
    },
    [pscustomobject]@{
        dataset = "nasal_immune"
        url = "https://bmblx.bmi.osumc.edu/downloadFiles/immune_epi/Inhouse_scRNA_ImmuneCells.rds"
        relpath = "data/orthogonal/nasal_sc/Inhouse_scRNA_ImmuneCells.rds"
        expected_bytes = 1086916023
        source = "Liao et al. Immunity 2025 data portal"
    }
)

$selected = if ($Dataset -contains "all") {
    $allRows
} else {
    @($allRows | Where-Object { $_.dataset -in $Dataset })
}
if ($selected.Count -eq 0) {
    throw "No orthogonal-expression datasets selected"
}

$logDir = Join-Path $resolvedRoot "logs"
$checksumDir = Join-Path $resolvedRoot "checksums"
New-Item -ItemType Directory -Path $logDir -Force | Out-Null
New-Item -ItemType Directory -Path $checksumDir -Force | Out-Null
$stamp = Get-Date -Format "yyyyMMdd_HHmmss"
$logPath = Join-Path $logDir "15_acquire_orthogonal_expression_$stamp.log"
"timestamp_utc`tdataset`tevent`tdetail" |
    Set-Content -LiteralPath $logPath -Encoding UTF8

function Write-Audit {
    param([string]$DatasetId, [string]$Event, [string]$Detail)
    $timestamp = (Get-Date).ToUniversalTime().ToString("o")
    "$timestamp`t$DatasetId`t$Event`t$Detail" |
        Add-Content -LiteralPath $logPath -Encoding UTF8
}

$hashRows = [System.Collections.Generic.List[object]]::new()
foreach ($row in $selected) {
    $destination = [System.IO.Path]::GetFullPath(
        (Join-Path $resolvedRoot ($row.relpath -replace "/", "\"))
    )
    if (-not $destination.StartsWith(
        $resolvedRoot + "\",
        [System.StringComparison]::OrdinalIgnoreCase
    )) {
        throw "Refusing out-of-project destination: $destination"
    }
    New-Item -ItemType Directory -Path (Split-Path -Parent $destination) -Force |
        Out-Null

    $existingBytes = if (Test-Path -LiteralPath $destination) {
        (Get-Item -LiteralPath $destination).Length
    } else {
        0
    }
    if ($existingBytes -ne [long]$row.expected_bytes) {
        Write-Audit $row.dataset "DOWNLOAD_START" (
            "url=$($row.url); existing_bytes=$existingBytes; " +
            "expected_bytes=$($row.expected_bytes)"
        )
        & curl.exe --fail --location --retry 8 --retry-delay 5 `
            --continue-at - --output $destination $row.url
        if ($LASTEXITCODE -ne 0) {
            throw "curl failed for $($row.dataset) with exit code $LASTEXITCODE"
        }
    } else {
        Write-Audit $row.dataset "EXISTING_SIZE_OK" "bytes=$existingBytes"
    }

    $actualBytes = (Get-Item -LiteralPath $destination).Length
    if ($actualBytes -ne [long]$row.expected_bytes) {
        throw (
            "Byte-count mismatch for $($row.dataset): " +
            "$actualBytes != $($row.expected_bytes)"
        )
    }
    $sha256 = (Get-FileHash -LiteralPath $destination -Algorithm SHA256).Hash.
        ToLowerInvariant()
    Write-Audit $row.dataset "VERIFIED" (
        "bytes=$actualBytes; sha256=$sha256; source=$($row.source)"
    )
    $hashRows.Add([pscustomobject]@{
        dataset = $row.dataset
        source = $row.source
        url = $row.url
        local_relpath = $row.relpath
        bytes = $actualBytes
        sha256 = $sha256
        checked_utc = (Get-Date).ToUniversalTime().ToString("o")
    })
}

$hashPath = Join-Path $checksumDir "orthogonal_expression_sha256.tsv"
$existing = if (Test-Path -LiteralPath $hashPath) {
    @(Import-Csv -LiteralPath $hashPath -Delimiter "`t")
} else {
    @()
}
$merged = @($existing | Where-Object { $_.dataset -notin $selected.dataset }) +
    @($hashRows)
$merged | Sort-Object dataset |
    Export-Csv -LiteralPath $hashPath -Delimiter "`t" -NoTypeInformation `
        -Encoding UTF8
Write-Audit "ALL" "COMPLETE" "datasets=$($selected.Count); hashes=$hashPath"
Write-Output "ORTHOGONAL_ACQUISITION_COMPLETE datasets=$($selected.Count)"
Write-Output "LOG=$logPath"
