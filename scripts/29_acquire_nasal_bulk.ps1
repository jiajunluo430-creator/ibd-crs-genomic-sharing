param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP",
    [switch]$Force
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

$resources = @(
    [pscustomobject]@{
        dataset = "GSE36830"
        role = "primary_same_site_subtype_bulk"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36830/matrix/GSE36830_series_matrix.txt.gz"
        relpath = "data/orthogonal/nasal_bulk/GSE36830_series_matrix.txt.gz"
        minimum_bytes = 100000
    },
    [pscustomobject]@{
        dataset = "GPL570"
        role = "GSE36830_probe_annotation"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
        relpath = "data/orthogonal/nasal_bulk/GPL570.annot.gz"
        minimum_bytes = 100000
    },
    [pscustomobject]@{
        dataset = "GSE179265"
        role = "secondary_polyp_bulk_counts"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179265/suppl/GSE179265_readcount_genename.txt.gz"
        relpath = "data/orthogonal/nasal_bulk/GSE179265_readcount_genename.txt.gz"
        minimum_bytes = 100000
    },
    [pscustomobject]@{
        dataset = "GSE179265"
        role = "secondary_polyp_bulk_metadata"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179265/matrix/GSE179265_series_matrix.txt.gz"
        relpath = "data/orthogonal/nasal_bulk/GSE179265_series_matrix.txt.gz"
        minimum_bytes = 1000
    },
    [pscustomobject]@{
        dataset = "GSE136825"
        role = "secondary_large_polyp_bulk_counts"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136825/suppl/GSE136825_genecounts_20190903.txt.gz"
        relpath = "data/orthogonal/nasal_bulk/GSE136825_genecounts_20190903.txt.gz"
        minimum_bytes = 100000
    },
    [pscustomobject]@{
        dataset = "GSE136825"
        role = "secondary_large_polyp_bulk_metadata"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136825/matrix/GSE136825_series_matrix.txt.gz"
        relpath = "data/orthogonal/nasal_bulk/GSE136825_series_matrix.txt.gz"
        minimum_bytes = 1000
    }
)

$logDir = Join-Path $resolvedRoot "logs"
$checksumDir = Join-Path $resolvedRoot "checksums"
New-Item -ItemType Directory -Path $logDir -Force | Out-Null
New-Item -ItemType Directory -Path $checksumDir -Force | Out-Null
$stamp = Get-Date -Format "yyyyMMdd_HHmmss"
$logPath = Join-Path $logDir "29_acquire_nasal_bulk_$stamp.log"
"timestamp_utc`tdataset`trole`tevent`tdetail" |
    Set-Content -LiteralPath $logPath -Encoding UTF8

$hashRows = [System.Collections.Generic.List[object]]::new()
foreach ($row in $resources) {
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

    $existingOk = (
        (Test-Path -LiteralPath $destination) -and
        ((Get-Item -LiteralPath $destination).Length -ge $row.minimum_bytes)
    )
    if ($existingOk -and -not $Force) {
        $event = "EXISTING_OK"
    } else {
        $partial = $destination + ".part"
        if (Test-Path -LiteralPath $partial) {
            Remove-Item -LiteralPath $partial -Force
        }
        Invoke-WebRequest -Uri $row.url -OutFile $partial
        if ((Get-Item -LiteralPath $partial).Length -lt $row.minimum_bytes) {
            throw "Downloaded file is unexpectedly small: $partial"
        }
        Move-Item -LiteralPath $partial -Destination $destination -Force
        $event = "DOWNLOADED"
    }

    $item = Get-Item -LiteralPath $destination
    $hash = (Get-FileHash -LiteralPath $destination -Algorithm SHA256).Hash.ToLowerInvariant()
    $hashRows.Add([pscustomobject]@{
        dataset = $row.dataset
        role = $row.role
        local_relpath = $row.relpath
        bytes = $item.Length
        sha256 = $hash
        source_url = $row.url
    })
    $timestamp = (Get-Date).ToUniversalTime().ToString("o")
    "$timestamp`t$($row.dataset)`t$($row.role)`t$event`tbytes=$($item.Length); sha256=$hash" |
        Add-Content -LiteralPath $logPath -Encoding UTF8
}

$hashPath = Join-Path $checksumDir "nasal_bulk_sha256.tsv"
$hashRows | Export-Csv -LiteralPath $hashPath -Delimiter "`t" -NoTypeInformation
Write-Output "NASAL_BULK_ACQUISITION_COMPLETE files=$($hashRows.Count)"
Write-Output "CHECKSUMS=$hashPath"
