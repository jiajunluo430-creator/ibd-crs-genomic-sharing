param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"
)

$ErrorActionPreference = "Stop"
$expectedRoot = [System.IO.Path]::GetFullPath("F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
$resolvedRoot = [System.IO.Path]::GetFullPath($ProjectRoot)
if ($resolvedRoot -ne $expectedRoot) {
    throw "Refusing to run: ProjectRoot must be exactly $expectedRoot"
}
if ($resolvedRoot.StartsWith("D:\", [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Refusing to write project assets to D:"
}

$manifestPath = Join-Path $resolvedRoot "config\download_manifest.tsv"
$logDir = Join-Path $resolvedRoot "logs"
$checksumDir = Join-Path $resolvedRoot "checksums"
foreach ($dir in @($logDir, $checksumDir)) {
    New-Item -ItemType Directory -Path $dir -Force | Out-Null
}

$runStamp = Get-Date -Format "yyyyMMdd_HHmmss"
$logPath = Join-Path $logDir "01_acquire_core_data_$runStamp.log"
$hashPath = Join-Path $checksumDir "core_data_sha256.tsv"
"timestamp_utc`tdataset_id`tevent`tdetail" |
    Set-Content -LiteralPath $logPath -Encoding UTF8

function Write-AuditLog {
    param([string]$DatasetId, [string]$Event, [string]$Detail)
    $ts = (Get-Date).ToUniversalTime().ToString("o")
    "$ts`t$DatasetId`t$Event`t$Detail" |
        Add-Content -LiteralPath $logPath -Encoding UTF8
}

function Get-HashHex {
    param(
        [Parameter(Mandatory = $true)][string]$Path,
        [Parameter(Mandatory = $true)][ValidateSet("MD5", "SHA256")][string]$Algorithm
    )
    $stream = [System.IO.File]::OpenRead($Path)
    try {
        $hasher = if ($Algorithm -eq "MD5") {
            [System.Security.Cryptography.MD5]::Create()
        } else {
            [System.Security.Cryptography.SHA256]::Create()
        }
        try {
            $bytes = $hasher.ComputeHash($stream)
            return ([System.BitConverter]::ToString($bytes)).Replace("-", "").ToLowerInvariant()
        } finally {
            $hasher.Dispose()
        }
    } finally {
        $stream.Dispose()
    }
}

$rows = Import-Csv -LiteralPath $manifestPath -Delimiter "`t"
$hashRows = [System.Collections.Generic.List[object]]::new()

foreach ($row in $rows) {
    $relative = $row.local_relpath -replace "/", "\"
    $destination = [System.IO.Path]::GetFullPath((Join-Path $resolvedRoot $relative))
    if (-not $destination.StartsWith(
        $resolvedRoot + "\",
        [System.StringComparison]::OrdinalIgnoreCase
    )) {
        throw "Refusing out-of-project destination: $destination"
    }
    New-Item -ItemType Directory -Path (Split-Path -Parent $destination) -Force |
        Out-Null

    $expectedMd5 = [string]$row.expected_md5
    $ready = $false
    if (Test-Path -LiteralPath $destination) {
        if ($expectedMd5) {
            $existingMd5 = Get-HashHex -Path $destination -Algorithm MD5
            if ($existingMd5 -eq $expectedMd5.ToLowerInvariant()) {
                $ready = $true
                Write-AuditLog $row.dataset_id "EXISTING_OK" "MD5=$existingMd5"
            } else {
                Write-AuditLog $row.dataset_id "EXISTING_MISMATCH_OR_PARTIAL" "MD5=$existingMd5 expected=$expectedMd5"
            }
        } elseif ((Get-Item -LiteralPath $destination).Length -gt 0) {
            $ready = $true
            Write-AuditLog $row.dataset_id "EXISTING_UNCHECKED" "No source MD5 expectation"
        }
    }

    if (-not $ready) {
        if ($row.source_type -eq "local_copy") {
            $source = [System.IO.Path]::GetFullPath(($row.local_source -replace "/", "\"))
            if (-not $source.StartsWith("F:\", [System.StringComparison]::OrdinalIgnoreCase)) {
                throw "Refusing non-F local source: $source"
            }
            if (-not (Test-Path -LiteralPath $source)) {
                throw "Missing local source for $($row.dataset_id): $source"
            }
            Write-AuditLog $row.dataset_id "COPY_START" $source
            Copy-Item -LiteralPath $source -Destination $destination -Force
            Write-AuditLog $row.dataset_id "COPY_END" "bytes=$((Get-Item -LiteralPath $destination).Length)"
        } elseif ($row.source_type -eq "remote") {
            if (-not $row.source_url.StartsWith("https://")) {
                throw "Only HTTPS downloads are allowed: $($row.source_url)"
            }
            Write-AuditLog $row.dataset_id "DOWNLOAD_START" $row.source_url
            & curl.exe --fail --location --retry 6 --retry-delay 5 `
                --continue-at - --output $destination $row.source_url
            if ($LASTEXITCODE -ne 0) {
                throw "curl failed for $($row.dataset_id) with exit code $LASTEXITCODE"
            }
            Write-AuditLog $row.dataset_id "DOWNLOAD_END" "bytes=$((Get-Item -LiteralPath $destination).Length)"
        } else {
            throw "Unsupported source_type: $($row.source_type)"
        }
    }

    $fileInfo = Get-Item -LiteralPath $destination
    $md5 = Get-HashHex -Path $destination -Algorithm MD5
    $sha256 = Get-HashHex -Path $destination -Algorithm SHA256
    $md5Status = if ($expectedMd5 -and $md5 -eq $expectedMd5.ToLowerInvariant()) {
        "MATCH"
    } elseif ($expectedMd5) {
        "MISMATCH"
    } else {
        "NO_EXPECTATION"
    }
    Write-AuditLog $row.dataset_id "HASH" (
        "bytes=$($fileInfo.Length); md5=$md5; expected_md5=$expectedMd5; " +
        "status=$md5Status; sha256=$sha256"
    )
    if ($md5Status -eq "MISMATCH") {
        throw "MD5 mismatch for $($row.dataset_id): got $md5 expected $expectedMd5"
    }
    $hashRows.Add([pscustomobject]@{
        dataset_id = $row.dataset_id
        file_kind = $row.file_kind
        local_relpath = $row.local_relpath
        bytes = $fileInfo.Length
        md5 = $md5
        expected_md5 = $expectedMd5
        md5_status = $md5Status
        sha256 = $sha256
        checked_utc = (Get-Date).ToUniversalTime().ToString("o")
    })
}

$hashRows |
    Export-Csv -LiteralPath $hashPath -Delimiter "`t" -NoTypeInformation -Encoding UTF8
Write-AuditLog "ALL" "COMPLETE" "files=$($hashRows.Count); hashes=$hashPath"
Write-Output "ACQUISITION_COMPLETE"
Write-Output "LOG=$logPath"
Write-Output "HASHES=$hashPath"
