[CmdletBinding()]
param(
    [string]$ProjectRoot = 'F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP'
)

$ErrorActionPreference = 'Stop'

$resolvedRoot = (Resolve-Path -LiteralPath $ProjectRoot).Path
$expectedRoot = 'F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP'
if ($resolvedRoot -ne $expectedRoot -or $resolvedRoot.StartsWith('D:\')) {
    throw "Refusing to operate outside the designated project root: $resolvedRoot"
}

$referenceDir = Join-Path $resolvedRoot 'data\reference\lava_ukb_v1.1'
$referenceDir = (Resolve-Path -LiteralPath $referenceDir).Path
if (-not $referenceDir.StartsWith($resolvedRoot + '\', [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Reference directory escaped the project root: $referenceDir"
}

$archives = @(
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr1-2.zip'
        Bytes = [int64]2125499261
        Url = 'https://vu.data.surfsara.nl/index.php/s/7NBVIvtPRdu7Qhz/download'
    },
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr3-4.zip'
        Bytes = [int64]1922789237
        Url = 'https://vu.data.surfsara.nl/index.php/s/fy6ITboMojHrQXr/download'
    },
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr5-6.zip'
        Bytes = [int64]1913638071
        Url = 'https://vu.data.surfsara.nl/index.php/s/mRz31q0lq7KMcuI/download'
    },
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr7-9.zip'
        Bytes = [int64]2367297971
        Url = 'https://vu.data.surfsara.nl/index.php/s/89RXxPN2BlOqxLs/download'
    },
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr10-12.zip'
        Bytes = [int64]2026421707
        Url = 'https://vu.data.surfsara.nl/index.php/s/3dU1L2Hap43xuCs/download'
    },
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr13-16.zip'
        Bytes = [int64]1841138868
        Url = 'https://vu.data.surfsara.nl/index.php/s/DQqJ2Sqr49RP4xe/download'
    },
    [pscustomobject]@{
        File = 'lava-ukb-v1.1_chr17-23.zip'
        Bytes = [int64]1913810980
        Url = 'https://vu.data.surfsara.nl/index.php/s/U8eg5XfTr8qPzPp/download'
    }
)

Add-Type -AssemblyName System.IO.Compression

function Write-AtomicTsv {
    param(
        [Parameter(Mandatory)] [object[]]$Rows,
        [Parameter(Mandatory)] [string]$Path
    )
    $temp = "$Path.tmp"
    $Rows | ConvertTo-Csv -Delimiter "`t" -NoTypeInformation |
        ForEach-Object { $_ -replace '"', '' } |
        Set-Content -LiteralPath $temp -Encoding utf8
    Move-Item -LiteralPath $temp -Destination $Path -Force
}

function Get-BufferedSha256 {
    param(
        [Parameter(Mandatory)] [string]$Path
    )
    $buffer = [byte[]]::new(4MB)
    $hasher = [System.Security.Cryptography.IncrementalHash]::CreateHash(
        [System.Security.Cryptography.HashAlgorithmName]::SHA256
    )
    $stream = [System.IO.FileStream]::new(
        $Path,
        [System.IO.FileMode]::Open,
        [System.IO.FileAccess]::Read,
        [System.IO.FileShare]::Read,
        4MB,
        [System.IO.FileOptions]::SequentialScan
    )
    try {
        while (($read = $stream.Read($buffer, 0, $buffer.Length)) -gt 0) {
            $hasher.AppendData($buffer, 0, $read)
        }
        return [System.Convert]::ToHexString(
            $hasher.GetHashAndReset()
        ).ToLowerInvariant()
    } finally {
        $stream.Dispose()
        $hasher.Dispose()
    }
}

$archiveManifest = [System.Collections.Generic.List[object]]::new()
$entryManifest = [System.Collections.Generic.List[object]]::new()

foreach ($archive in $archives) {
    $zipPath = Join-Path $referenceDir $archive.File
    Write-Host "Checking archive: $($archive.File)"
    if (-not (Test-Path -LiteralPath $zipPath -PathType Leaf)) {
        throw "Missing archive: $zipPath"
    }
    $actualBytes = (Get-Item -LiteralPath $zipPath).Length
    if ($actualBytes -ne $archive.Bytes) {
        throw "Archive size mismatch for $($archive.File): expected $($archive.Bytes), found $actualBytes"
    }

    $sha256 = Get-BufferedSha256 -Path $zipPath
    Write-Host "SHA-256 recorded: $($archive.File)"
    $archiveManifest.Add([pscustomobject]@{
        file = $archive.File
        expected_bytes = $archive.Bytes
        actual_bytes = $actualBytes
        sha256 = $sha256
        source_url = $archive.Url
        verified = $true
    })

    $zip = [System.IO.Compression.ZipFile]::OpenRead($zipPath)
    try {
        foreach ($entry in $zip.Entries) {
            $entryName = $entry.FullName.Replace('/', '\')
            $segments = $entryName.Split('\', [System.StringSplitOptions]::RemoveEmptyEntries)
            if (
                [System.IO.Path]::IsPathRooted($entryName) -or
                $entryName.Contains(':') -or
                $segments -contains '..'
            ) {
                throw "Unsafe archive entry in $($archive.File): $($entry.FullName)"
            }

            $targetPath = [System.IO.Path]::GetFullPath((Join-Path $referenceDir $entryName))
            if (-not $targetPath.StartsWith($referenceDir + '\', [System.StringComparison]::OrdinalIgnoreCase)) {
                throw "Archive entry escaped the reference directory: $($entry.FullName)"
            }

            if ([string]::IsNullOrEmpty($entry.Name)) {
                [System.IO.Directory]::CreateDirectory($targetPath) | Out-Null
                continue
            }
            [System.IO.Directory]::CreateDirectory(
                [System.IO.Path]::GetDirectoryName($targetPath)
            ) | Out-Null

            $status = 'extracted'
            if (Test-Path -LiteralPath $targetPath -PathType Leaf) {
                $existingLength = (Get-Item -LiteralPath $targetPath).Length
                if ($existingLength -ne $entry.Length) {
                    throw "Existing extracted file has the wrong size: $targetPath"
                }
                $status = 'existing_size_verified'
            } else {
                $tempPath = "$targetPath.extracting.$PID"
                $inputStream = $entry.Open()
                $outputStream = [System.IO.File]::Open(
                    $tempPath,
                    [System.IO.FileMode]::CreateNew,
                    [System.IO.FileAccess]::Write,
                    [System.IO.FileShare]::None
                )
                try {
                    $inputStream.CopyTo($outputStream)
                } finally {
                    $outputStream.Dispose()
                    $inputStream.Dispose()
                }
                if ((Get-Item -LiteralPath $tempPath).Length -ne $entry.Length) {
                    throw "Extracted entry size mismatch: $($entry.FullName)"
                }
                Move-Item -LiteralPath $tempPath -Destination $targetPath
            }

            $entryManifest.Add([pscustomobject]@{
                archive = $archive.File
                entry = $entry.FullName
                uncompressed_bytes = $entry.Length
                target = $targetPath
                status = $status
            })
        }
    } finally {
        $zip.Dispose()
    }
    Write-Host "Entries extracted or size-verified: $($archive.File)"
}

$expectedReferenceFiles = foreach ($chromosome in 1..22) {
    foreach ($extension in @('.info', '.bcor')) {
        Join-Path $referenceDir "lava-ukb-v1.1_chr$chromosome$extension"
    }
}
$missingReferenceFiles = $expectedReferenceFiles |
    Where-Object { -not (Test-Path -LiteralPath $_ -PathType Leaf) }
if ($missingReferenceFiles.Count -gt 0) {
    throw "Extracted reference is incomplete; first missing file: $($missingReferenceFiles[0])"
}

$invalidReferenceFiles = $expectedReferenceFiles |
    Where-Object { (Get-Item -LiteralPath $_).Length -le 0 }
if ($invalidReferenceFiles.Count -gt 0) {
    throw "Extracted reference contains an empty file: $($invalidReferenceFiles[0])"
}

Write-AtomicTsv -Rows $archiveManifest.ToArray() -Path (
    Join-Path $referenceDir 'lava_reference_archive_manifest.tsv'
)
Write-AtomicTsv -Rows $entryManifest.ToArray() -Path (
    Join-Path $referenceDir 'lava_reference_entry_manifest.tsv'
)

[pscustomobject]@{
    archives_verified = $archiveManifest.Count
    entries_verified = $entryManifest.Count
    autosomal_reference_files = $expectedReferenceFiles.Count
    reference_prefix = Join-Path $referenceDir 'lava-ukb-v1.1'
    status = 'PASS'
} | Format-List
