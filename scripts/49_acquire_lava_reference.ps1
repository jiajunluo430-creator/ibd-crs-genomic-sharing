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
New-Item -ItemType Directory -Path $referenceDir -Force | Out-Null
$referenceDir = (Resolve-Path -LiteralPath $referenceDir).Path
if (-not $referenceDir.StartsWith($resolvedRoot + '\', [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Reference directory escaped the project root: $referenceDir"
}

$curl = (Get-Command curl.exe -ErrorAction Stop).Source
$archives = @(
    [pscustomobject]@{ File='lava-ukb-v1.1_chr1-2.zip';   Bytes=[int64]2125499261; Url='https://vu.data.surfsara.nl/index.php/s/7NBVIvtPRdu7Qhz/download' },
    [pscustomobject]@{ File='lava-ukb-v1.1_chr3-4.zip';   Bytes=[int64]1922789237; Url='https://vu.data.surfsara.nl/index.php/s/fy6ITboMojHrQXr/download' },
    [pscustomobject]@{ File='lava-ukb-v1.1_chr5-6.zip';   Bytes=[int64]1913638071; Url='https://vu.data.surfsara.nl/index.php/s/mRz31q0lq7KMcuI/download' },
    [pscustomobject]@{ File='lava-ukb-v1.1_chr7-9.zip';   Bytes=[int64]2367297971; Url='https://vu.data.surfsara.nl/index.php/s/89RXxPN2BlOqxLs/download' },
    [pscustomobject]@{ File='lava-ukb-v1.1_chr10-12.zip'; Bytes=[int64]2026421707; Url='https://vu.data.surfsara.nl/index.php/s/3dU1L2Hap43xuCs/download' },
    [pscustomobject]@{ File='lava-ukb-v1.1_chr13-16.zip'; Bytes=[int64]1841138868; Url='https://vu.data.surfsara.nl/index.php/s/DQqJ2Sqr49RP4xe/download' },
    [pscustomobject]@{ File='lava-ukb-v1.1_chr17-23.zip'; Bytes=[int64]1913810980; Url='https://vu.data.surfsara.nl/index.php/s/U8eg5XfTr8qPzPp/download' }
)

foreach ($archive in $archives) {
    $target = Join-Path $referenceDir $archive.File
    $existing = if (Test-Path -LiteralPath $target -PathType Leaf) {
        (Get-Item -LiteralPath $target).Length
    } else {
        [int64]0
    }
    if ($existing -eq $archive.Bytes) {
        Write-Host "Verified existing archive: $($archive.File)"
        continue
    }
    if ($existing -gt $archive.Bytes) {
        throw "Existing archive is larger than expected: $target"
    }

    $arguments = @(
        '--fail',
        '--location',
        '--retry', '5',
        '--retry-delay', '5',
        '--output', $target
    )
    if ($existing -gt 0) {
        $arguments += @('--continue-at', '-')
    }
    $arguments += $archive.Url
    & $curl @arguments
    if ($LASTEXITCODE -ne 0) {
        throw "curl failed for $($archive.File) with exit code $LASTEXITCODE"
    }
    $actual = (Get-Item -LiteralPath $target).Length
    if ($actual -ne $archive.Bytes) {
        throw "Archive size mismatch for $($archive.File): expected $($archive.Bytes), found $actual"
    }
    Write-Host "Downloaded and size-verified: $($archive.File)"
}

Write-Host "All seven LAVA UKB v1.1 archives are present with expected byte sizes."
