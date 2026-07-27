param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP",
    [switch]$TotalNSensitivity,
    [string[]]$Dataset,
    [switch]$Force
)

$ErrorActionPreference = "Stop"
$expectedRoot = [System.IO.Path]::GetFullPath("F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
$resolvedRoot = [System.IO.Path]::GetFullPath($ProjectRoot)
if ($resolvedRoot -ne $expectedRoot -or
    $resolvedRoot.StartsWith("D:\", [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Refusing to run outside the frozen F-drive project root"
}

$python = Join-Path $resolvedRoot ".venv\Scripts\python.exe"
$munge = Join-Path $resolvedRoot "vendor\munge_sumstats.py"
$mergeAlleles = Join-Path $resolvedRoot "reference\eur_w_ld_chr\w_hm3.snplist"
foreach ($required in @($python, $munge, $mergeAlleles)) {
    if (-not (Test-Path -LiteralPath $required)) {
        throw "Missing required LDSC asset: $required"
    }
}

$manifest = Import-Csv -LiteralPath (
    Join-Path $resolvedRoot "config\harmonization_manifest.tsv"
) -Delimiter "`t"
if ($Dataset -and $Dataset.Count -gt 0) {
    $known = @($manifest | ForEach-Object { $_.dataset_id })
    $unknown = @($Dataset | Where-Object { $_ -notin $known })
    if ($unknown.Count -gt 0) {
        throw "Unknown dataset IDs: $($unknown -join ',')"
    }
    $manifest = @($manifest | Where-Object { $_.dataset_id -in $Dataset })
}

$preDir = Join-Path $resolvedRoot "data\processed\pre_munge"
$mode = if ($TotalNSensitivity) { "n_total_sensitivity" } else { "n_eff_primary" }
$nColumn = if ($TotalNSensitivity) { "N_TOTAL" } else { "N_EFF" }
$outDir = Join-Path $resolvedRoot ("data\processed\ldsc\" + $mode)
$logDir = Join-Path $resolvedRoot "logs"
New-Item -ItemType Directory -Path $outDir -Force | Out-Null
New-Item -ItemType Directory -Path $logDir -Force | Out-Null
$wrapperLog = Join-Path $logDir (
    "05_munge_ldsc_" + $mode + "_" + (Get-Date -Format "yyyyMMdd_HHmmss") + ".log"
)
"timestamp_utc`tdataset_id`tevent`tdetail" |
    Set-Content -LiteralPath $wrapperLog -Encoding UTF8

foreach ($row in $manifest) {
    $input = Join-Path $preDir ($row.dataset_id + ".pre_munge.tsv.gz")
    if (-not (Test-Path -LiteralPath $input)) {
        throw "Missing harmonized pre-munge input: $input"
    }
    $outPrefix = Join-Path $outDir $row.dataset_id
    $existingSumstats = $outPrefix + ".sumstats.gz"
    $existingLog = $outPrefix + ".log"
    if ((-not $Force) -and
        (Test-Path -LiteralPath $existingSumstats) -and
        ((Get-Item -LiteralPath $existingSumstats).Length -gt 0) -and
        (Test-Path -LiteralPath $existingLog) -and
        (Select-String -LiteralPath $existingLog -SimpleMatch "Conversion finished" -Quiet)) {
        "$((Get-Date).ToUniversalTime().ToString('o'))`t$($row.dataset_id)`tEXISTING_OK`toutput=$existingSumstats" |
            Add-Content -LiteralPath $wrapperLog -Encoding UTF8
        continue
    }
    "$((Get-Date).ToUniversalTime().ToString('o'))`t$($row.dataset_id)`tSTART`tN_column=$nColumn" |
        Add-Content -LiteralPath $wrapperLog -Encoding UTF8
    & $python $munge `
        --sumstats $input `
        --snp SNP `
        --a1 A1 `
        --a2 A2 `
        --p P `
        --N-col $nColumn `
        --signed-sumstats "Z,0" `
        --merge-alleles $mergeAlleles `
        --chunksize 500000 `
        --out $outPrefix
    if ($LASTEXITCODE -ne 0) {
        throw "munge_sumstats failed for $($row.dataset_id) in mode $mode"
    }

    $sumstats = $outPrefix + ".sumstats.gz"
    $sha256 = [System.Security.Cryptography.SHA256]::Create()
    $stream = [System.IO.File]::OpenRead($sumstats)
    try {
        $hash = (
            [System.BitConverter]::ToString($sha256.ComputeHash($stream))
        ).Replace("-", "").ToLowerInvariant()
    } finally {
        $stream.Dispose()
        $sha256.Dispose()
    }
    "$((Get-Date).ToUniversalTime().ToString('o'))`t$($row.dataset_id)`tCOMPLETE`tsha256=$hash; output=$sumstats" |
        Add-Content -LiteralPath $wrapperLog -Encoding UTF8
}

Write-Output "MUNGE_COMPLETE mode=$mode datasets=$($manifest.Count)"
