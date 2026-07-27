param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP",
    [ValidateSet("n_eff_primary", "n_total_sensitivity", "both")]
    [string]$Mode = "both",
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
$ldsc = Join-Path $resolvedRoot "vendor\ldsc.py"
$ldRef = Join-Path $resolvedRoot "reference\eur_w_ld_chr\"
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

$modes = if ($Mode -eq "both") {
    @("n_eff_primary", "n_total_sensitivity")
} else {
    @($Mode)
}
$wrapperLog = Join-Path $resolvedRoot (
    "logs\06_run_ldsc_h2_" + (Get-Date -Format "yyyyMMdd_HHmmss") + ".log"
)
"timestamp_utc`tmode`tdataset_id`tevent`tdetail" |
    Set-Content -LiteralPath $wrapperLog -Encoding UTF8

foreach ($currentMode in $modes) {
    $sumstatsDir = Join-Path $resolvedRoot ("data\processed\ldsc\" + $currentMode)
    $outDir = Join-Path $resolvedRoot ("results\ldsc_h2\" + $currentMode)
    New-Item -ItemType Directory -Path $outDir -Force | Out-Null
    foreach ($row in $manifest) {
        $sumstats = Join-Path $sumstatsDir ($row.dataset_id + ".sumstats.gz")
        if (-not (Test-Path -LiteralPath $sumstats)) {
            throw "Missing LDSC sumstats: $sumstats"
        }
        $outPrefix = Join-Path $outDir $row.dataset_id
        $ldscLog = $outPrefix + ".log"
        if ((-not $Force) -and (Test-Path -LiteralPath $ldscLog) -and
            (Select-String -LiteralPath $ldscLog -SimpleMatch "Analysis finished" -Quiet)) {
            "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.dataset_id)`tEXISTING_OK`t$ldscLog" |
                Add-Content -LiteralPath $wrapperLog -Encoding UTF8
            continue
        }
        "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.dataset_id)`tSTART`t$sumstats" |
            Add-Content -LiteralPath $wrapperLog -Encoding UTF8
        & $python $ldsc `
            --h2 $sumstats `
            --ref-ld-chr $ldRef `
            --w-ld-chr $ldRef `
            --out $outPrefix
        if ($LASTEXITCODE -ne 0) {
            throw "LDSC h2 failed for $($row.dataset_id) in mode $currentMode"
        }
        "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.dataset_id)`tCOMPLETE`t$ldscLog" |
            Add-Content -LiteralPath $wrapperLog -Encoding UTF8
    }
}

Write-Output "LDSC_H2_COMPLETE mode=$Mode datasets=$($manifest.Count)"
