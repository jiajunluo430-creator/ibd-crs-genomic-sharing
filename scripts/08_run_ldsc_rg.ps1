param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP",
    [ValidateSet("n_eff_primary", "n_total_sensitivity", "both")]
    [string]$Mode = "both",
    [string[]]$Pair,
    [switch]$Force
)

$ErrorActionPreference = "Stop"
$expectedRoot = [System.IO.Path]::GetFullPath("F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP")
$resolvedRoot = [System.IO.Path]::GetFullPath($ProjectRoot)
if ($resolvedRoot -ne $expectedRoot -or
    $resolvedRoot.StartsWith("D:\", [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Refusing to run outside the frozen F-drive project root"
}

$h2ContextPath = Join-Path $resolvedRoot "results\sinonasal_h2_context.json"
if (-not (Test-Path -LiteralPath $h2ContextPath)) {
    throw "Sinonasal h2 context has not been evaluated"
}
$h2Context = Get-Content -LiteralPath $h2ContextPath -Raw | ConvertFrom-Json

$python = Join-Path $resolvedRoot ".venv\Scripts\python.exe"
$ldsc = Join-Path $resolvedRoot "vendor\ldsc.py"
$ldRef = Join-Path $resolvedRoot "reference\eur_w_ld_chr\"
$pairs = Import-Csv -LiteralPath (
    Join-Path $resolvedRoot "config\rg_pair_manifest.tsv"
) -Delimiter "`t"
if ($Pair -and $Pair.Count -gt 0) {
    $known = @($pairs | ForEach-Object { $_.pair_id })
    $unknown = @($Pair | Where-Object { $_ -notin $known })
    if ($unknown.Count -gt 0) {
        throw "Unknown pair IDs: $($unknown -join ',')"
    }
    $pairs = @($pairs | Where-Object { $_.pair_id -in $Pair })
}

$modes = if ($Mode -eq "both") {
    @("n_eff_primary", "n_total_sensitivity")
} else {
    @($Mode)
}
$wrapperLog = Join-Path $resolvedRoot (
    "logs\08_run_ldsc_rg_" + (Get-Date -Format "yyyyMMdd_HHmmss") + ".log"
)
"timestamp_utc`tmode`tpair_id`tevent`tdetail" |
    Set-Content -LiteralPath $wrapperLog -Encoding UTF8
$failedPairs = [System.Collections.Generic.List[string]]::new()

function Test-LdscRgSuccess {
    param([string]$LogPath)
    if (-not (Test-Path -LiteralPath $LogPath)) {
        return $false
    }
    $logText = Get-Content -LiteralPath $LogPath -Raw
    $hasNumericRg = $logText -match (
        "(?m)^(?:rg|Genetic Correlation):\s+[-+0-9.eE]+\s+\([-+0-9.eE]+\)"
    )
    $hasInternalError = $logText -match "ERROR computing rg"
    return ($hasNumericRg -and -not $hasInternalError)
}

foreach ($currentMode in $modes) {
    $sumstatsDir = Join-Path $resolvedRoot ("data\processed\ldsc\" + $currentMode)
    $outDir = Join-Path $resolvedRoot ("results\ldsc_rg\" + $currentMode)
    New-Item -ItemType Directory -Path $outDir -Force | Out-Null
    foreach ($row in $pairs) {
        $sumstats1 = Join-Path $sumstatsDir ($row.trait1_id + ".sumstats.gz")
        $sumstats2 = Join-Path $sumstatsDir ($row.trait2_id + ".sumstats.gz")
        if (-not (Test-Path -LiteralPath $sumstats1) -or
            -not (Test-Path -LiteralPath $sumstats2)) {
            throw "Missing LDSC sumstats for pair $($row.pair_id)"
        }
        $h2Log1 = Join-Path $resolvedRoot (
            "results\ldsc_h2\$currentMode\" + $row.trait1_id + ".log"
        )
        $h2Log2 = Join-Path $resolvedRoot (
            "results\ldsc_h2\$currentMode\" + $row.trait2_id + ".log"
        )
        if (-not (Test-Path -LiteralPath $h2Log1) -or
            -not (Test-Path -LiteralPath $h2Log2)) {
            throw "Missing univariate LDSC context for pair $($row.pair_id)"
        }
        $outPrefix = Join-Path $outDir $row.pair_id
        $ldscLog = $outPrefix + ".log"
        if ((-not $Force) -and (Test-LdscRgSuccess -LogPath $ldscLog)) {
            "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.pair_id)`tEXISTING_OK`t$ldscLog" |
                Add-Content -LiteralPath $wrapperLog -Encoding UTF8
            continue
        }
        $context = (
            "h2_context=$($h2Context.global_rg_evidence_class);" +
            "complete_core=$($h2Context.complete_evaluation)"
        )
        "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.pair_id)`tSTART`t$context" |
            Add-Content -LiteralPath $wrapperLog -Encoding UTF8
        & $python $ldsc `
            --rg "$sumstats1,$sumstats2" `
            --ref-ld-chr $ldRef `
            --w-ld-chr $ldRef `
            --out $outPrefix
        if (($LASTEXITCODE -ne 0) -or
            -not (Test-LdscRgSuccess -LogPath $ldscLog)) {
            $failure = "$currentMode/$($row.pair_id)"
            $failedPairs.Add($failure)
            "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.pair_id)`tFAILED`t$ldscLog" |
                Add-Content -LiteralPath $wrapperLog -Encoding UTF8
            continue
        }
        "$((Get-Date).ToUniversalTime().ToString('o'))`t$currentMode`t$($row.pair_id)`tCOMPLETE`t$ldscLog" |
            Add-Content -LiteralPath $wrapperLog -Encoding UTF8
    }
}

if ($failedPairs.Count -gt 0) {
    throw "LDSC rg produced no valid numeric result for: $($failedPairs -join ', ')"
}
Write-Output "LDSC_RG_COMPLETE mode=$Mode pairs=$($pairs.Count)"
