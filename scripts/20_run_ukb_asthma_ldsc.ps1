param(
    [string]$ProjectRoot = "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"
)

$ErrorActionPreference = "Stop"
$expectedRoot = [System.IO.Path]::GetFullPath(
    "F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP"
)
$resolvedRoot = [System.IO.Path]::GetFullPath($ProjectRoot)
if ($resolvedRoot -ne $expectedRoot -or
    $resolvedRoot.StartsWith("D:\", [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Refusing to run outside the frozen F-drive project root"
}

$datasets = @(
    "CRS_UKB_GCST90018823",
    "ASTHMA_META_GCST90652530"
)
$pairs = @(
    "IBD__CRS_UKB",
    "CD__CRS_UKB",
    "UC__CRS_UKB",
    "IBD__ASTHMA_META",
    "CD__ASTHMA_META",
    "UC__ASTHMA_META",
    "CRSWNP_META__ASTHMA_META",
    "CRSSNP_META__ASTHMA_META"
)
$python = Join-Path $resolvedRoot ".venv\Scripts\python.exe"

& (Join-Path $resolvedRoot "scripts\05_munge_ldsc.ps1") `
    -ProjectRoot $resolvedRoot -Dataset $datasets
if ($LASTEXITCODE -ne 0) { throw "Effective-N munging failed" }

& (Join-Path $resolvedRoot "scripts\05_munge_ldsc.ps1") `
    -ProjectRoot $resolvedRoot -TotalNSensitivity -Dataset $datasets
if ($LASTEXITCODE -ne 0) { throw "Total-N munging failed" }

& (Join-Path $resolvedRoot "scripts\06_run_ldsc_h2.ps1") `
    -ProjectRoot $resolvedRoot -Mode both -Dataset $datasets
if ($LASTEXITCODE -ne 0) { throw "Univariate LDSC failed" }

& $python (Join-Path $resolvedRoot "scripts\07_parse_ldsc_h2.py")
if ($LASTEXITCODE -ne 0) { throw "Univariate LDSC parsing failed" }

& (Join-Path $resolvedRoot "scripts\08_run_ldsc_rg.ps1") `
    -ProjectRoot $resolvedRoot -Mode both -Pair $pairs
if ($LASTEXITCODE -ne 0) { throw "Bivariate LDSC failed" }

& $python (Join-Path $resolvedRoot "scripts\09_parse_ldsc_rg.py")
if ($LASTEXITCODE -ne 0) { throw "Bivariate LDSC parsing failed" }

Write-Output "UKB_ASTHMA_LDSC_COMPLETE"
