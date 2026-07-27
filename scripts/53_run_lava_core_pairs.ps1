[CmdletBinding()]
param(
    [string]$ProjectRoot = 'F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP',
    [ValidateRange(1, 2)]
    [int]$MaxParallel = 1,
    [string[]]$PairIds = @()
)

$ErrorActionPreference = 'Stop'

$resolvedRoot = (Resolve-Path -LiteralPath $ProjectRoot).Path
$expectedRoot = 'F:\DATA\TCGA_SC_ST_PROJECT\IBD_CRS_QDP'
if ($resolvedRoot -ne $expectedRoot -or $resolvedRoot.StartsWith('D:\')) {
    throw "Refusing to operate outside the designated project root: $resolvedRoot"
}

$rscript = 'D:\APP\R-4.5.2\bin\Rscript.exe'
$runner = Join-Path $resolvedRoot 'scripts\50_run_lava_local_rg.R'
$pairRegistry = Join-Path $resolvedRoot 'data\processed\lava\lava_core_pairs.tsv'
$referenceDir = Join-Path $resolvedRoot 'data\reference\lava_ukb_v1.1'
$resultDir = Join-Path $resolvedRoot 'results\lava'
$logDir = Join-Path $resolvedRoot 'logs\lava'

foreach ($required in @($rscript, $runner, $pairRegistry, $referenceDir)) {
    if (-not (Test-Path -LiteralPath $required)) {
        throw "Missing required LAVA input: $required"
    }
}

$missingReference = foreach ($chromosome in 1..22) {
    foreach ($extension in @('.info', '.bcor')) {
        $path = Join-Path $referenceDir "lava-ukb-v1.1_chr$chromosome$extension"
        if (-not (Test-Path -LiteralPath $path -PathType Leaf)) {
            $path
        }
    }
}
if (@($missingReference).Count -gt 0) {
    throw "LAVA reference is incomplete; first missing file: $($missingReference[0])"
}

[System.IO.Directory]::CreateDirectory($resultDir) | Out-Null
[System.IO.Directory]::CreateDirectory($logDir) | Out-Null

$registry = Import-Csv -LiteralPath $pairRegistry -Delimiter "`t"
$knownPairs = @($registry.pair_id)
if ($knownPairs.Count -ne 6) {
    throw "Expected six core pair IDs, found $($knownPairs.Count)"
}

if ($PairIds.Count -eq 0) {
    $selectedPairs = $knownPairs
} else {
    $unknown = @($PairIds | Where-Object { $_ -notin $knownPairs })
    if ($unknown.Count -gt 0) {
        throw "Unknown pair ID: $($unknown[0])"
    }
    $selectedPairs = @($knownPairs | Where-Object { $_ -in $PairIds })
}

function Test-PairComplete {
    param([Parameter(Mandatory)] [string]$PairId)
    $requiredOutputs = @(
        "$PairId.univ.tsv",
        "$PairId.locus_registry.tsv",
        "$PairId.bivar.tsv",
        "$PairId.failures.tsv",
        "$PairId.metadata.tsv"
    ) | ForEach-Object { Join-Path $resultDir $_ }
    return @(
        $requiredOutputs | Where-Object {
            -not (Test-Path -LiteralPath $_ -PathType Leaf)
        }
    ).Count -eq 0
}

$active = @()
$queue = [System.Collections.Generic.Queue[string]]::new()
foreach ($pairId in $selectedPairs) {
    if (Test-PairComplete -PairId $pairId) {
        Write-Host "Already complete; skipping: $pairId"
        continue
    }

    $runningRows = @(
        Get-CimInstance Win32_Process |
            Where-Object {
                $_.Name -eq 'Rscript.exe' -and
                $_.CommandLine -like '*bin\x64\Rscript.exe*' -and
                $_.CommandLine -like '*50_run_lava_local_rg.R*' -and
                $_.CommandLine -like "*--pair-id*$pairId*"
            }
    )
    if ($runningRows.Count -gt 1) {
        throw "More than one active x64 R process was found for $pairId"
    }
    if ($runningRows.Count -eq 1) {
        $process = Get-Process -Id $runningRows[0].ProcessId -ErrorAction Stop
        $stderr = Get-ChildItem -LiteralPath $logDir `
            -Filter "${pairId}.*.stderr.log" -File |
            Sort-Object LastWriteTime -Descending |
            Select-Object -First 1
        $stdout = Get-ChildItem -LiteralPath $logDir `
            -Filter "${pairId}.*.stdout.log" -File |
            Sort-Object LastWriteTime -Descending |
            Select-Object -First 1
        $active += [pscustomobject]@{
            PairId = $pairId
            Process = $process
            Stdout = if ($stdout) { $stdout.FullName } else { '' }
            Stderr = if ($stderr) { $stderr.FullName } else { '' }
            Started = $process.StartTime
            Adopted = $true
        }
        Write-Host "Adopted active pair $pairId (PID $($process.Id))"
        continue
    }
    $queue.Enqueue($pairId)
}

if ($active.Count -gt $MaxParallel) {
    throw (
        "Found {0} active LAVA pairs, exceeding MaxParallel={1}" -f
        $active.Count, $MaxParallel
    )
}

$failed = [System.Collections.Generic.List[object]]::new()

while ($queue.Count -gt 0 -or $active.Count -gt 0) {
    while ($queue.Count -gt 0 -and $active.Count -lt $MaxParallel) {
        $pairId = $queue.Dequeue()
        $stamp = Get-Date -Format 'yyyyMMdd_HHmmss'
        $stdout = Join-Path $logDir "${pairId}.$stamp.stdout.log"
        $stderr = Join-Path $logDir "${pairId}.$stamp.stderr.log"
        $process = Start-Process `
            -FilePath $rscript `
            -ArgumentList @($runner, '--pair-id', $pairId) `
            -WorkingDirectory $resolvedRoot `
            -RedirectStandardOutput $stdout `
            -RedirectStandardError $stderr `
            -WindowStyle Hidden `
            -PassThru
        $active += [pscustomobject]@{
            PairId = $pairId
            Process = $process
            Stdout = $stdout
            Stderr = $stderr
            Started = Get-Date
            Adopted = $false
        }
        Write-Host "Started $pairId (PID $($process.Id)); stderr: $stderr"
    }

    $stillActive = @()
    foreach ($entry in $active) {
        $entry.Process.Refresh()
        if (-not $entry.Process.HasExited) {
            $stillActive += $entry
            continue
        }

        $pairComplete = Test-PairComplete -PairId $entry.PairId
        $exitAccepted = (
            ($entry.Adopted -and $pairComplete) -or
            (
                -not $entry.Adopted -and
                $entry.Process.ExitCode -eq 0 -and
                $pairComplete
            )
        )
        if ($exitAccepted) {
            $elapsed = (Get-Date) - $entry.Started
            Write-Host (
                "Completed {0} in {1:N1} minutes" -f
                $entry.PairId, $elapsed.TotalMinutes
            )
        } else {
            $failed.Add([pscustomobject]@{
                pair_id = $entry.PairId
                exit_code = if ($entry.Adopted) {
                    'unavailable_for_adopted_process'
                } else {
                    $entry.Process.ExitCode
                }
                stdout = $entry.Stdout
                stderr = $entry.Stderr
            })
            Write-Warning (
                "LAVA pair failed: {0} (exit {1})" -f
                $entry.PairId,
                $(if ($entry.Adopted) {
                    'unavailable_for_adopted_process'
                } else {
                    $entry.Process.ExitCode
                })
            )
        }
    }
    $active = $stillActive

    if ($queue.Count -gt 0 -or $active.Count -gt 0) {
        Start-Sleep -Seconds 10
    }
}

if ($failed.Count -gt 0) {
    $failed | Format-Table -AutoSize
    throw "$($failed.Count) LAVA pair run(s) failed; inspect the recorded logs."
}

$incomplete = @($selectedPairs | Where-Object { -not (Test-PairComplete -PairId $_) })
if ($incomplete.Count -gt 0) {
    throw "Pair outputs remained incomplete: $($incomplete -join ', ')"
}

[pscustomobject]@{
    selected_pairs = $selectedPairs.Count
    completed_pairs = @($selectedPairs | Where-Object { Test-PairComplete -PairId $_ }).Count
    max_parallel = $MaxParallel
    status = 'PASS'
} | Format-List
