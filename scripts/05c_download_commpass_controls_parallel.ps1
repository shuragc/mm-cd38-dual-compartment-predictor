param(
    [int]$MaxThreads = 6
)
$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
[Net.ServicePointManager]::DefaultConnectionLimit = 32

$RootDir = Split-Path -Parent $PSScriptRoot
$ctrlCsv = Join-Path $RootDir "data\raw\gdc_commpass\MMRF_COMMPASS_CONTROL_200_manifest.csv"
$outDir  = Join-Path $RootDir "data\raw\gdc_commpass\star_counts_control"
New-Item -ItemType Directory -Force -Path $outDir | Out-Null

$targets = Import-Csv $ctrlCsv
Write-Host "Starting $MaxThreads-thread parallel GDC download for $($targets.Count) matched Non-Dara controls..."

$workerBlock = {
    param($FileId, $FileName, $FileSize, $SubmitterId, $SampleSubId, $OutDir)
    [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
    $dest = Join-Path $OutDir "${SubmitterId}__${SampleSubId}__${FileName}"
    $targetLen = [int64]$FileSize
    if ((Test-Path $dest) -and ((Get-Item $dest).Length -eq $targetLen)) {
        return "EXISTS"
    }
    $url = "https://api.gdc.cancer.gov/data/$FileId"
    $buf = New-Object byte[] (131072)
    for ($att = 1; $att -le 12; $att++) {
        $resp = $null; $inS = $null; $outS = $null
        try {
            $existing = if (Test-Path $dest) { (Get-Item $dest).Length } else { 0L }
            if ($existing -eq $targetLen) { return "OK" }
            if ($existing -gt $targetLen) { Remove-Item -Force $dest; $existing = 0L }

            $req = [System.Net.HttpWebRequest]::Create($url)
            $req.Method = "GET"
            $req.UserAgent = "CD38-MM-Research/1.0"
            $req.Timeout = 45000
            $req.ReadWriteTimeout = 60000
            $useResume = $false
            if ($existing -gt 0 -and $existing -lt $targetLen) {
                $req.AddRange($existing)
                $useResume = $true
            }
            $resp = $req.GetResponse()
            $sc = [int]$resp.StatusCode
            $cr = $resp.Headers["Content-Range"]
            if ($useResume -and $sc -eq 206 -and $cr -match ("^bytes\s+" + $existing + "-")) {
                $fm = [System.IO.FileMode]::Append
            } else {
                $fm = [System.IO.FileMode]::Create
            }
            $inS = $resp.GetResponseStream()
            $outS = New-Object System.IO.FileStream($dest, $fm, [System.IO.FileAccess]::Write)
            while (($r = $inS.Read($buf, 0, $buf.Length)) -gt 0) {
                $outS.Write($buf, 0, $r)
            }
            $outS.Close(); $inS.Close(); $resp.Close()
            if ((Get-Item $dest).Length -eq $targetLen) { return "OK" }
        } catch {
            if ($outS) { try { $outS.Close() } catch {} }
            if ($inS) { try { $inS.Close() } catch {} }
            if ($resp) { try { $resp.Close() } catch {} }
            Start-Sleep -Seconds 2
        }
    }
    return "FAIL:$FileId"
}

$pool = [RunspaceFactory]::CreateRunspacePool(1, $MaxThreads)
$pool.Open()
$jobs = @()
foreach ($t in $targets) {
    $ps = [PowerShell]::Create()
    $ps.RunspacePool = $pool
    [void]$ps.AddScript($workerBlock).AddArgument($t.file_id).AddArgument($t.file_name).AddArgument($t.file_size).AddArgument($t.submitter_id).AddArgument($t.sample_submitter_id).AddArgument($outDir)
    $jobs += [PSCustomObject]@{ PS = $ps; Handle = $ps.BeginInvoke() }
}

$done = 0; $ok = 0; $fail = 0
foreach ($j in $jobs) {
    $res = $j.PS.EndInvoke($j.Handle)
    $j.PS.Dispose()
    $done++
    if ($res -eq "OK" -or $res -eq "EXISTS") { $ok++ } else { $fail++ }
    if (($done % 25) -eq 0 -or $done -eq $jobs.Count) {
        Write-Host "  [PROGRESS] $done / $($jobs.Count) processed (OK=$ok, FAIL=$fail)"
    }
}
$pool.Close(); $pool.Dispose()
Write-Host "Finished parallel download: OK=$ok, FAIL=$fail"
