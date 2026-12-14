$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$RootDir = Split-Path -Parent $PSScriptRoot
$ctrlCsv = Join-Path $RootDir "data\raw\gdc_commpass\MMRF_COMMPASS_CONTROL_200_manifest.csv"
$outDir = Join-Path $RootDir "data\raw\gdc_commpass\star_counts_control"
$tarDir = Join-Path $RootDir "data\raw\gdc_commpass\control_bundles"
New-Item -ItemType Directory -Force -Path $outDir, $tarDir | Out-Null

$targets = Import-Csv $ctrlCsv
$chunkSize = 50
$nChunks = [math]::Ceiling($targets.Count / $chunkSize)
Write-Host "Downloading $($targets.Count) CoMMpass control STAR-Counts via GDC bulk POST /data in $nChunks compressed bundles..."

$buffer = New-Object byte[] (262144)
for ($c = 0; $c -lt $nChunks; $c++) {
    $start = $c * $chunkSize
    $end = [math]::Min($targets.Count - 1, $start + $chunkSize - 1)
    $slice = $targets[$start..$end]
    $tarPath = Join-Path $tarDir ("commpass_ctrl_batch_" + ($c + 1) + ".tar.gz")
    $extractDir = Join-Path $tarDir ("batch_" + ($c + 1))

    if (-not (Test-Path $tarPath) -or (Get-Item $tarPath).Length -lt 1MB) {
        $ids = @($slice | ForEach-Object { $_.file_id })
        $bodyBytes = [System.Text.Encoding]::UTF8.GetBytes((@{ ids = $ids } | ConvertTo-Json -Compress))
        Write-Host "  [Batch $($c+1)/$nChunks] Requesting $($ids.Count) compressed files from GDC..."
        $done = $false
        for ($att = 1; $att -le 5; $att++) {
            $resp = $null; $inS = $null; $outS = $null
            try {
                $req = [System.Net.HttpWebRequest]::Create("https://api.gdc.cancer.gov/data")
                $req.Method = "POST"
                $req.ContentType = "application/json"
                $req.UserAgent = "CD38-MM-Research/1.0"
                $req.Timeout = 180000
                $req.ReadWriteTimeout = 180000
                $req.ContentLength = $bodyBytes.Length
                $reqStream = $req.GetRequestStream()
                $reqStream.Write($bodyBytes, 0, $bodyBytes.Length)
                $reqStream.Close()

                $resp = $req.GetResponse()
                $inS = $resp.GetResponseStream()
                $outS = New-Object System.IO.FileStream($tarPath, [System.IO.FileMode]::Create, [System.IO.FileAccess]::Write)
                while (($r = $inS.Read($buffer, 0, $buffer.Length)) -gt 0) {
                    $outS.Write($buffer, 0, $r)
                }
                $outS.Close(); $inS.Close(); $resp.Close()
                $mb = [math]::Round((Get-Item $tarPath).Length / 1MB, 2)
                Write-Host "  [DONE Batch $($c+1)/$nChunks] $tarPath ($mb MB)"
                $done = $true
                break
            } catch {
                if ($outS) { try { $outS.Close() } catch {} }
                if ($inS) { try { $inS.Close() } catch {} }
                if ($resp) { try { $resp.Close() } catch {} }
                Write-Host "    [RETRY $att/5] Batch $($c+1) error: $($_.Exception.Message)"
                Start-Sleep -Seconds 5
            }
        }
        if (-not $done) { throw "Failed batch $($c+1)" }
    }

    New-Item -ItemType Directory -Force -Path $extractDir | Out-Null
    & tar -xzf $tarPath -C $extractDir
    foreach ($t in $slice) {
        $src = Join-Path $extractDir "$($t.file_id)\$($t.file_name)"
        $dest = Join-Path $outDir "$($t.submitter_id)__$($t.sample_submitter_id)__$($t.file_name)"
        if ((Test-Path $src) -and (-not (Test-Path $dest))) {
            Copy-Item -Force -Path $src -Destination $dest
        }
    }
    $countNow = (Get-ChildItem $outDir -File).Count
    Write-Host "  [EXTRACTED] Total control STAR-Counts ready: $countNow / $($targets.Count)"
}
Write-Host "All control STAR-Counts bundles completed."
