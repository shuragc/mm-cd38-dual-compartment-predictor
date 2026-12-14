param(
    [string[]]$Datasets = @(
        "GSE161195",
        "GSE181277",
        "S-BSST2098",
        "GDC_COMMPASS_CD38_RNA",
        "MENDELEY_NK",
        "ZENODO_MMRF_ATLAS",
        "CODE_REFS",
        "GSE279782"
    ),
    [switch]$AllowLarge,
    [switch]$MetadataOnly
)

$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
[Net.ServicePointManager]::DefaultConnectionLimit = 16

$RootDir = Split-Path -Parent $PSScriptRoot
$RawDir = Join-Path $RootDir "data\raw"
$LargeThresholdBytes = 1GB

$Dirs = @(
    "data\raw\geo",
    "data\raw\mendeley_nk",
    "data\raw\zenodo_mmrf_atlas",
    "data\raw\gdc_commpass",
    "data\raw\gdc_commpass\star_counts_cd38",
    "data\raw\synapse_moffitt",
    "data\raw\biostudies_ifm",
    "data\raw\code_refs",
    "data\processed",
    "data\metadata",
    "results\qc",
    "results\features",
    "results\models",
    "results\figures"
)
foreach ($d in $Dirs) {
    $full = Join-Path $RootDir $d
    if (-not (Test-Path $full)) {
        New-Item -ItemType Directory -Force -Path $full | Out-Null
    }
}

function Fetch-TextHttp {
    param([string]$Url, [int]$Retries = 4)
    for ($attempt = 1; $attempt -le $Retries; $attempt++) {
        $resp = $null
        try {
            $req = [System.Net.HttpWebRequest]::Create($Url)
            $req.Method = "GET"
            $req.UserAgent = "CD38-MM-Research/1.0"
            $req.AllowAutoRedirect = $true
            $req.Timeout = 60000
            $req.ReadWriteTimeout = 60000
            $resp = $req.GetResponse()
            $sr = New-Object System.IO.StreamReader($resp.GetResponseStream(), [System.Text.Encoding]::UTF8)
            $txt = $sr.ReadToEnd()
            $sr.Close()
            $resp.Close()
            return $txt
        } catch {
            if ($resp) { try { $resp.Close() } catch {} }
            if ($attempt -eq $Retries) { throw }
            Start-Sleep -Seconds (3 * $attempt)
        }
    }
}

function Get-RemoteSizeHttp {
    param([string]$Url)
    $resp = $null
    try {
        $req = [System.Net.HttpWebRequest]::Create($Url)
        $req.Method = "HEAD"
        $req.UserAgent = "CD38-MM-Research/1.0"
        $req.AllowAutoRedirect = $true
        $req.Timeout = 30000
        $resp = $req.GetResponse()
        $len = $resp.ContentLength
        $resp.Close()
        if ($len -ge 0) { return [int64]$len }
    } catch {
        if ($resp) { try { $resp.Close() } catch {} }
        return $null
    }
    return $null
}

function Download-StreamResumable {
    param(
        [string]$Url,
        [string]$DestPath,
        [int64]$KnownSize = -1,
        [switch]$ForceAllowLarge,
        [int]$MaxRetries = 50,
        [switch]$Quiet
    )
    $parent = Split-Path -Parent $DestPath
    if (-not (Test-Path $parent)) {
        New-Item -ItemType Directory -Force -Path $parent | Out-Null
    }

    $remoteSize = if ($KnownSize -ge 0) { $KnownSize } else { Get-RemoteSizeHttp -Url $Url }
    $allow = $AllowLarge -or $ForceAllowLarge

    if ($null -ne $remoteSize -and $remoteSize -gt $LargeThresholdBytes -and -not $allow) {
        $gb = [math]::Round($remoteSize / 1GB, 2)
        if (-not $Quiet) { Write-Host "  [SKIP LARGE] $(Split-Path -Leaf $DestPath) ($gb GB) - pass -AllowLarge to download" }
        return $false
    }

    if ((Test-Path $DestPath) -and ($null -ne $remoteSize) -and ($remoteSize -gt 0)) {
        $localLen = (Get-Item $DestPath).Length
        if ($localLen -eq $remoteSize) {
            if (-not $Quiet) {
                $mb = [math]::Round($remoteSize / 1MB, 2)
                Write-Host "  [OK EXISTS] $(Split-Path -Leaf $DestPath) ($mb MB)"
            }
            return $true
        } elseif ($localLen -gt $remoteSize) {
            Remove-Item -Force $DestPath
        }
    }

    $sizeNote = if ($null -ne $remoteSize -and $remoteSize -ge 0) { "$([math]::Round($remoteSize / 1MB, 2)) MB" } else { "size unknown" }
    if (-not $Quiet) { Write-Host "  [DOWNLOAD] $(Split-Path -Leaf $DestPath) ($sizeNote) ..." }

    $buffer = New-Object byte[] (262144) # 256 KB buffer
    for ($attempt = 1; $attempt -le $MaxRetries; $attempt++) {
        $resp = $null
        $inStream = $null
        $outStream = $null
        try {
            $existing = if (Test-Path $DestPath) { (Get-Item $DestPath).Length } else { 0L }
            if ($null -ne $remoteSize -and $remoteSize -gt 0 -and $existing -eq $remoteSize) {
                if (-not $Quiet) { Write-Host "  [DONE] $DestPath ($([math]::Round($existing / 1MB, 2)) MB)" }
                return $true
            }

            $req = [System.Net.HttpWebRequest]::Create($Url)
            $req.Method = "GET"
            $req.UserAgent = "CD38-MM-Research/1.0"
            $req.AllowAutoRedirect = $true
            $req.Timeout = 120000
            $req.ReadWriteTimeout = 180000

            $useResume = $false
            if ($existing -gt 0 -and ($null -eq $remoteSize -or $existing -lt $remoteSize)) {
                $req.AddRange([int64]$existing)
                $useResume = $true
            }

            $resp = $req.GetResponse()
            $statusCode = [int]$resp.StatusCode
            $contentRange = $resp.Headers["Content-Range"]
            if ($useResume -and $statusCode -eq 206 -and $contentRange -match ("^bytes\s+" + $existing + "-")) {
                $fileMode = [System.IO.FileMode]::Append
            } else {
                if ($useResume) {
                    Write-Host "    [INFO] Server ignored Range (status=$statusCode, Content-Range='$contentRange'); restarting from byte 0"
                }
                $fileMode = [System.IO.FileMode]::Create
                $existing = 0L
            }

            if ($null -eq $remoteSize -and $resp.ContentLength -gt 0) {
                $remoteSize = $existing + $resp.ContentLength
            }

            $inStream = $resp.GetResponseStream()
            $outStream = New-Object System.IO.FileStream($DestPath, $fileMode, [System.IO.FileAccess]::Write, [System.IO.FileShare]::None)

            $totalRead = $existing
            $lastReportMb = [math]::Floor($totalRead / 50MB)
            while (($read = $inStream.Read($buffer, 0, $buffer.Length)) -gt 0) {
                $outStream.Write($buffer, 0, $read)
                $totalRead += $read
                if (-not $Quiet -and $remoteSize -gt 50MB) {
                    $curBlock = [math]::Floor($totalRead / 50MB)
                    if ($curBlock -gt $lastReportMb) {
                        $lastReportMb = $curBlock
                        $pct = [math]::Round($totalRead * 100.0 / $remoteSize, 1)
                        Write-Host "    ... $([math]::Round($totalRead / 1MB, 1)) / $([math]::Round($remoteSize / 1MB, 1)) MB ($pct%)"
                    }
                }
            }

            $outStream.Flush()
            $outStream.Close()
            $inStream.Close()
            $resp.Close()

            $finalLen = (Get-Item $DestPath).Length
            if ($null -ne $remoteSize -and $remoteSize -gt 0 -and $finalLen -lt $remoteSize) {
                throw "Incomplete transfer: $finalLen / $remoteSize bytes"
            }

            if (-not $Quiet) {
                Write-Host "  [DONE] $DestPath ($([math]::Round($finalLen / 1MB, 2)) MB)"
            }
            return $true
        } catch {
            if ($outStream) { try { $outStream.Close() } catch {} }
            if ($inStream) { try { $inStream.Close() } catch {} }
            if ($resp) { try { $resp.Close() } catch {} }
            $errMsg = $_.Exception.Message
            if ($errMsg -match '\(401\)|\(403\)|\(404\)') {
                Write-Host "  [SKIP AUTH/WAF] $(Split-Path -Leaf $DestPath): $errMsg (download manually in browser if public)"
                return $false
            }
            if ($attempt -eq $MaxRetries) {
                Write-Host "  [WARN] Failed after $MaxRetries attempts for $(Split-Path -Leaf $DestPath): $errMsg"
                return $false
            }
            $curMb = if (Test-Path $DestPath) { [math]::Round((Get-Item $DestPath).Length / 1MB, 1) } else { 0 }
            if (-not $Quiet) {
                Write-Host "    [RETRY $attempt/$MaxRetries] interrupted at $curMb MB ($errMsg); resuming in 3s..."
            }
            Start-Sleep -Seconds 3
        }
    }
    return $false
}

function Get-GeoPrefix {
    param([string]$Gse)
    $num = $Gse.Substring(3)
    if ($num.Length -le 3) { return "GSEnnn" }
    return "GSE$($num.Substring(0, $num.Length - 3))nnn"
}

function Download-GeoSeries {
    param([string]$Gse)
    Write-Host "`n=== GEO: $Gse ==="
    $prefix = Get-GeoPrefix -Gse $Gse
    $baseUrl = "https://ftp.ncbi.nlm.nih.gov/geo/series/$prefix/$Gse"
    $outDir = Join-Path $RawDir "geo\$Gse"

    # 1. Series Matrix
    $matrixUrl = "$baseUrl/matrix/"
    try {
        $html = Fetch-TextHttp -Url $matrixUrl
        $matches = [regex]::Matches($html, 'href="([^"]+\.txt\.gz)"')
        $files = $matches | ForEach-Object { $_.Groups[1].Value } | Sort-Object -Unique
        foreach ($f in $files) {
            [void](Download-StreamResumable -Url "$matrixUrl$f" -DestPath (Join-Path $outDir "matrix\$f") -ForceAllowLarge)
        }
    } catch {
        Write-Host "  [WARN] Matrix list failed for $Gse : $($_.Exception.Message)"
    }

    if ($MetadataOnly) { return }

    # 2. Supplementary files (small non-tar files before huge _RAW.tar)
    $supplUrl = "$baseUrl/suppl/"
    try {
        $html = Fetch-TextHttp -Url $supplUrl
        $matches = [regex]::Matches($html, 'href="([^"]+)"')
        $files = $matches | ForEach-Object { $_.Groups[1].Value } | Where-Object {
            -not $_.StartsWith("/") -and -not $_.StartsWith("?") -and -not $_.EndsWith("/") -and -not ($_ -match ":")
        } | Sort-Object -Unique
        Write-Host "  [INFO] Found $($files.Count) supplementary files under $supplUrl"
        $ordered = @($files | Where-Object { $_ -notmatch '_RAW\.tar$' }) + @($files | Where-Object { $_ -match '_RAW\.tar$' })
        foreach ($f in $ordered) {
            [void](Download-StreamResumable -Url "$supplUrl$f" -DestPath (Join-Path $outDir "suppl\$f"))
        }
    } catch {
        Write-Host "  [WARN] Suppl list failed for $Gse : $($_.Exception.Message)"
    }
}

function Download-BioStudies {
    param([string]$Acc)
    Write-Host "`n=== BioStudies: $Acc ==="
    $outDir = Join-Path $RawDir "biostudies_ifm\$Acc"
    if (-not (Test-Path $outDir)) { New-Item -ItemType Directory -Force -Path $outDir | Out-Null }

    try {
        $metaRaw = Fetch-TextHttp -Url "https://www.ebi.ac.uk/biostudies/api/v1/studies/$Acc"
        $metaPath = Join-Path $outDir "${Acc}_metadata.json"
        [System.IO.File]::WriteAllText($metaPath, $metaRaw, [System.Text.Encoding]::UTF8)
        $metaObj = $metaRaw | ConvertFrom-Json

        $infoObj = (Fetch-TextHttp -Url "https://www.ebi.ac.uk/biostudies/api/v1/studies/$Acc/info") | ConvertFrom-Json
        $httpsRoot = $infoObj.ftpLink.Replace("ftp://ftp.ebi.ac.uk", "https://ftp.ebi.ac.uk").TrimEnd("/") + "/Files/"

        $fileItems = @()
        if ($metaObj.section.files) {
            $fileItems = $metaObj.section.files | Sort-Object -Property size
        }
        Write-Host "  [INFO] Found $($fileItems.Count) files in $Acc (ordered smallest -> largest):"
        foreach ($fi in $fileItems) {
            $mb = [math]::Round($fi.size / 1MB, 2)
            Write-Host "    - $($fi.path) ($mb MB)"
        }
        if ($MetadataOnly) { return }
        foreach ($fi in $fileItems) {
            $rel = [string]$fi.path
            $encoded = ($rel -split "/" | ForEach-Object { [System.Uri]::EscapeDataString($_) }) -join "/"
            $fUrl = "$httpsRoot$encoded"
            $dest = Join-Path $outDir ("files\" + ($rel -replace "/", "\"))
            [void](Download-StreamResumable -Url $fUrl -DestPath $dest -KnownSize ([int64]$fi.size))
        }
    } catch {
        Write-Host "  [WARN] BioStudies failed for $Acc : $($_.Exception.Message)"
    }
}

function Download-GdcCommpassCd38Rna {
    Write-Host "`n=== GDC MMRF-COMMPASS: Open-Access STAR-Counts for 46 Anti-CD38 Exposed Patients ==="
    $clinCsv = Join-Path $RootDir "data\processed\commpass_gdc_cd38_summary.csv"
    $manifestCsv = Join-Path $RawDir "gdc_commpass\MMRF_COMMPASS_STAR_Counts_manifest.csv"
    if (-not (Test-Path $clinCsv) -or -not (Test-Path $manifestCsv)) {
        Write-Host "  [WARN] Missing manifest/clinical CSV."
        return
    }
    $clin = Import-Csv $clinCsv
    $manifest = Import-Csv $manifestCsv
    $cd38Ids = ($clin | Where-Object { $_.has_cd38_mab -eq "True" }).submitter_id
    $targets = $manifest | Where-Object { $cd38Ids -contains $_.submitter_id }
    $targets | Export-Csv -NoTypeInformation -Encoding UTF8 -Path (Join-Path $RawDir "gdc_commpass\MMRF_COMMPASS_CD38_STAR_Counts_manifest.csv")
    Write-Host "  [INFO] Downloading $($targets.Count) STAR-Counts TSV files for $(($targets.submitter_id | Sort-Object -Unique).Count) anti-CD38 MMRF patients..."

    $outDir = Join-Path $RawDir "gdc_commpass\star_counts_cd38"
    $i = 0
    $ok = 0
    foreach ($t in $targets) {
        $i++
        $dest = Join-Path $outDir "$($t.submitter_id)__$($t.sample_submitter_id)__$($t.file_name)"
        $url = "https://api.gdc.cancer.gov/data/$($t.file_id)"
        $size = [int64]$t.file_size
        if (Download-StreamResumable -Url $url -DestPath $dest -KnownSize $size -Quiet) {
            $ok++
        }
        if (($i % 10) -eq 0 -or $i -eq $targets.Count) {
            Write-Host "  [PROGRESS] $ok / $i completed (target $($targets.Count))"
        }
    }
    Write-Host "  [DONE] $ok / $($targets.Count) STAR-Counts files ready in $outDir"
}

function Download-GdcCommpassControlRna {
    Write-Host "`n=== GDC MMRF-COMMPASS: Open-Access STAR-Counts for 200 Matched Non-Dara Controls ==="
    $ctrlCsv = Join-Path $RawDir "gdc_commpass\MMRF_COMMPASS_CONTROL_200_manifest.csv"
    if (-not (Test-Path $ctrlCsv)) {
        Write-Host "  [WARN] Missing $ctrlCsv; run scripts/05_select_commpass_controls.R first."
        return
    }
    $targets = Import-Csv $ctrlCsv
    $outDir = Join-Path $RawDir "gdc_commpass\star_counts_control"
    if (-not (Test-Path $outDir)) { New-Item -ItemType Directory -Force -Path $outDir | Out-Null }
    Write-Host "  [INFO] Downloading $($targets.Count) STAR-Counts TSV files for matched Non-Dara MMRF controls..."
    $i = 0
    $ok = 0
    foreach ($t in $targets) {
        $i++
        $dest = Join-Path $outDir "$($t.submitter_id)__$($t.sample_submitter_id)__$($t.file_name)"
        $url = "https://api.gdc.cancer.gov/data/$($t.file_id)"
        $size = [int64]$t.file_size
        if (Download-StreamResumable -Url $url -DestPath $dest -KnownSize $size -Quiet) {
            $ok++
        }
        if (($i % 20) -eq 0 -or $i -eq $targets.Count) {
            Write-Host "  [PROGRESS] $ok / $i completed (target $($targets.Count))"
        }
    }
    Write-Host "  [DONE] $ok / $($targets.Count) control STAR-Counts files ready in $outDir"
}

function Download-MendeleyNK {
    Write-Host "`n=== Mendeley Data: 10.17632/vgcn99jrdh.1 (Korst/Tahri Blood 2025 NK scRNA-seq) ==="
    $outDir = Join-Path $RawDir "mendeley_nk"
    try {
        $rawFiles = Fetch-TextHttp -Url "https://data.mendeley.com/public-api/datasets/vgcn99jrdh/files?folder_id=root&version=1"
        $metaPath = Join-Path $outDir "mendeley_vgcn99jrdh_v1_files_root.json"
        [System.IO.File]::WriteAllText($metaPath, $rawFiles, [System.Text.Encoding]::UTF8)
        $files = $rawFiles | ConvertFrom-Json
        Write-Host "  [INFO] Mendeley root files count: $($files.Count)"
        foreach ($f in $files) {
            $mb = [math]::Round($f.size / 1MB, 2)
            Write-Host "    - $($f.filename) ($mb MB)"
            if (-not $MetadataOnly -and $f.content_details -and $f.content_details.download_url) {
                [void](Download-StreamResumable -Url $f.content_details.download_url -DestPath (Join-Path $outDir $f.filename) -KnownSize ([int64]$f.size))
            }
        }
    } catch {
        Write-Host "  [WARN] Mendeley public API failed: $($_.Exception.Message)"
        Write-Host "  [INFO] Browser download link: https://data.mendeley.com/datasets/vgcn99jrdh/1"
    }
}

function Check-ZenodoMMRF {
    Write-Host "`n=== Zenodo Concept 11150168 Latest Version Check (MMRF Immune Atlas) ==="
    $outDir = Join-Path $RawDir "zenodo_mmrf_atlas"
    try {
        $raw = Fetch-TextHttp -Url "https://zenodo.org/api/records/11150168/versions/latest"
        $metaPath = Join-Path $outDir "zenodo_latest_metadata.json"
        [System.IO.File]::WriteAllText($metaPath, $raw, [System.Text.Encoding]::UTF8)
        $obj = $raw | ConvertFrom-Json
        Write-Host "  [INFO] Latest Record ID: $($obj.id) | DOI: $($obj.doi) | Access: $($obj.metadata.access_right) | Files visible: $($obj.files.Count)"
        foreach ($f in $obj.files) {
            $gb = [math]::Round($f.size / 1GB, 2)
            Write-Host "    - $($f.key) ($gb GB)"
            if (-not $MetadataOnly) {
                [void](Download-StreamResumable -Url $f.links.self -DestPath (Join-Path $outDir $f.key) -KnownSize ([int64]$f.size))
            }
        }
        if ($obj.metadata.access_right -eq "restricted") {
            Write-Host "  [ACTION NEEDED] Zenodo MMRF Immune Atlas .rds files are marked 'restricted'; request access at https://zenodo.org/records/$($obj.id)"
        }
    } catch {
        Write-Host "  [WARN] Zenodo latest check failed: $($_.Exception.Message)"
    }
}

function Download-CodeRefs {
    Write-Host "`n=== Companion GitHub Reference Repositories ==="
    $outDir = Join-Path $RawDir "code_refs"
    [void](Download-StreamResumable -Url "https://github.com/Chengwenwen1/MM-France/archive/refs/heads/main.zip" -DestPath (Join-Path $outDir "Chengwenwen1_MM-France_main.zip") -ForceAllowLarge)
    [void](Download-StreamResumable -Url "https://github.com/MyelomaRotterdam/Tahri-et-al.2025/archive/refs/heads/main.zip" -DestPath (Join-Path $outDir "MyelomaRotterdam_Tahri2025_main.zip") -ForceAllowLarge)
}

$FlatDatasets = $Datasets | ForEach-Object { $_ -split "," } | ForEach-Object { $_.Trim() } | Where-Object { $_ -ne "" }
foreach ($ds in $FlatDatasets) {
    $u = $ds.ToUpper()
    if ($u.StartsWith("GSE")) {
        Download-GeoSeries -Gse $u
    } elseif ($u.StartsWith("S-BSST")) {
        Download-BioStudies -Acc $u
    } elseif ($u -eq "GDC_COMMPASS_CD38_RNA") {
        Download-GdcCommpassCd38Rna
    } elseif ($u -eq "GDC_COMMPASS_CONTROL_RNA") {
        Download-GdcCommpassControlRna
    } elseif ($u -eq "MENDELEY_NK") {
        Download-MendeleyNK
    } elseif ($u -eq "ZENODO_MMRF_ATLAS") {
        Check-ZenodoMMRF
    } elseif ($u -eq "CODE_REFS") {
        Download-CodeRefs
    } else {
        Write-Host "[WARN] Unknown dataset key: $ds"
    }
}

Write-Host "`nAll requested tasks finished."
