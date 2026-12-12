param(
    [Parameter(Mandatory = $true)]
    [string]$GeoDir,

    [Parameter(Mandatory = $true)]
    [string]$OutDir,

    [string[]]$Accessions = @(
        "GSE75214",
        "GSE87466",
        "GSE38713",
        "GSE193677",
        "GSE179285",
        "GSE16879",
        "GSE125527",
        "GSE116222"
    )
)

$ErrorActionPreference = "Stop"
Add-Type -AssemblyName Microsoft.VisualBasic

function Read-GzipLinesBestEffort {
    param([string]$Path)

    $fs = [System.IO.File]::OpenRead((Resolve-Path -LiteralPath $Path))
    $gz = New-Object System.IO.Compression.GZipStream(
        $fs,
        [System.IO.Compression.CompressionMode]::Decompress
    )
    $reader = New-Object System.IO.StreamReader($gz)
    $lines = New-Object System.Collections.Generic.List[string]
    $readError = $null

    try {
        while (($line = $reader.ReadLine()) -ne $null) {
            $lines.Add($line)
        }
    }
    catch {
        $readError = $_.Exception.Message
    }
    finally {
        $reader.Dispose()
        $gz.Dispose()
        $fs.Dispose()
    }

    [pscustomobject]@{
        Lines = $lines
        ReadError = $readError
    }
}

function Split-TabFields {
    param([string]$Line)

    $stringReader = New-Object System.IO.StringReader($Line)
    $parser = New-Object Microsoft.VisualBasic.FileIO.TextFieldParser($stringReader)
    $parser.TextFieldType = [Microsoft.VisualBasic.FileIO.FieldType]::Delimited
    $parser.SetDelimiters("`t")
    $parser.HasFieldsEnclosedInQuotes = $true
    $parser.TrimWhiteSpace = $false
    try {
        return @($parser.ReadFields())
    }
    finally {
        $parser.Dispose()
        $stringReader.Dispose()
    }
}

function Convert-MetadataRows {
    param(
        [string]$Accession,
        [object[]]$Rows
    )

    $accessionRow = $Rows | Where-Object { $_.Label -eq "!Sample_geo_accession" } | Select-Object -First 1
    if ($null -eq $accessionRow) {
        return @()
    }

    $sampleCount = $accessionRow.Values.Count
    $samples = for ($i = 0; $i -lt $sampleCount; $i++) {
        [ordered]@{
            accession = $Accession
            gsm = $accessionRow.Values[$i]
            title = ""
            source_name = ""
            organism = ""
            platform = ""
            patient_id = ""
            diagnosis = ""
            tissue = ""
            inflammation = ""
            subject_status = ""
            metadata_json = ""
        }
    }

    $rawMetadata = for ($i = 0; $i -lt $sampleCount; $i++) {
        @{}
    }
    $characteristicIndex = 0

    foreach ($row in $Rows) {
        if ($row.Values.Count -ne $sampleCount) {
            continue
        }

        $label = $row.Label
        if ($label -eq "!Sample_title") {
            for ($i = 0; $i -lt $sampleCount; $i++) { $samples[$i].title = $row.Values[$i] }
        }
        elseif ($label -eq "!Sample_source_name_ch1") {
            for ($i = 0; $i -lt $sampleCount; $i++) { $samples[$i].source_name = $row.Values[$i] }
        }
        elseif ($label -eq "!Sample_organism_ch1") {
            for ($i = 0; $i -lt $sampleCount; $i++) { $samples[$i].organism = $row.Values[$i] }
        }
        elseif ($label -eq "!Sample_platform_id") {
            for ($i = 0; $i -lt $sampleCount; $i++) { $samples[$i].platform = $row.Values[$i] }
        }
        elseif ($label -eq "!Sample_characteristics_ch1") {
            $characteristicIndex++
            for ($i = 0; $i -lt $sampleCount; $i++) {
                $entry = $row.Values[$i]
                $rawMetadata[$i]["characteristic_$characteristicIndex"] = $entry
                if ($entry -match "^([^:]+):\s*(.*)$") {
                    $key = $Matches[1].Trim()
                    $value = $Matches[2].Trim()
                    $rawMetadata[$i][$key] = $value
                    switch -Regex ($key) {
                        "^(diagnosis|disease|disease status|subject status|ibd_disease)$" {
                            $samples[$i].diagnosis = $value
                        }
                        "^(tissue|tissue source|regionre)$" {
                            $samples[$i].tissue = $value
                        }
                        "^(inflammation|inflammation status|disease state|typere)$" {
                            $samples[$i].inflammation = $value
                        }
                        "^(subject #|subject id|participant id|patient id)$" {
                            $samples[$i].patient_id = $value
                        }
                    }
                }
            }
        }
        else {
            $rawMetadataKey = $label.TrimStart("!")
            for ($i = 0; $i -lt $sampleCount; $i++) {
                $rawMetadata[$i][$rawMetadataKey] = $row.Values[$i]
            }
        }
    }

    for ($i = 0; $i -lt $sampleCount; $i++) {
        $sample = $samples[$i]
        $description = [string]$rawMetadata[$i]["Sample_description"]
        if ([string]::IsNullOrWhiteSpace($sample.diagnosis) -and $description) {
            if ($description -match "non-inflammatory control") {
                $sample.diagnosis = "Control"
            }
            elseif ($description -match "UC patient|UC active patient") {
                $sample.diagnosis = "UC"
            }
        }
        if ([string]::IsNullOrWhiteSpace($sample.inflammation) -and $description) {
            if ($description -match "non-involved area UC active patient") {
                $sample.inflammation = "active_non_involved"
            }
            elseif ($description -match "involved area UC active patient") {
                $sample.inflammation = "active_involved"
            }
            elseif ($description -match "UC patient in remission") {
                $sample.inflammation = "remission"
            }
        }
        if ([string]::IsNullOrWhiteSpace($sample.diagnosis)) {
            $sample.diagnosis = $rawMetadata[$i]["subject status"]
        }
        if ([string]::IsNullOrWhiteSpace($sample.subject_status)) {
            $sample.subject_status = [string]$rawMetadata[$i]["subject status"]
        }
        if ([string]::IsNullOrWhiteSpace($sample.patient_id)) {
            switch ($Accession) {
                "GSE179285" {
                    if ($sample.title -match "^([^_]+)_") { $sample.patient_id = $Matches[1] }
                }
                "GSE193677" {
                    if ($sample.title -match "^MSCCR_reGRID_(\d+)_Biopsy_\d+") {
                        $sample.patient_id = $Matches[1]
                    }
                }
                "GSE116222" {
                    if ($sample.title -match "^([A-Za-z]+\d+)_") { $sample.patient_id = $Matches[1] }
                }
            }
        }
        $sample.metadata_json = ($rawMetadata[$i] | ConvertTo-Json -Compress -Depth 3)
        [pscustomobject]$sample
    }
}

function Parse-SeriesMatrix {
    param(
        [string]$Path,
        [string]$Accession
    )

    $result = Read-GzipLinesBestEffort -Path $Path
    $rows = foreach ($line in $result.Lines) {
        if (-not $line.StartsWith("!")) { continue }
        $fields = @(Split-TabFields -Line $line)
        if ($fields.Count -lt 2) { continue }
        [pscustomobject]@{
            Label = $fields[0]
            Values = @($fields[1..($fields.Count - 1)])
        }
    }
    [pscustomobject]@{
        Samples = @(Convert-MetadataRows -Accession $Accession -Rows @($rows))
        LinesRead = $result.Lines.Count
        ReadError = $result.ReadError
    }
}

function Parse-FamilySoft {
    param(
        [string]$Path,
        [string]$Accession
    )

    $result = Read-GzipLinesBestEffort -Path $Path
    $samples = New-Object System.Collections.Generic.List[object]
    $current = $null
    $metadata = $null

    foreach ($line in $result.Lines) {
        if ($line -match "^\^SAMPLE\s*=\s*(GSM\d+)") {
            if ($null -ne $current) {
                $current.metadata_json = ($metadata | ConvertTo-Json -Compress -Depth 3)
                $samples.Add([pscustomobject]$current)
            }
            $current = [ordered]@{
                accession = $Accession
                gsm = $Matches[1]
                title = ""
                source_name = ""
                organism = ""
                platform = ""
                patient_id = ""
                diagnosis = ""
                tissue = ""
                inflammation = ""
                subject_status = ""
                metadata_json = ""
            }
            $metadata = @{}
            continue
        }
        if ($null -eq $current) { continue }

        if ($line -match "^!Sample_title\s*=\s*(.*)$") { $current.title = $Matches[1].Trim() }
        elseif ($line -match "^!Sample_source_name_ch1\s*=\s*(.*)$") { $current.source_name = $Matches[1].Trim() }
        elseif ($line -match "^!Sample_organism_ch1\s*=\s*(.*)$") { $current.organism = $Matches[1].Trim() }
        elseif ($line -match "^!Sample_platform_id\s*=\s*(.*)$") { $current.platform = $Matches[1].Trim() }
        elseif ($line -match "^!Sample_characteristics_ch1\s*=\s*(.*)$") {
            $entry = $Matches[1].Trim()
            if ($entry -match "^([^:]+):\s*(.*)$") {
                $key = $Matches[1].Trim()
                $value = $Matches[2].Trim()
                $metadata[$key] = $value
                switch -Regex ($key) {
                    "^(diagnosis|disease|disease status|subject status|ibd_disease)$" {
                        $current.diagnosis = $value
                    }
                    "^(tissue|regionre)$" {
                        $current.tissue = $value
                    }
                    "^(inflammation|inflammation status|disease state|typere)$" {
                        $current.inflammation = $value
                    }
                    "^(subject #|subject id|participant id|patient id)$" {
                        $current.patient_id = $value
                    }
                }
            }
        }
    }

    if ($null -ne $current) {
        $current.metadata_json = ($metadata | ConvertTo-Json -Compress -Depth 3)
        $samples.Add([pscustomobject]$current)
    }

    [pscustomobject]@{
        Samples = $samples.ToArray()
        LinesRead = $result.Lines.Count
        ReadError = $result.ReadError
    }
}

function Infer-PatientId {
    param([pscustomobject]$Sample)

    if (-not [string]::IsNullOrWhiteSpace($Sample.patient_id)) {
        return $Sample.patient_id
    }
    switch ($Sample.accession) {
        "GSE179285" {
            if ($Sample.title -match "^([^_]+)_") { return $Matches[1] }
        }
        "GSE193677" {
            if ($Sample.title -match "^MSCCR_reGRID_(\d+)_Biopsy_\d+") {
                return $Matches[1]
            }
        }
        "GSE116222" {
            if ($Sample.title -match "^([A-Za-z]+\d+)_") { return $Matches[1] }
        }
    }
    return $Sample.gsm
}

New-Item -ItemType Directory -Path $OutDir -Force | Out-Null
$audit = New-Object System.Collections.Generic.List[object]

foreach ($accession in $Accessions) {
    $familyPath = Join-Path $GeoDir "soft\\${accession}_family.soft.gz"
    $matrixCandidates = @(
        (Join-Path $GeoDir "matrix\\${accession}_series_matrix.head.gz"),
        (Join-Path $GeoDir "matrix\\${accession}_series_matrix.txt.gz")
    )

    $parsed = $null
    $source = $null
    if (Test-Path -LiteralPath $familyPath) {
        $parsed = Parse-FamilySoft -Path $familyPath -Accession $accession
        $source = Split-Path -Leaf $familyPath
    }
    elseif (($matrixCandidates | Where-Object { Test-Path -LiteralPath $_ }).Count -gt 0) {
        $matrixPath = $matrixCandidates | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1
        $parsed = Parse-SeriesMatrix -Path $matrixPath -Accession $accession
        $source = Split-Path -Leaf $matrixPath
    }
    else {
        $audit.Add([pscustomobject]@{
            accession = $accession
            source_file = ""
            samples = 0
            participants = 0
            lines_read = 0
            read_error = "No SOFT or series-matrix file found"
        })
        continue
    }

    if ($parsed.Samples.Count -eq 0) {
        $fallbackMatrix = $matrixCandidates |
            Where-Object { Test-Path -LiteralPath $_ } |
            Select-Object -First 1
        if ($null -ne $fallbackMatrix) {
            $parsed = Parse-SeriesMatrix -Path $fallbackMatrix -Accession $accession
            $source = Split-Path -Leaf $fallbackMatrix
        }
    }

    $samples = @($parsed.Samples)
    foreach ($sample in $samples) {
        $sample.patient_id = Infer-PatientId -Sample $sample
    }

    if ($samples.Count -gt 0) {
        $outPath = Join-Path $OutDir "geo_sample_inventory_${accession}.tsv"
        $samples | Export-Csv -Path $outPath -Delimiter "`t" -NoTypeInformation -Encoding UTF8
    }

    $audit.Add([pscustomobject]@{
        accession = $accession
        source_file = $source
        samples = $samples.Count
        participants = @($samples | Where-Object { $_.patient_id } | Select-Object -ExpandProperty patient_id -Unique).Count
        lines_read = $parsed.LinesRead
        read_error = [string]$parsed.ReadError
    })
}

$auditPath = Join-Path $OutDir "geo_inventory_audit.tsv"
$audit | Export-Csv -Path $auditPath -Delimiter "`t" -NoTypeInformation -Encoding UTF8
$audit | Format-Table -AutoSize
Write-Output "Wrote inventory audit: $auditPath"
