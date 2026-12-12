param(
    [Parameter(Mandatory = $true)]
    [string]$InventoryDir,

    [Parameter(Mandatory = $true)]
    [string]$OutDir
)

$ErrorActionPreference = "Stop"
New-Item -ItemType Directory -Path $OutDir -Force | Out-Null

function New-SelectionRow {
    param(
        [object]$Sample,
        [string]$Diagnosis,
        [string]$Site,
        [string]$Role,
        [bool]$Included,
        [string]$Reason,
        [string]$Rule
    )

    [pscustomobject]@{
        accession = $Sample.accession
        gsm = $Sample.gsm
        patient_id = $Sample.patient_id
        title = $Sample.title
        diagnosis_raw = $Sample.diagnosis
        diagnosis = $Diagnosis
        tissue = $Sample.tissue
        site = $Site
        inflammation = $Sample.inflammation
        analysis_role = $Role
        included = $Included
        exclusion_reason = $Reason
        selection_rule = $Rule
    }
}

function Read-Inventory {
    param([string]$Accession)

    $path = Join-Path $InventoryDir "geo_sample_inventory_${Accession}.tsv"
    if (-not (Test-Path -LiteralPath $path)) {
        return @()
    }
    return @(Import-Csv -LiteralPath $path -Delimiter "`t")
}

$selected = New-Object System.Collections.Generic.List[object]

# GSE75214: retain UC colon and colon controls. Colon controls are the
# primary tissue-matched set; ileal controls are retained only as sensitivity.
$rows = Read-Inventory "GSE75214"
foreach ($row in $rows) {
    $diagnosis = if ($row.diagnosis -match "ulcerative") { "UC" }
        elseif ($row.diagnosis -match "control") { "Control" }
        else { "Other" }
    $tissue = ([string]$row.tissue).ToLowerInvariant()
    $site = if ($tissue -match "colon") { "Colon" }
        elseif ($tissue -match "ileum") { "Ileum" }
        else { "" }
    $included = $diagnosis -in @("UC", "Control") -and $site -eq "Colon"
    $role = if ($diagnosis -eq "UC") { "discovery" }
        elseif ($diagnosis -eq "Control" -and $site -eq "Colon") { "discovery" }
        elseif ($diagnosis -eq "Control" -and $site -eq "Ileum") { "sensitivity_control_ileum" }
        else { "excluded" }
    $reason = if (-not $included -and $diagnosis -eq "Control" -and $site -eq "Ileum") {
        "Ileal control excluded from primary colon-only analysis; retained as sensitivity candidate"
    }
    elseif (-not $included) {
        "Not UC or colon control"
    }
    else { "" }
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site $site `
        -Role $role -Included $included -Reason $reason `
        -Rule "UC colon included; colon controls primary; ileal controls sensitivity only"))
}

# GSE87466: one sample per listed participant; all rows are colon.
$rows = Read-Inventory "GSE87466"
foreach ($row in $rows) {
    $diagnosis = if ($row.diagnosis -match "Ulcerative") { "UC" }
        elseif ($row.diagnosis -match "Normal") { "Control" }
        else { "Other" }
    $included = $diagnosis -in @("UC", "Control")
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site "Colon" `
        -Role $(if ($included) { "discovery" } else { "excluded" }) `
        -Included $included -Reason $(if ($included) { "" } else { "Diagnosis not UC or normal control" }) `
        -Rule "All colon UC and normal controls included"))
}

# GSE38713: active involved UC and controls form the UC-control comparison.
# Remission and active non-involved samples are retained for tissue-state work.
$rows = Read-Inventory "GSE38713"
foreach ($row in $rows) {
    $diagnosis = if ($row.diagnosis -match "UC") { "UC" }
        elseif ($row.diagnosis -match "Control") { "Control" }
        else { "Other" }
    $state = [string]$row.inflammation
    $isDiscovery = $diagnosis -eq "Control" -or
        ($diagnosis -eq "UC" -and $state -eq "active_involved")
    $isTissueState = $diagnosis -eq "UC" -and $state -in @(
        "active_involved",
        "active_non_involved",
        "remission"
    )
    $role = if ($isDiscovery) { "discovery" }
        elseif ($isTissueState) { "tissue_state" }
        else { "excluded" }
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site "Colon" `
        -Role $role -Included $isDiscovery `
        -Reason $(if ($isDiscovery) { "" } else { "Eligible for tissue-state analysis but not the primary UC-control contrast" }) `
        -Rule "Active-involved UC and controls in discovery; all mucosal states retained for tissue-state analysis"))
}

# GSE179285: colon-only, one sample per participant. UC prefers inflamed;
# controls must have a sigmoid sample.
$rows = Read-Inventory "GSE179285"
$ucPatients = $rows |
    Where-Object { $_.diagnosis -eq "Ulcerative colitis" -and $_.tissue -eq "Colon" } |
    Group-Object patient_id
foreach ($group in $ucPatients) {
    $chosen = $group.Group |
        Sort-Object @{Expression = { if ($_.inflammation -eq "Inflamed") { 0 } else { 1 } }},
                    @{Expression = { $_.title }} |
        Select-Object -First 1
    foreach ($row in $group.Group) {
        $isChosen = $row.gsm -eq $chosen.gsm
        $selected.Add((New-SelectionRow -Sample $row -Diagnosis "UC" -Site "Sigmoid" `
            -Role $(if ($isChosen) { "external_validation" } else { "excluded" }) `
            -Included $isChosen `
            -Reason $(if ($isChosen) { "" } else { "Repeated sample for participant; inflamed sample preferred" }) `
            -Rule "One colon sample per UC participant; inflamed preferred"))
    }
}
$controlPatients = $rows |
    Where-Object { $_.diagnosis -eq "Healthy control" -and $_.tissue -eq "Colon" } |
    Group-Object patient_id
foreach ($group in $controlPatients) {
    $chosen = $group.Group |
        Where-Object { $_.title -match "sigmoid" } |
        Sort-Object title |
        Select-Object -First 1
    if ($null -eq $chosen) {
        $chosen = $group.Group | Sort-Object title | Select-Object -First 1
    }
    foreach ($row in $group.Group) {
        $isChosen = $row.gsm -eq $chosen.gsm
        $reason = if ($isChosen) { "" }
            elseif ($group.Group.title -match "sigmoid") {
                "Repeated control sample for participant; sigmoid sample preferred"
            }
            else {
                "Repeated control sample for participant; no sigmoid sample available, deterministic first colon sample used"
            }
        $selected.Add((New-SelectionRow -Sample $row -Diagnosis "Control" -Site "Sigmoid" `
            -Role $(if ($isChosen) { "external_validation" } else { "excluded" }) `
            -Included $isChosen -Reason $reason `
            -Rule "One control sample per participant; sigmoid preferred, other colon site used when sigmoid unavailable"))
    }
}
foreach ($row in ($rows | Where-Object { $_.diagnosis -notin @("Ulcerative colitis", "Healthy control") -or $_.tissue -ne "Colon" })) {
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis "Other" -Site $row.tissue `
        -Role "excluded" -Included $false -Reason "Not UC/healthy control or not colon" `
        -Rule "Colon-only, diagnosis-specific analysis"))
}

# GSE193677: exclude ileum; one colon-region sample per registry identifier.
$rows = Read-Inventory "GSE193677"
$sitePriority = @{
    "Rectum" = 1
    "Sigmoid" = 2
    "LeftColon" = 3
    "Transverse" = 4
    "RightColon" = 5
    "Cecum" = 6
}
$candidateRows = $rows | Where-Object {
    $_.diagnosis -in @("UC", "Control") -and $sitePriority.ContainsKey([string]$_.tissue)
}
foreach ($group in ($candidateRows | Group-Object diagnosis,patient_id)) {
    $chosen = $group.Group |
        Sort-Object @{Expression = { $sitePriority[[string]$_.tissue] }}, title |
        Select-Object -First 1
    foreach ($row in $group.Group) {
        $isChosen = $row.gsm -eq $chosen.gsm
        $diagnosis = [string]$row.diagnosis
        $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site $row.tissue `
            -Role $(if ($isChosen) { "external_validation" } else { "excluded" }) `
            -Included $isChosen `
            -Reason $(if ($isChosen) { "" } else { "Repeated colon-region sample for registry identifier; rectum-to-cecum priority applied" }) `
            -Rule "One colon-region sample per registry identifier; ileum excluded"))
    }
}
foreach ($row in ($rows | Where-Object { $_ -notin $candidateRows })) {
    $diagnosis = [string]$row.diagnosis
    $reason = if ($diagnosis -notin @("UC", "Control")) { "Diagnosis not UC or control" }
        else { "Ileum or unrecognized colon site excluded" }
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site $row.tissue `
        -Role "excluded" -Included $false -Reason $reason `
        -Rule "Colon-only, one sample per registry identifier"))
}

# GSE125527: rectum scRNA only. PBMC, ileum, BCR, and TCR modalities excluded.
$rows = Read-Inventory "GSE125527"
foreach ($row in $rows) {
    $included = $row.tissue -eq "rectum" -and $row.title -match "scRNA"
    $reason = if ($included) { "" }
        elseif ($row.tissue -eq "PBMC") { "PBMC excluded from tissue analysis" }
        elseif ($row.tissue -eq "ileum") { "Ileal sample excluded" }
        elseif ($row.title -match "BCR|TCR") { "Non-scRNA immune-repertoire modality excluded" }
        else { "Not eligible rectum scRNA sample" }
    $diagnosis = if ($row.diagnosis -eq "UC") { "UC" }
        elseif ($row.diagnosis -match "control") { "Control" }
        else { $row.diagnosis }
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site $row.tissue `
        -Role $(if ($included) { "single_cell_immune" } else { "excluded" }) `
        -Included $included -Reason $reason `
        -Rule "Rectum scRNA only; one library per participant and modality"))
}

# GSE16879: baseline colon UC and colon controls only.
$rows = Read-Inventory "GSE16879"
foreach ($row in $rows) {
    $diagnosis = if ($row.diagnosis -eq "UC") { "UC" }
        elseif ($row.diagnosis -eq "Control") { "Control" }
        else { $row.diagnosis }
    $isBaselineUc = $diagnosis -eq "UC" -and $row.tissue -eq "Colon" -and
        $row.title -match "beforeT"
    $isColonControl = $diagnosis -eq "Control" -and $row.tissue -eq "Colon"
    $included = $isBaselineUc -or $isColonControl
    $reason = if ($included) { "" }
        elseif ($row.tissue -eq "Ileum") { "Ileal sample excluded" }
        elseif ($diagnosis -eq "CD") { "Crohn's disease excluded" }
        elseif ($diagnosis -eq "UC") { "Post-treatment or non-baseline UC sample excluded" }
        else { "Not baseline colon UC or colon control" }
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site $row.tissue `
        -Role $(if ($included) { "external_validation" } else { "excluded" }) `
        -Included $included -Reason $reason `
        -Rule "Baseline colon UC and colon controls only"))
}

# GSE116222: all nine epithelial libraries are eligible.
$rows = Read-Inventory "GSE116222"
foreach ($row in $rows) {
    $diagnosis = if ($row.diagnosis -match "healthy") { "Healthy" }
        elseif ($row.diagnosis -match "ulcerative") { "UC" }
        else { $row.diagnosis }
    $selected.Add((New-SelectionRow -Sample $row -Diagnosis $diagnosis -Site $row.tissue `
        -Role "single_cell_epithelial" -Included $true -Reason "" `
        -Rule "All healthy, non-inflamed UC, and inflamed UC epithelial libraries included"))
}

$selectedPath = Join-Path $OutDir "sample_selection_long.tsv"
$selected | Export-Csv -LiteralPath $selectedPath -Delimiter "`t" -NoTypeInformation -Encoding UTF8

$includedPath = Join-Path $OutDir "sample_selection_included.tsv"
$selected | Where-Object { $_.included -eq $true } |
    Export-Csv -LiteralPath $includedPath -Delimiter "`t" -NoTypeInformation -Encoding UTF8

$summary = $selected |
    Group-Object accession,analysis_role,diagnosis,included |
    ForEach-Object {
        [pscustomobject]@{
            accession = $_.Group[0].accession
            analysis_role = $_.Group[0].analysis_role
            diagnosis = $_.Group[0].diagnosis
            included = $_.Group[0].included
            samples = $_.Count
            participants = @(
                $_.Group |
                    Where-Object { $_.patient_id } |
                    Select-Object -ExpandProperty patient_id -Unique
            ).Count
        }
    }
$summaryPath = Join-Path $OutDir "sample_selection_summary.tsv"
$summary | Export-Csv -LiteralPath $summaryPath -Delimiter "`t" -NoTypeInformation -Encoding UTF8

$summary | Sort-Object accession,analysis_role,diagnosis |
    Format-Table -AutoSize
Write-Output "Wrote: $selectedPath"
Write-Output "Wrote: $includedPath"
Write-Output "Wrote: $summaryPath"
