param(
    [Parameter(Mandatory = $true)]
    [ValidateNotNullOrEmpty()]
    [string]$Profile,

    [Parameter(Mandatory = $true)]
    [ValidateNotNullOrEmpty()]
    [string]$Tool,

    [string]$OutputFile = $env:GITHUB_OUTPUT
)

$ErrorActionPreference = "Stop"
$repositoryRoot = $env:GITHUB_WORKSPACE
if ([string]::IsNullOrWhiteSpace($repositoryRoot)) {
    $repositoryRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
}
$configPath = Join-Path $repositoryRoot ".github/toolchain-versions.json"
if (-not (Test-Path -LiteralPath $configPath -PathType Leaf)) {
    throw "Toolchain version configuration was not found: $configPath"
}

$config = Get-Content -LiteralPath $configPath -Raw | ConvertFrom-Json
$profileProperty = $config.PSObject.Properties[$Profile]
if ($null -eq $profileProperty) {
    throw "Toolchain profile '$Profile' is missing from $configPath"
}

$toolProperty = $profileProperty.Value.PSObject.Properties[$Tool]
if ($null -eq $toolProperty -or [string]::IsNullOrWhiteSpace([string]$toolProperty.Value)) {
    throw "Tool '$Tool' is not configured for profile '$Profile' in $configPath"
}

$version = [string]$toolProperty.Value
if (-not [string]::IsNullOrWhiteSpace($OutputFile)) {
    "version=$version" | Out-File -FilePath $OutputFile -Encoding utf8 -Append
}
Write-Output $version
