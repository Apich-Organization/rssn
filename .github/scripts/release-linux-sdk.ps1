$entry = "$PSScriptRoot/release-linux-sdk.py"
$ErrorActionPreference = 'Stop'
if (Get-Command py -ErrorAction SilentlyContinue) {
    & py -3 $entry @args
} elseif (Get-Command python -ErrorAction SilentlyContinue) {
    & python $entry @args
} else {
    & python3 $entry @args
}
exit $LASTEXITCODE
