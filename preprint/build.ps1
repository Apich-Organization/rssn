$ErrorActionPreference = "Stop"
Push-Location $PSScriptRoot
try {
    xelatex -interaction=nonstopmode -halt-on-error main.tex
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    bibtex main
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    xelatex -interaction=nonstopmode -halt-on-error main.tex
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    xelatex -interaction=nonstopmode -halt-on-error main.tex
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    Write-Host "Build succeeded: $(Join-Path $PSScriptRoot 'main.pdf')"
} finally {
    Pop-Location
}
