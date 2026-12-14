# Rebuild the portable LaTeX report using installed MiKTeX (or a PATH TeX).
$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath $PSScriptRoot
try {
    $reportStem = 'Wiener_Hunt_TP1_TP2_Report'
    New-Item -ItemType Directory -Force -Path 'build' | Out-Null
    $pdfLatexCommand = (Get-Command pdflatex -ErrorAction Stop).Source
    $bibTexCommand = (Get-Command bibtex -ErrorAction Stop).Source
    & $pdfLatexCommand -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build "$reportStem.tex"
    if ($LASTEXITCODE -ne 0) { throw 'First LaTeX pass failed.' }
    & $bibTexCommand "build/$reportStem"
    if ($LASTEXITCODE -ne 0) { throw 'BibTeX failed.' }
    foreach ($reportPass in 1..2) {
        & $pdfLatexCommand -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build "$reportStem.tex"
        if ($LASTEXITCODE -ne 0) { throw "LaTeX pass $reportPass failed." }
    }
    Copy-Item -LiteralPath "build/$reportStem.pdf" -Destination "$reportStem.pdf" -Force
    Write-Output "Built $reportStem.pdf"
}
finally { Pop-Location }
