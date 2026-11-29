param([switch]$SkipMatlab)
$ErrorActionPreference='Stop'
$replayRoot=$PSScriptRoot
$replaySavedTexInputs=$env:TEXINPUTS
Push-Location -LiteralPath $replayRoot
try {
    if(-not $SkipMatlab){
        $replayMatlabPath=$replayRoot.Replace('\','/').Replace("'","''")
        & 'D:/matlab/bin/matlab.exe' -wait -batch "addpath('$replayMatlabPath'); PLOT_REPLAYED_CV" -logfile 'matlab_plot.log'
        if($LASTEXITCODE -ne 0){throw 'Supplemental MATLAB plot failed.'}
    }
    $env:TEXINPUTS='../../;../../texdeps//;'+$replaySavedTexInputs
    foreach($replayPass in 1,2){
        & pdflatex -interaction=nonstopmode -halt-on-error appendix_main.tex *> "latex_pass$replayPass.log"
        if($LASTEXITCODE -ne 0){throw "Supplemental LaTeX pass $replayPass failed."}
    }
    & python 'build_full_q1.py' --phase prepare
    if($LASTEXITCODE -ne 0){throw 'Full-source wrapper preparation failed.'}
    $replayQ1Root=(Resolve-Path -LiteralPath '../..').Path
    Push-Location -LiteralPath $replayQ1Root
    try {
        $env:TEXINPUTS='.\texdeps//;'+$replaySavedTexInputs
        foreach($replayPass in 1,2){
            & pdflatex -interaction=nonstopmode -halt-on-error main_with_replay.tex *> "supplement/replayed_cv_20261128/full_source_latex_pass$replayPass.log"
            if($LASTEXITCODE -ne 0){throw "Full-source Q1 LaTeX pass $replayPass failed."}
        }
        Copy-Item -LiteralPath 'main_with_replay.pdf' -Destination 'Q1_Chapter_With_Replay.pdf' -Force
    } finally { Pop-Location }
    & python 'build_full_q1.py' --phase verify
    if($LASTEXITCODE -ne 0){throw 'Full-source Q1 header/hash verification failed (requires system Python PyMuPDF).'}
} finally {
    $env:TEXINPUTS=$replaySavedTexInputs
    Pop-Location
}
