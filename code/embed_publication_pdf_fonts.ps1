param(
 [Parameter(Mandatory=$true)][string]$InputDirectory,
 [Parameter(Mandatory=$true)][string]$OutputDirectory
)
$ErrorActionPreference='Stop'
$src=(Resolve-Path -LiteralPath $InputDirectory).Path
$dst=$ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if($src.TrimEnd('\') -eq $dst.TrimEnd('\')){throw 'Use a distinct output directory to preserve source PDFs.'}
if(-not (Test-Path -LiteralPath $dst)){[void](New-Item -ItemType Directory -Path $dst)}
$jobs=@()
Get-ChildItem -LiteralPath $src -File -Filter '*.pdf' | Sort-Object Name | ForEach-Object {
 if($_.BaseName -match '^Fig(?:(?:0[2-9]|1[012]|S0[1-7]|S10|S10)_|_S8_)'){
  $out=Join-Path $dst $_.Name
  if(Test-Path -LiteralPath $out){throw "Output exists: $out"}
  $jobs+=@{figure=$_.BaseName;input=$_.FullName;output=$out}
 }
}
if($jobs.Count -eq 0){throw 'No quantitative figure PDFs found.'}
$log=Join-Path $dst 'font_export_log.json'
$script=[IO.File]::ReadAllText((Join-Path $PSScriptRoot 'embed_publication_pdf_fonts.jsx'),[Text.Encoding]::UTF8)
$script=$script.Replace('__JOBS_JSON__',(ConvertTo-Json -InputObject $jobs -Depth 5 -Compress)).Replace('__LOG_JSON__',($log | ConvertTo-Json -Compress))
$ai=$null
try {
 $ai=New-Object -ComObject Illustrator.Application
 $ai.DoJavaScript($script) | Out-Null
 Write-Output ('Exported '+$jobs.Count+' PDF(s) with Adobe Illustrator '+$ai.Version)
}finally{if($ai){[void][Runtime.InteropServices.Marshal]::ReleaseComObject($ai)}}
