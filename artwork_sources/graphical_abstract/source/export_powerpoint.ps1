param(
 [Parameter(Mandatory=$true)][string]$InputPptx,
 [Parameter(Mandatory=$true)][string]$OutputDirectory,
 [string]$PowerPointExecutable
)
$ErrorActionPreference='Stop'
$InputPptx=(Resolve-Path -LiteralPath $InputPptx).Path
if(Test-Path -LiteralPath $OutputDirectory){throw 'Use a new output directory; existing exports must not be overwritten.'}
New-Item -ItemType Directory -Path $OutputDirectory | Out-Null
$OutputDirectory=(Resolve-Path -LiteralPath $OutputDirectory).Path
$beforeHash=(Get-FileHash -LiteralPath $InputPptx -Algorithm SHA256).Hash
$typeName='ModelGraphicalAbstractPowerPoint'
if(-not ($typeName -as [type])){
 Add-Type -TypeDefinition @'
using System;using System.Runtime.InteropServices;
public static class ModelGraphicalAbstractPowerPoint {
[DllImport("oleaut32.dll",PreserveSig=false)]private static extern void GetActiveObject(ref Guid id,IntPtr r,[MarshalAs(UnmanagedType.IUnknown)]out object obj);
public static object Get(){Guid id=new Guid("91493441-5A91-11CF-8700-00AA0060263B");object obj;GetActiveObject(ref id,IntPtr.Zero,out obj);return obj;}}
'@
}
$pp=$null;$startupCopy=$null;$pres=$null
try{$pp=[ModelGraphicalAbstractPowerPoint]::Get()}catch{}
if($null -eq $pp){
 if(-not $PowerPointExecutable){
  $candidates=@((Join-Path $env:ProgramFiles 'Microsoft Office\root\Office16\POWERPNT.EXE'))
  if(${env:ProgramFiles(x86)}){$candidates+=(Join-Path ${env:ProgramFiles(x86)} 'Microsoft Office\root\Office16\POWERPNT.EXE')}
  $PowerPointExecutable=$candidates|Where-Object{Test-Path -LiteralPath $_}|Select-Object -First 1
 }
 if(-not $PowerPointExecutable -or -not (Test-Path -LiteralPath $PowerPointExecutable)){throw 'Specify the installed Microsoft PowerPoint executable.'}
 $startupCopy=Join-Path $OutputDirectory 'startup_copy.pptx'
 Copy-Item -LiteralPath $InputPptx -Destination $startupCopy
 Start-Process -FilePath $PowerPointExecutable -ArgumentList ('"'+$startupCopy+'"') -WindowStyle Hidden | Out-Null
 for($attempt=0;$attempt -lt 40;$attempt++){
  Start-Sleep -Milliseconds 500
  try{$pp=[ModelGraphicalAbstractPowerPoint]::Get();break}catch{}
 }
}
if($null -eq $pp -or $pp.Name -ne 'Microsoft PowerPoint'){throw 'Actual Microsoft PowerPoint is required.'}
try{
 $pres=$pp.Presentations.Open($InputPptx,-1,0,0)
 if($pres.Slides.Count -ne 1){throw 'The graphical abstract must contain one slide.'}
 $pres.SaveCopyAs((Join-Path $OutputDirectory 'graphical_abstract.pdf'),32)
 $pres.Slides.Item(1).Export((Join-Path $OutputDirectory 'graphical_abstract.emf'),'EMF')
 $height=[int][Math]::Round(2700*$pres.PageSetup.SlideHeight/$pres.PageSetup.SlideWidth)
 $pres.Slides.Item(1).Export((Join-Path $OutputDirectory 'graphical_abstract_preview.png'),'PNG',2700,$height)
 Write-Output ('Exported PDF/EMF with '+$pp.Name+' '+$pp.Version)
}finally{
 if($null -ne $pres){$pres.Close();[void][Runtime.InteropServices.Marshal]::ReleaseComObject($pres)}
 if($startupCopy){
  for($i=$pp.Presentations.Count;$i -ge 1;$i--){
   $d=$pp.Presentations.Item($i)
   if($d.FullName -eq $startupCopy){$d.Close()}
   [void][Runtime.InteropServices.Marshal]::ReleaseComObject($d)
  }
  if((Get-FileHash -LiteralPath $startupCopy -Algorithm SHA256).Hash -eq $beforeHash){Remove-Item -LiteralPath $startupCopy}
 }
 [void][Runtime.InteropServices.Marshal]::ReleaseComObject($pp)
 if((Get-FileHash -LiteralPath $InputPptx -Algorithm SHA256).Hash -ne $beforeHash){throw 'Source hash changed unexpectedly.'}
}
