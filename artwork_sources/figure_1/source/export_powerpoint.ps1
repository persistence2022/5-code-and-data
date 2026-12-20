param(
 [Parameter(Mandatory=$true)][string]$InputPptx,
 [Parameter(Mandatory=$true)][string]$OutputDirectory,
 [string]$SourceData=(Join-Path $PSScriptRoot 'scientific_data.json'),
 [switch]$DrawNodalBounds
)
$ErrorActionPreference='Stop'
$InputPptx=(Resolve-Path -LiteralPath $InputPptx).Path
if(Test-Path -LiteralPath $OutputDirectory){throw 'Choose a new output directory.'}
New-Item -ItemType Directory -Path $OutputDirectory | Out-Null
$OutputDirectory=(Resolve-Path -LiteralPath $OutputDirectory).Path
$before=(Get-FileHash -LiteralPath $InputPptx).Hash
$stem=Join-Path $OutputDirectory 'Figure_1_Methodology'
if(-not ('MethodFigurePowerPoint' -as [type])){
 Add-Type -TypeDefinition @"
using System;using System.Runtime.InteropServices;
public static class MethodFigurePowerPoint {
[DllImport("oleaut32.dll",PreserveSig=false)]private static extern void GetActiveObject(ref Guid id,IntPtr r,[MarshalAs(UnmanagedType.IUnknown)]out object obj);
public static object Get(){Guid id=new Guid("91493441-5A91-11CF-8700-00AA0060263B");object obj;GetActiveObject(ref id,IntPtr.Zero,out obj);return obj;}}
"@
}
function ConvertTo-OfficeRgb([string]$color) {
 return [Convert]::ToInt32($color.Substring(4,2)+$color.Substring(2,2)+$color.Substring(0,2),16)
}
function Add-MethodLabel($shapes,$key,$word,$x,$y,$w,$h,$size,$bold,$color,$align) {
 $box=$shapes.AddTextbox(1,[single]$x,[single]$y,[single]$w,[single]$h)
 $box.Name="Nodal__"+$key
 $box.Line.Visible=0
 $box.Fill.Visible=0
 $t=$box.TextFrame
 $t.AutoSize=0
 $t.WordWrap=0
 $t.MarginLeft=0
 $t.MarginRight=0
 $t.MarginBottom=0
 $t.MarginTop=0
 $t.VerticalAnchor=3
 $t.TextRange.Text=$word
 $t.TextRange.Font.Name='Times New Roman'
 if($bold -eq -1){$t.TextRange.Font.Bold=-1}
 $t.TextRange.Font.Size=[single]$size
 $t.TextRange.Font.Color.RGB=(ConvertTo-OfficeRgb $color)
 $t.TextRange.ParagraphFormat.Alignment=$align
 $t.TextRange.ParagraphFormat.SpaceBefore=0
 $t.TextRange.ParagraphFormat.SpaceAfter=0
 $box.Width=[single]$w
 $box.Height=[single]$h
 $box.Left=[single]$x
 $box.Top=[single]$y
}
function Add-MethodLine($shapes,$key,$x1,$y1,$x2,$y2,$thickness,$hex) {
 $line=$shapes.AddLine([single]$x1,[single]$y1,[single]$x2,[single]$y2)
 $line.Name="Nodal__"+$key
 $line.Line.ForeColor.RGB=(ConvertTo-OfficeRgb $hex)
 $line.Line.Weight=[single]$thickness
}
function Add-NodalDiagram($page,$data) {
 $shapes=$page.Shapes
 for($j=$shapes.Count;$j -ge 1;$j--){
  if($shapes.Item($j).Name -eq 'Full-record nodal error bounds'){
   $shapes.Item($j).Delete()
  }
 }
 $count=$shapes.Count
 $navy='183855'
 $accent='007C84'
 $dm=$data.half_preload.graph_domain_MPa
 $scale=241.0/($dm[1]-$dm[0])
 Add-MethodLine $shapes 'rule' 563 1183 1034 1183 1.2 'C5D3DD'
 Add-MethodLabel $shapes 'title' 'Nodal error bounds for a tie (MPa)' 577 1193 464 30 22 -1 $navy 1
 $k=0
 foreach($row in $data.half_preload.nodal_radii_MPa){
   $left=736.0+($row.lower-$dm[0])*$scale
   $right=736.0+($row.upper-$dm[0])*$scale
   $mid=1245.0+45*$k
   $n=$row.weld
   Add-MethodLabel $shapes "$n weld" $n 570 ($mid-14) 88 28 20 -1 $navy 1
   Add-MethodLine $shapes "$n bracket" $left $mid $right $mid 3 $accent
   Add-MethodLine $shapes "$n lower" $left ($mid-6) $left ($mid+6) 2 $accent
   Add-MethodLine $shapes "$n upper" $right ($mid-6) $right ($mid+6) 2 $accent
   Add-MethodLabel $shapes "$n safe" $row.label_lower ($left-88) ($mid-14) 80 28 20 0 $navy 3
   Add-MethodLabel $shapes "$n feasible" $row.label_upper ($right+8) ($mid-14) 80 28 20 0 $navy 1
   $k++
 }
 Add-MethodLabel $shapes 'condition' 'Full record, half versus nominal preload' 570 1318 474 28 20 0 '425D74' 1
 [object[]]$names=for($i=$count+1;$i -le $shapes.Count;$i++){$shapes.Item($i).Name}
 $g=$shapes.Range($names).Group()
 $g.Name='Full-record nodal error bounds'
}
$pp=$null
$startupCopy=$null
$pres=$null
$bound=$false
try {
 try{$pp=[MethodFigurePowerPoint]::Get()}catch{}
 if($null -eq $pp){
   $exe=Join-Path $env:ProgramFiles 'Microsoft Office\root\Office16\POWERPNT.EXE'
   if(-not (Test-Path -LiteralPath $exe)){throw 'Start PowerPoint before running the export.'}
   $startupCopy=Join-Path $OutputDirectory 'ppt_startup_copy.pptx'
   Copy-Item -LiteralPath $InputPptx -Destination $startupCopy
   Start-Process -FilePath $exe -ArgumentList ('"'+$startupCopy+'"') -WindowStyle Hidden | Out-Null
   for($i=0;$i -lt 40;$i++){
      Start-Sleep -Milliseconds 500
      try{$pp=[MethodFigurePowerPoint]::Get();break}catch{}
   }
 }
 if($null -eq $pp -or $pp.Name -ne 'Microsoft PowerPoint'){throw 'Microsoft PowerPoint required.'}
 for($i=1;$i -le $pp.Presentations.Count;$i++){
   if($pp.Presentations.Item($i).FullName -eq $InputPptx){throw 'The requested source is open. Use a separate working copy.'}
 }
 $pres=$pp.Presentations.Open($InputPptx,-1,0,0)
 if($pres.FullName -ne $InputPptx){throw 'The active file differs from the requested source.'}
 $bound=$true
 if($pres.Slides.Count -ne 1 -or $pres.PageSetup.SlideWidth -ne 1080 -or $pres.PageSetup.SlideHeight -ne 1377){throw 'Unexpected page size.'}
 $slide=$pres.Slides.Item(1)
 if($DrawNodalBounds){
  Add-NodalDiagram $slide (Get-Content -LiteralPath $SourceData -Encoding UTF8 -Raw | ConvertFrom-Json)
  $pres.SaveCopyAs($stem+'.pptx',24)
 }
 if($pres.FullName -ne $InputPptx){throw 'Source mismatch.'}
 $pres.SaveCopyAs($stem+'.pdf',32)
 $slide.Export($stem+'.emf','EMF')
 $slide.Export($stem+'.png','PNG',2160,2754)
 Write-Output ('PowerPoint '+$pp.Version+' exported one page from '+$pres.FullName)
}finally{
 if($bound -and $pres.FullName -eq $InputPptx){
   if($DrawNodalBounds){$pres.Saved=-1}
   $pres.Close()
   [void][Runtime.InteropServices.Marshal]::ReleaseComObject($pres)
 }
 if($pp -and $startupCopy){
  for($i=$pp.Presentations.Count;$i -ge 1;$i--){
   $doc=$pp.Presentations.Item($i)
   if($doc.FullName -eq $startupCopy -and $doc.Saved -eq -1){$doc.Close()}
   [void][Runtime.InteropServices.Marshal]::ReleaseComObject($doc)
  }
 }
 if($startupCopy -and (Test-Path -LiteralPath $startupCopy) -and ((Get-FileHash -LiteralPath $startupCopy).Hash -eq $before)){
    Remove-Item -LiteralPath $startupCopy
 }
 if($pp){[void][Runtime.InteropServices.Marshal]::ReleaseComObject($pp)}
 if((Get-FileHash -LiteralPath $InputPptx).Hash -ne $before){throw 'Unexpected change to source.'}
}
