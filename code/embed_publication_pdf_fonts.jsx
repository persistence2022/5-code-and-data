(function(){
var jobs=__JOBS_JSON__;
var logFile=__LOG_JSON__;
function js(x){if(x===null)return 'null';if(typeof x=='string')return '"'+x.replace(/\\/g,'\\\\').replace(/"/g,'\\"').replace(/\r/g,'\\r').replace(/\n/g,'\\n')+'"';if(typeof x!='object')return String(x);var a=[];if(x instanceof Array){for(var i=0;i<x.length;i++)a.push(js(x[i]));return '['+a.join(',')+']';}for(var k in x)a.push(js(k)+':'+js(x[k]));return '{'+a.join(',')+'}';}
function geometry(d){var a=[];for(var i=0;i<d.pathItems.length;i++){var p=d.pathItems[i];a.push(p.closed);for(var j=0;j<p.pathPoints.length;j++){var q=p.pathPoints[j];a.push(q.anchor.join(','),q.leftDirection.join(','),q.rightDirection.join(','));}}return a.join('|');}
function write(name,x){var f=new File(logFile);f.encoding='UTF-8';f.open('w');f.write(js(x));f.close();}
var oldUI=app.userInteractionLevel,doc=null,rows=[];
try{
app.userInteractionLevel=UserInteractionLevel.DONTDISPLAYALERTS;
for(var k=0;k<jobs.length;k++){
 var job=jobs[k];var was=app.documents.length;var own=app.open(new File(job.input));if(app.documents.length!=was+1)throw Error('Input already open');doc=own;
 var beforeGeometry=geometry(doc),beforeBoard=doc.artboards[0].artboardRect.join(','),beforeText=[],fonts={},afterFonts={},changed=0;
 if(doc.rasterItems.length||doc.placedItems.length)throw Error('Unexpected raster/placed items '+job.figure);
 for(var i=0;i<doc.textFrames.length;i++){
  var t=doc.textFrames[i];beforeText.push(t.contents);
  for(var j=0;j<t.characters.length;j++){
   var ca=t.characters[j].characterAttributes,n=ca.textFont.name;fonts[n]=(fonts[n]||0)+1;
   if(n.indexOf('Times')>=0){var target=(/Bold/i.test(n)?(/Italic|Oblique/i.test(n)?'TimesNewRomanPS-BoldItalicMT':'TimesNewRomanPS-BoldMT'):(/Italic|Oblique/i.test(n)?'TimesNewRomanPS-ItalicMT':'TimesNewRomanPSMT'));if(n!=target){ca.textFont=app.textFonts.getByName(target);changed++;}}
   var nn=ca.textFont.name;afterFonts[nn]=(afterFonts[nn]||0)+1;
  }
 }
 var afterText=[];for(var i=0;i<doc.textFrames.length;i++)afterText.push(doc.textFrames[i].contents);
 var row={figure:job.figure,application:'Adobe Illustrator',version:app.version,artboard:doc.artboards[0].artboardRect,paths:doc.pathItems.length,text_frames:doc.textFrames.length,raster_items:0,placed_items:0,fonts_before:fonts,fonts_after:afterFonts,characters_explicitly_remapped:changed,path_geometry_exactly_unchanged:beforeGeometry===geometry(doc),text_content_exactly_unchanged:beforeText.join('|')===afterText.join('|'),artboard_exactly_unchanged:beforeBoard===doc.artboards[0].artboardRect.join(',')};
 if(!row.path_geometry_exactly_unchanged||!row.text_content_exactly_unchanged||!row.artboard_exactly_unchanged)throw Error('Geometry/text mismatch '+job.figure);
 var op=new PDFSaveOptions();op.preserveEditability=false;op.generateThumbnails=false;op.optimization=false;op.subsetFontsBelow=100;op.compatibility=PDFCompatibility.ACROBAT7;op.colorCompression=CompressionQuality.None;op.grayscaleCompression=CompressionQuality.None;op.monochromeCompression=MonochromeCompression.None;
 doc.saveAs(new File(job.output),op);rows.push(row);doc.close(SaveOptions.DONOTSAVECHANGES);doc=null;write('execution.json',rows);
}
}finally{if(doc)doc.close(SaveOptions.DONOTSAVECHANGES);app.userInteractionLevel=oldUI;}
})();
