






from pathlib import Path
import argparse,os,subprocess,shutil,hashlib
def main():
 p=argparse.ArgumentParser();p.add_argument('--accoreconsole',required=True,type=Path);p.add_argument('--output-dir',required=True,type=Path);a=p.parse_args()
 root=Path(__file__).resolve().parent.parent;out=a.output_dir.resolve();exe=a.accoreconsole.resolve()
 if not exe.is_file():raise FileNotFoundError(exe)
 if out.exists():raise FileExistsError('Use a new output directory: '+str(out))
 if out==root or root in out.parents:raise ValueError('Place the build outside the source package')
 out.mkdir(parents=True);before={}
 for kind,native in [('tower','tower_model_for_figure.dwg'),('joint','kk_joint_model_for_figure.dwg')]:
  source=root/'native'/native;before[source]=hashlib.sha256(source.read_bytes()).hexdigest()
  work=out/kind;work.mkdir();(work/'temp').mkdir();(work/'profile').mkdir()
  shutil.copy2(source,work/'input.dwg');shutil.copy2(root/'scripts'/f'plot_{kind}.lsp',work/'plot.lsp')
                                                                           
  (work/'plot.scr').write_text('(load "plot.lsp")\n_.QUIT\n_N\n',encoding='ascii')
  env=dict(os.environ,TEMP=str(work/'temp'),TMP=str(work/'temp'))
  cmd=[str(exe),'/i',str(work/'input.dwg'),'/s',str(work/'plot.scr'),'/isolate','paper_geometry_'+kind,str(work/'profile'),'/readonly','/l','en-US']
  with (work/'autocad_console.log').open('wb') as log:result=subprocess.run(cmd,cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT)
  pdf=work/'geometry_hidden_clean.pdf'
  if result.returncode!=0 or not pdf.is_file():raise RuntimeError('AutoCAD export failed; inspect '+str(work/'autocad_console.log'))
  shutil.copy2(pdf,out/f'{kind}_model_projection.pdf')
  assert hashlib.sha256(source.read_bytes()).hexdigest()==before[source]
 print('Exported native vector projections to '+str(out))
if __name__=='__main__':main()
