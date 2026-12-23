import argparse, csv, math, shutil, sys
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument('destination',type=Path,help='new or empty output directory')
ap.add_argument('--check',action='store_true')
args=ap.parse_args()
out=args.destination
out.mkdir(parents=True,exist_ok=True)
if any(out.iterdir()):sys.exit('Specify an empty destination')
root=Path(__file__).resolve().parents[1]/'output/production_v7'
tab=root/'tables'
def rows(path):
 with path.open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def require(x,msg):
 if not x:raise ValueError(msg)
g=rows(root/'scenario_grid_main.csv')
grid={int(x['cell']):x for x in g}
require(len(g)==190 and set(grid)==set(range(1,191)),'unexpected scenario grid')
fields='cell block n mu nu1 nu0 rr method label reps avail_null rej_two rej_lo rej_hi rej_two_given_avail cover cover_given_avail single_bounded median_width mcse_rej_two truth target_secondary avail_secondary rej_secondary'.split()
s5='supplementary_table_S5_all_results.csv'
s9='supplementary_table_S9_paired_power.csv'
p=rows(tab/'pooled_all.csv')
require([(int(x['cell']),int(x['method'])) for x in p]==[(i,j) for i in range(1,191) for j in range(1,20)],'unexpected main keys')
with (out/s5).open('w',newline='',encoding='utf-8') as f:
 w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore')
 w.writeheader()
 for x in p:
  m=int(x['method']);a=grid[int(x['cell'])]
  key='target_nb' if m in (7,8,9,18) else 'target_crude' if m in (10,11) else 'truth'
  t=a[key]
  if m==11 and abs(float(t)-1)>1e-12:
   t=''
   require(x['avail_target2']==x['rej_target2']=='NA','unexpected permutation comparison')
  w.writerow(dict(x,target_secondary=t,avail_secondary=x['avail_target2'],rej_secondary=x['rej_target2']))
p9=tab/'paired_power_differences.csv'
v=rows(p9)
require(len(v)==216 and {(int(x['cell']),x['pair']) for x in v}=={(k,j) for k in grid if float(grid[k]['rr'])!=1 for j in ['5 minus 6','5 minus 11','11 minus 6']},'unexpected pairs')
shutil.copyfile(p9,out/s9)
if args.check:
 for name in [s5,s9]:
  a,b=rows(tab/name),rows(out/name)
  require(len(a)==len(b) and list(a[0])==list(b[0]),'schema mismatch')
  changes=0
  for i,(u,v) in enumerate(zip(a,b),2):
   for key in u:
    if u[key]==v[key]:continue
    require(math.isclose(float(u[key]),float(v[key]),rel_tol=1e-13,abs_tol=1e-14),f'{name} row {i} {key}')
    changes+=1
  print(name,len(a),'rows matched. Numeric format or last-place differences:',changes,'Byte identical:',(tab/name).read_bytes()==(out/name).read_bytes())
