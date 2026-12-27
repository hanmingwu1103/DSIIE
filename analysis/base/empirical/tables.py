"""Typeset the 18 prespecified data sets in original order."""
import csv
from pathlib import Path
def read(file):
    with open(file+'.csv',newline='') as f:return list(csv.DictReader(f))
def write(file,rows):Path(file+'.tex').write_text('\n'.join(rows)+'\n',encoding='utf-8')
def tab(cap,key,fmt,sz='footnotesize',pad='2pt',stretch='1.04'):
    return [r'\begin{table}[!htbp]',r'\caption{'+cap+'}',r'\label{tab:'+key+'}',r'\centering'+'\\'+sz,
            r'\setlength{\tabcolsep}{'+pad+'}',r'\renewcommand{\arraystretch}{'+stretch+'}',
            r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+fmt+r'@{}}',r'\toprule']
end=[r'\bottomrule',r'\end{tabular*}',r'\end{table}']
def r(*cells):return ' & '.join(str(x) for x in cells)+r' \\'
def n(x,d=3):
    if x=='NA':return '--'
    t=f'{float(x):.{d}f}'
    return t[1:] if t.startswith('0.') else t
def delta(x):
    if abs(float(x))<.00005:return r'$0.0000$'
    return '$'+('+' if float(x)>0 else '-')+n(abs(float(x)),4)+'$'
names={'RD01':'Ozone','RD02':'AIS lean mass','RD06':'Plasma','RD07':'Automobile price','RD08':'Prostate cancer',
       'RD09':'Body fat','RD10':'Biomass heating','RD11':'Concrete strength','RD13':'Airfoil noise','RD14':'Yacht resistance',
       'RD15':'Aquatic toxicity','RD16':'Real estate','RD17':'Concrete slump','RD19':'Fish toxicity','RD20':'Computer hardware',
       'Mussels':'Mussels','Hitters':'Baseball salaries','College':'College'}
grids=('primary','wide')
intervals=('SIIE','SIIE2')
methods=('SIR','SAVE','pHd','DR','SIME','csMAVE','SIIE','SIIE2','DSIIE')
dim={r['id']:r['p'] for r in read('audit_all')}
h={(r['dataset'],r['split']):r['H'] for r in read('cell_diagnostics') if r['K']=='1'}
s={(r['dataset'],r['grid'],r['method']):r for r in read('nrmse')}
p={(r['dataset'],r['grid'],r['comparator']):r for r in read('paired')}
a={(r['dataset'],r['grid'],r['method']):r for r in read('slice_sensitivity')}
cap=(r'Prediction for all 18 regressions. D is the mean out-of-fold NRMSE of DSIIE. '
     r'$\delta_b$ is D minus the mean for SIIE with $b$ slices, so negative values favour DSIIE. '
     r'F denotes blocked (b), grouped (g) or random (r) folds. The two $H$ values refer to outer and inner training samples. '
     r'Ozone uses one partition and all other rows use ten.')
t=tab(cap,'apps','lrrccrrrrrr')
t += [r('','','','','',r'\multicolumn{3}{c}{Primary grid}',r'\multicolumn{3}{c}{Wider grid}'),
      r'\cmidrule(lr){6-8}\cmidrule(lr){9-11}',
      r('Data','$n$','$p$','F',r'$H_{\rm out}/H_{\rm in}$',*['D',r'$\delta_H$',r'$\delta_{2H}$']*2),r'\midrule']
for i in names:
    fold='b' if i=='RD01' else ('g' if i in ('RD11','RD13','RD14','RD15','RD16','RD19') else 'r')
    line=[names[i],s[i,'primary','DSIIE']['n'],dim[i],fold,h[i,'outer']+'/'+h[i,'inner']]
    for g in grids:
        line+=[n(s[i,g,'DSIIE']['mean'],4)]+[delta(p[i,g,m]['mean']) for m in intervals]
    t.append(r(*line))
write('main',t+end)
t=[]
for g,lab,display in [('primary','appall','primary'),('wide','appwide','wider')]:
    cap=(r'Out-of-fold NRMSE with the '+display+r' grid. For each data set the first line gives means with ranks '
         r'computed before rounding in superscript. The second gives standard deviations across partitions. '
         r'Ozone has only one partition. H and 2H denote SIIE with $H$ and $2H$ slices. '
         r'Yacht lacks a csMAVE score because 79 of 100 outer folds failed.')
    t+=tab(cap,lab,'l'+'c'*9,'scriptsize','1.3pt','0.96')
    t += [r('Data',*methods[:6],'H','2H','DSIIE'),r'\midrule']
    for i in names:
        vals=[];dev=[]
        for m in methods:
            x=s[i,g,m]
            if x['mean']=='NA': vals.append('--');dev.append('');continue
            val=n(x['mean'])
            if x['rank']=='1': val=r'\mathbf{'+val+'}'
            vals.append('$'+val+'^{'+x['rank']+'}$')
            dev.append('('+n(x['sd'])+')' if x['sd']!='NA' else '--')
        t += [r(names[i],*vals),r('',*dev)+r'[1.5pt]']
    t+=end
write('appall',t)
cap=(r'Variation of paired differences in NRMSE. Each pair of columns reports the standard deviation (SD) '
     r'of the differences across partitions and the number of partitions in which DSIIE had smaller error ($W$). '
     r'Comparisons use SIIE at the indicated resolution. Each row covers ten partitions except ozone, which has one.')
t=tab(cap,'apppaired','l'+'rr'*4)
t += [r('',r'\multicolumn{4}{c}{Primary grid}',r'\multicolumn{4}{c}{Wider grid}'),
      r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
      r('',*[r'\multicolumn{2}{c}{$H$}',r'\multicolumn{2}{c}{$2H$}']*2),
      r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}',
      r('Data',*['SD','$W$']*4),r'\midrule']
for i in names:
    line=[names[i]]
    for g in grids:
        for m in intervals:line.extend([n(p[i,g,m]['sd'],4),p[i,g,m]['wins']])
    t.append(r(*line))
write('paired',t+end)
cap=(r'Effect of slice count in two regressions. For each grid, columns give the mean NRMSE at five and ten slices, '
     r'the standard deviation of the paired difference and the number $W$ of partitions out of ten for which ten slices gave the smaller error. '
     r'Both counts use identical outer and inner folds.')
t=tab(cap,'appslice','ll'+'rrrr'*2)
t += [r('','',r'\multicolumn{4}{c}{Primary grid}',r'\multicolumn{4}{c}{Wider grid}'),
      r'\cmidrule(lr){3-6}\cmidrule(lr){7-10}',
      r('Data','Method',*['5','10','SD','$W$']*2),r'\midrule']
for i in ('Mussels','RD09'):
    if i=='RD09':t.append(r'\midrule')
    for m in ('SIR','SAVE','DR','SIME'):
        line=[names[i] if m=='SIR' else '',m]
        for g in grids:
            z=a[i,g,m];line.extend([n(z[c],4) for c in ('H','HK','sd')]+[z['wins_hk']])
        t.append(r(*line))
write('slices',t+end)
