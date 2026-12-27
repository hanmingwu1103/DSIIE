"""Run from empirical/ or a clean copy. See README.md for inputs."""
import argparse,os,sys,subprocess
from pathlib import Path
from run import release_root, rscript

def call(*args):
    print(' '.join(args),flush=True)
    subprocess.run(list(args),check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workers',type=int,nargs='?',default=4)
    action=p.add_mutually_exclusive_group()
    action.add_argument('--summaries',action='store_true',help='rebuild tables from the delivered held-out results')
    action.add_argument('--resume',action='store_true',help='continue an interrupted run with identical source files and inputs')
    opt=p.parse_args()
    if not __debug__:p.error('Run Python without -O. Validation uses assertions.')
    if not Path('score.R').exists() or not Path('krr.py').exists():p.error('Run from the empirical directory')
    if opt.workers<1:p.error('Use at least one worker')
    if not opt.summaries and not opt.resume and (any(Path('result').glob('*_oof.csv')) or any(Path('maps').glob('*.bin'))):
        p.error('Use --summaries with the delivered results. For a fresh refit copy only *.py and *.R into a new folder.')
    os.environ['DSIIE_ROOT']=str(release_root())
    if sys.platform=='win32':os.environ['LC_ALL']='English_United States.utf8'
    py=sys.executable
    call(py,'check_inputs.py')
    if not opt.summaries:
        for mode in ['core','extra']:
            call(py,'run.py','prep',mode,str(opt.workers))
            if mode=='core':call(py,'audit.py')
            call(py,'run.py','krr',mode,str(opt.workers))
    call(rscript(),'--vanilla','summarise.R')
    call(py,'verify.py')
    call(py,'tables.py')

