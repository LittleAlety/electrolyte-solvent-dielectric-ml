"""Run an original workflow in its reconstructed repository layout."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from uer.paths import legacy_project_root

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project',choices=['ML','HB'])
    parser.add_argument('script',help='Python script relative to the legacy repository')
    parser.add_argument('arguments',nargs=argparse.REMAINDER)
    args=parser.parse_args()
    root=legacy_project_root(args.project).resolve()
    script=(root/args.script).resolve()
    script.relative_to(root)
    if script.suffix!='.py' or not script.is_file():parser.error('Expected an existing Python script')
    environment=dict(os.environ)
    environment['UER_LEGACY_ROOT_'+args.project]=str(root)
    environment['PYTHONPATH']=str(root/'src')+os.pathsep+environment.get('PYTHONPATH','')
    return subprocess.call([sys.executable,str(script),*args.arguments],cwd=root,env=environment)

if __name__=='__main__':raise SystemExit(main())
