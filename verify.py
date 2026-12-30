"""Run the eight supporting verifiers with a standard Python 3.10+ interpreter.
The proofs of the analytical steps are in the manuscripts.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    ('verify_bounds','verify_bounds_run'),
    ('verify_explicit','verify_explicit_run'),
    ('verify_center','verify_center_run'),
    ('binary/check_fourier70','binary/fourier70_run'),
    ('binary/check_fourier70_audit','binary/fourier70_audit_run'),
    ('binary/verify_dyadic_70','binary/verify_dyadic_70_run'),
    ('binary/check_points','binary/check_points_run'),
    ('binary/check_weights','binary/check_weights_run'),
)

def validate_files():
    count=0
    for line in (ROOT/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        expected,name=line.split('  ',1)
        path=(ROOT/name).resolve()
        if not path.is_relative_to(ROOT) or sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError('File hash mismatch for '+name)
        count+=1
    print('PASS SHA-256 for',count,'files',flush=True)

def normalized(text):
    # Numeric rounding in this supplementary diagnostic can vary by platform.
    return [s.partition(', max error ')[0] if s.startswith('PASS supplementary double-precision') else s
            for s in text.splitlines() if s.strip()]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hashes',action='store_true',help='also verify unmodified archive files byte for byte')
    args=parser.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE','0') not in ('','0'):
        raise RuntimeError('Run without Python optimization so all assertions are active.')
    if args.hashes:validate_files()
    home=ROOT/'general'
    for program,record in CHECKS:
        script=home/(program+'.py')
        expected=(home/(record+'.txt')).read_text(encoding='utf-8-sig')
        actual=subprocess.check_output([sys.executable,'-B',script.name],cwd=script.parent,
                                      env=dict(os.environ,PYTHONIOENCODING='utf-8')).decode('utf-8')
        if normalized(actual)!=normalized(expected):
            print(actual)
            raise ArithmeticError('The output of '+program+' differs from the accompanying record.')
        print('PASS',program,flush=True)
    print('All eight checks passed. The full weight lists were not enumerated.')

if __name__=='__main__':
    main()
