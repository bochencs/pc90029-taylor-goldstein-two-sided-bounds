import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_cover import audit, check


def replay(workers):
    base = Path(__file__).resolve().parent
    check(1 <= workers <= 8, 'worker count')
    for filename, digest in [
        ('verify.cpp','7df1d1c767936ea6c74c0b1b5938aa5b1d4d6a8d86bab9e781e8b9275c0e3d48'),
        ('contour.cpp','3f1cc5094e8a43de084866207480f06f1c9621a0f2df28f58362b970450e65e1')]:
        check(sha256((base/filename).read_bytes()).hexdigest()==digest,filename)
    records = (base/'cover.txt').read_text()
    audit(records)
    with TemporaryDirectory() as directory:
        executable = Path(directory)/'contour'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-fno-fast-math',
                        '-ffp-contract=off',str(base/'contour.cpp'),'-o',str(executable)],check=True)

        def run(line):
            parameters = line.split()[1:5]
            result = subprocess.run([str(executable),*parameters],text=True,capture_output=True,check=True)
            check(not result.stderr and len(result.stdout.splitlines())==1 and
                  result.stdout.split()[:5]==['PASS',*parameters],'task output')
            return result.stdout.strip()

        with ThreadPoolExecutor(workers) as pool:
            tasks = sorted(records.splitlines(),key=lambda line:-int(line.split()[6]))
            fresh = list(pool.map(run,tasks))
    audit('\n'.join(fresh))
    print('PASS: upper contour 7395/100000')


if __name__ == '__main__':
    replay(int(os.environ.get('WORKERS','4')))
