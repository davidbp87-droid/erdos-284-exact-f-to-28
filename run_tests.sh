#!/bin/sh
set -e
cd "$(dirname "$0")"
python3 verify.py
g++ -O2 -o /tmp/solver284 solver.cpp /usr/lib/x86_64-linux-gnu/libgmp.so.10 2>/dev/null || g++ -O2 -o /tmp/solver284 solver.cpp -lgmp
python3 - <<'PY'
import json,subprocess,sys
data=json.load(open('data.json')); bad=0
for row in data['rows']:
    for c in row['no_cases']:
        out=subprocess.run(['/tmp/solver284',str(row['k']),str(c['m']),'exh','2000000000'],
                           capture_output=True,text=True,timeout=300).stdout.strip()
        exp=f"NO nodes={c['nodes']}"
        ok=out.startswith(exp)
        print('NO case',row['k'],c['m'],out,'OK' if ok else 'MISMATCH exp '+exp)
        bad+=0 if ok else 1
print('NO-case failures',bad); sys.exit(1 if bad else 0)
PY
