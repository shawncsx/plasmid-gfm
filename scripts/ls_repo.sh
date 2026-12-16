#!/bin/bash
python3 - <<'EOF'
import json
d = json.load(open('/tmp/api1.json'))
for f in d.get('siblings', []):
    print(f['rfilename'])
EOF