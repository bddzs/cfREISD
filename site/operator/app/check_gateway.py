#!/usr/bin/env python3
"""Read local gateway health without displaying the operator token."""
import json,os,sys,urllib.request
from pathlib import Path
base=Path(__file__).resolve().parent.parent
try:
 token=(base/'.backend_token').read_text().strip()
 port=os.environ.get('CFREISD_GATEWAY_PORT','8766')
 request=urllib.request.Request(f'http://127.0.0.1:{port}/api/public/health',headers={'Authorization':'Bearer '+token})
 with urllib.request.urlopen(request,timeout=10) as response:data=json.load(response)
 print(json.dumps(data,indent=2));raise SystemExit(0 if data.get('status')=='ready' else 1)
except Exception as exc:
 print('Local gateway check failed:',str(exc));raise SystemExit(1)
