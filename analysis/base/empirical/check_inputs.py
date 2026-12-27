"""Confirm the unchanged 2026-10 public data package."""
from pathlib import Path
import hashlib,os
from run import release_root
root=release_root().resolve()
manifest=(root/'MANIFEST.sha256').read_bytes()
assert hashlib.sha256(manifest).hexdigest()=='f569973862dd92826cd362e936410b711a55cd58cfe4e4ba0ffc00692e47ae32'
count=0
for line in manifest.decode('utf-8-sig').splitlines():
    if not line or line.startswith('#'):continue
    digest,rel=line.split('  ',1)
    src=(root/rel).resolve()
    assert src.is_relative_to(root)
    assert hashlib.sha256(src.read_bytes()).hexdigest()==digest, rel
    count+=1
assert count==243
print('Verified public archive SHA-256 manifest and all',count,'files.')

